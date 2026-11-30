"""Compute spin expectation values of ABACUS TDA roots from one SCF/LR frame."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

from stateid.io import AbacusLRDistribution, read_abacus_tda_calculation
from stateid.spin import tda_singles_s2_multik


def _root_indices(roots, nroots):
    if roots is None:
        return list(range(1, nroots + 1))
    if (not isinstance(roots, (list, tuple)) or not roots
            or any(type(i) is not int or not 1 <= i <= nroots for i in roots)
            or len(set(roots)) != len(roots)):
        raise ValueError("roots must be distinct one-based root numbers")
    return roots


def _target_spin(target, default, minimum, maximum):
    if target is None:
        return default
    if (isinstance(target, bool) or not isinstance(target, (int, float))
            or not np.isfinite(target) or target < minimum or target > maximum
            or not float(target - minimum).is_integer()):
        raise ValueError("target_spin is incompatible with M_s and the electron count")
    return float(target)


def _prepare_spin_blocks(calculation):
    """Precompute alpha/beta overlaps in the all-occupied plus active-virtual basis."""
    orbitals = calculation.orbital_coefficients
    spin_adapted = len(orbitals) == 1
    if spin_adapted:
        orbitals = orbitals * 2
    counts = calculation.occupied_counts * 2 if spin_adapted else calculation.occupied_counts
    bands = []
    for spin, count in enumerate(counts):
        _, virtual = calculation.windows[0 if spin_adapted else spin]
        bands.append([*range(count), *virtual])
    cross_overlaps = []
    for ka, kb, overlap in zip(*orbitals, calculation.overlaps):
        cross_overlaps.append(ka[:, bands[0]].conj().T @ overlap @ kb[:, bands[1]])

    transitions = calculation.data.transitions
    channels = []
    for spin, (occupied, virtual) in calculation.windows.items():
        full_count = calculation.occupied_counts[spin]
        blocks = []
        for k in range(len(calculation.kpoints.indices)):
            rows = np.flatnonzero((transitions[:, 0] == k) & (transitions[:, 1] == spin))
            if len(rows) != len(occupied) * len(virtual):
                raise ValueError("TDA amplitudes do not cover the declared k/spin window")
            block = transitions[rows]
            if np.any(block[:, 3] != spin):
                raise ValueError("only spin-conserving TDA amplitudes are supported")
            holes = block[:, 2]
            particles = block[:, 4] - virtual.start
            if (not np.all(np.isin(holes, occupied))
                    or np.any(particles < 0) or np.any(particles >= len(virtual))
                    or len(np.unique(holes * len(virtual) + particles)) != len(rows)):
                raise ValueError("TDA transitions must cover each pair in the declared window once")
            blocks.append((rows, holes, particles, (full_count, len(virtual))))
        channels.append(blocks)
    return cross_overlaps, channels, counts


def _root_amplitudes(root, channels, channel):
    amplitudes = []
    for blocks in channels:
        values = []
        for rows, holes, particles, shape in blocks:
            x = np.zeros(shape, dtype=root.dtype)
            x[holes, particles] = root[rows]
            values.append(x)
        amplitudes.append(values)
    if len(amplitudes) == 1:
        # Spin-adapted excitation operators on a doubly occupied reference.
        alpha = [x / np.sqrt(2) for x in amplitudes[0]]
        sign = 1 if channel == "singlet" else -1
        return alpha, [sign * x for x in alpha]
    return tuple(amplitudes)


def analyze_abacus_tda_spin(
    run_directory, *, channel, roots=None, target_spin=None, suffix="stateid",
    step=None, distribution=None, atol=1e-5, occupation_tol=1e-4,
):
    """Analyze the determinant/CSF model represented by collinear spin-conserving X.

    Report dimensionless S² (in units of hbar²), once per root. For multi-k
    output this is the total spin of the discrete, equally weighted k mesh.
    The X coefficients and each k's occupied orbitals are used once each.
    """
    calculation = read_abacus_tda_calculation(
        run_directory, channel=channel, suffix=suffix, step=step, distribution=distribution,
        atol=atol, occupation_tol=occupation_tol,
    )
    data = calculation.data
    if data.method != "TDA" or data.y is not None:
        raise NotImplementedError("spin analysis requires TDA X without response Y")
    weights = calculation.kpoints.weights
    nk = len(weights)
    if nk > 1:
        if (calculation.parameters.get("symmetry") != "-1"
                or not np.allclose(weights, weights[0], rtol=0, atol=1e-8)):
            raise ValueError("multi-k spin analysis requires an unreduced, equally weighted mesh (symmetry=-1)")
        points = calculation.kpoints.fractional
        for index, point in enumerate(points):
            delta = points[:index] - point
            if np.any(np.max(np.abs(delta - np.rint(delta)), axis=1) <= 1e-7):
                raise ValueError("k mesh contains duplicate points modulo a reciprocal lattice vector")
    cross_overlaps, channels, counts = _prepare_spin_blocks(calculation)
    minimum = abs(counts[0] - counts[1]) * nk / 2
    default_spin = {"triplet": 1, "singlet": 0}.get(channel, minimum)
    target = _target_spin(target_spin, default_spin, minimum, sum(counts) * nk / 2)
    target_s2 = target * (target + 1)
    minimum_s2 = minimum * (minimum + 1)

    results = []
    for number in _root_indices(roots, data.x.shape[1]):
        alpha, beta = _root_amplitudes(data.x[:, number - 1], channels, channel)
        spin = tda_singles_s2_multik(cross_overlaps, alpha, beta, atol=atol)
        results.append({
            "root": number,
            "energy_ev": float(data.energies_ev[number - 1]),
            "s2": spin.s2,
            "delta_s2": spin.s2 - spin.reference_s2,
            "target_s2_excess": spin.s2 - target_s2,
            "min_spin_excess": spin.s2 - minimum_s2,
            "norm_squared": spin.norm,
            "alpha_weight": spin.alpha_weight,
            "beta_weight": spin.beta_weight,
            "interference": spin.interference,
        })
    return {
        "schema_version": 1,
        "task": "tda_spin",
        "physical_scope": "scalar spin-conserving TDA singles in discrete k orbital space",
        "units": "hbar^2",
        "channel": channel,
        "step": calculation.step,
        "nk": nk,
        "n_alpha": counts[0] * nk,
        "n_beta": counts[1] * nk,
        "ms": spin.ms,
        "reference_s2": spin.reference_s2,
        "minimum_spin": minimum,
        "target_spin": target,
        "target_s2": target_s2,
        "reference_min_spin_excess": spin.reference_s2 - minimum_s2,
        "metadata": calculation.metadata,
        "raw_normalization_maxabs": calculation.raw_normalization_maxabs,
        "roots": results,
        "sha256": calculation.sha256,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path, help="JSON configuration with run_directory and channel")
    parser.add_argument("-o", "--output", type=Path, help="new JSON report path (default: stdout)")
    args = parser.parse_args(argv)
    try:
        config = json.loads(args.config.read_text())
        if not isinstance(config, dict):
            raise ValueError("configuration must be a JSON object")
        run = args.config.resolve().parent / Path(config.pop("run_directory")).expanduser()
        if "distribution" in config:
            config["distribution"] = AbacusLRDistribution(**config["distribution"])
        report = analyze_abacus_tda_spin(run, **config)
        rendered = json.dumps(report, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
        if args.output is None:
            sys.stdout.write(rendered)
        else:
            with args.output.open("x") as output:
                output.write(rendered)
    except (OSError, ValueError, TypeError, KeyError, RuntimeError, ImportError, NotImplementedError) as exc:
        print(f"stateid spin: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
