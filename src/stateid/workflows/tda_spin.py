"""Spin expectation values for spin-conserving TDA singles."""

import numpy as np

from stateid.spin import tda_singles_s2_multik
from ._tda import prepare_tda, require_converged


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

    return cross_overlaps, counts


def _root_amplitudes(root, calculation):
    nk = len(calculation.weights)
    amplitudes = []
    offset = 0
    for spin, (occupied, virtual) in calculation.windows.items():
        end = offset + nk * len(occupied) * len(virtual)
        x = np.zeros((nk, calculation.occupied_counts[spin], len(virtual)), dtype=root.dtype)
        x[:, occupied, :] = root[offset:end].reshape(nk, len(occupied), len(virtual))
        amplitudes.append(x)
        offset = end
    if len(amplitudes) == 1:
        # Spin-adapted excitation operators on a doubly occupied reference.
        alpha = [x / np.sqrt(2) for x in amplitudes[0]]
        sign = 1 if calculation.channel == "singlet" else -1
        return alpha, [sign * x for x in alpha]
    return tuple(amplitudes)


def analyze_tda_spin(calculation, *, roots=None, target_spin=None, atol=1e-5):
    """Evaluate dimensionless S² for one-based zero-momentum roots in TDAData.

    Multi-k calculations require an unreduced, equally weighted mesh.
    """
    calculation, norm_error = prepare_tda(calculation, atol)
    data = calculation.data
    channel = calculation.channel
    weights = calculation.weights
    nk = len(weights)
    if not np.array_equal(calculation.electron_k_indices, np.arange(nk)):
        raise NotImplementedError("TDA spin analysis requires q=0 with vertical transitions")
    if (any(isinstance(count, tuple) for count in calculation.occupied_counts)
            or any(isinstance(bands, tuple) for window in calculation.windows.values() for bands in window)):
        raise NotImplementedError("TDA spin analysis requires k-independent occupied counts and band windows")
    if nk > 1:
        if (calculation.unreduced is not True
                or not np.allclose(weights, weights[0], rtol=0, atol=1e-8)):
            raise ValueError("multi-k spin analysis requires an unreduced, equally weighted mesh")
        points = calculation.kpoints_fractional
        for index, point in enumerate(points):
            delta = points[:index] - point
            if np.any(np.max(np.abs(delta - np.rint(delta)), axis=1) <= 1e-7):
                raise ValueError("k mesh contains duplicate points modulo a reciprocal lattice vector")
    cross_overlaps, counts = _prepare_spin_blocks(calculation)
    minimum = abs(counts[0] - counts[1]) * nk / 2
    default_spin = {"triplet": 1, "singlet": 0}.get(channel, minimum)
    target = _target_spin(target_spin, default_spin, minimum, sum(counts) * nk / 2)
    target_s2 = target * (target + 1)
    minimum_s2 = minimum * (minimum + 1)

    numbers = _root_indices(roots, data.x.shape[1])
    require_converged(data, numbers)
    results = []
    for number in numbers:
        alpha, beta = _root_amplitudes(data.x[:, number - 1], calculation)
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
        "raw_normalization_maxabs": norm_error,
        "roots": results,
        "sha256": calculation.sha256,
    }
