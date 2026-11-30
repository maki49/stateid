"""Analyze Q=0 ABACUS LR-TDDFT/TDA roots from a single geometry."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

from stateid._validation import positive_tolerance
from stateid.io import AbacusLRDistribution, read_abacus_tda_calculation
from stateid.symmetry import (
    bloch_from_ao_operation, build_bloch_ao_operation, c3v_labels, irrep_labels,
    project_sewing_matrix, spgrep_irreps, symmetry_from_structure,
)
from stateid.symmetry.exciton import (
    ParticleHoleBlock, analyze_tda_exciton, kpoint_permutations,
    reference_determinant_characters,
)


def _serialize_subspace(result, roots, energies, names, group, energy_atol_ev):
    diagnostics = result.symmetry
    selected = energies[np.asarray(roots) - 1]
    delta = selected[:, None] - selected[None, :]
    energy_error = max(float(np.max(np.abs(delta * rep.matrix)))
                       for rep in diagnostics.representations)
    if energy_error > energy_atol_ev:
        raise ValueError(f"roots {roots} mix different excitation energies ({energy_error:.3g} eV)")
    operations = []
    for rotation, translation, permutation, rep in zip(
            group.rotations, group.translations, result.kpoint_permutations,
            diagnostics.representations):
        operations.append({
            "rotation_fractional": rotation.tolist(),
            "translation_fractional": translation.tolist(),
            "target_k_indices": permutation.tolist(),
            "character": [rep.character.real, rep.character.imag],
            "eigenvalues": [[value.real, value.imag] for value in rep.eigenvalues],
            "closure_error": rep.closure_error,
        })
    return {
        "roots": list(roots),
        "energies_ev": selected.tolist(),
        "irreps": {names.get(key, key): count for key, count in diagnostics.match.multiplicities.items()},
        "energy_commutator_maxabs_ev": energy_error,
        "root_orthonormality_error": result.root_orthonormality_error,
        "orbital_closure_error": result.orbital_closure_error,
        "ao_metric_error": result.orbital_metric_error,
        "orbital_unitarity_error": result.orbital_unitarity_error,
        "orbital_group_error": result.orbital_group_error,
        "group_error": diagnostics.group_error,
        "unitarity_error": diagnostics.unitarity_error,
        "character_residual": diagnostics.match.residual,
        "operations": operations,
    }


def analyze_abacus_exciton(run_directory, *, channel, roots, suffix="stateid",
                          labels="local", scope="excitation_operator", atol=1e-5,
                          symprec=1e-6, occupation_tol=1e-4, energy_atol_ev=1e-3,
                          distribution=None, step=None):
    """Return checked irreps for explicit groups of one-based native root numbers.

    SCF and LR must belong to the same static or explicitly selected ks-lr
    relaxation step. The default labels the
    excitation operator. Scope "total_state" also verifies the full occupied
    reference and includes its determinant character. All sampled k points
    must be closed under the spatial group, without symmetry unfolding.
    """
    positive_tolerance(atol)
    positive_tolerance(symprec, "symprec")
    positive_tolerance(energy_atol_ev, "energy_atol_ev")
    if scope not in {"excitation_operator", "total_state"}:
        raise ValueError("scope must be excitation_operator or total_state")
    if labels not in {"local", "c3v", "irrep"}:
        raise ValueError("labels must be local, c3v, or irrep")
    calculation = read_abacus_tda_calculation(
        run_directory, channel=channel, suffix=suffix, step=step, atol=atol,
        occupation_tol=occupation_tol, distribution=distribution)
    data = calculation.data
    cell, kpoints = calculation.cell, calculation.kpoints
    orbitals, counts = calculation.orbital_coefficients, calculation.occupied_counts
    windows, overlaps = calculation.windows, calculation.overlaps
    ao_labels = calculation.ao_labels
    if ao_labels is None:
        raise ValueError("exciton symmetry requires Orbital or nao.txt AO labels")
    if not isinstance(roots, (list, tuple)) or not roots:
        raise ValueError("roots must contain at least one group of one-based root numbers")
    for block in roots:
        if (not isinstance(block, (list, tuple)) or not block
                or any(type(i) is not int or not 1 <= i <= len(data.energies_ev) for i in block)
                or len(set(block)) != len(block)):
            raise ValueError("each root group must contain distinct valid one-based root numbers")

    rotations, translations = symmetry_from_structure(
        cell.lattice_angstrom, cell.fractional_positions, cell.species_ids, symprec=symprec)
    # KPT.info and the WFC header print decimal coordinates with finite precision.
    reference = spgrep_irreps(rotations, translations, [0, 0, 0], atol=1e-7)
    group = reference.group
    permutations = kpoint_permutations(kpoints.fractional, group, atol=group.atol)
    if not np.allclose(kpoints.weights[permutations], kpoints.weights, atol=1e-8, rtol=0):
        raise ValueError("k weights differ across a symmetry orbit")

    blocks = tuple(ParticleHoleBlock(k, spin, len(occ), len(virt))
                   for spin, (occ, virt) in windows.items() for k in range(len(kpoints.indices)))
    ao_atoms = [label.atom_index for label in ao_labels]
    occupied_maps, virtual_maps, full_occupied_maps = [], [], []
    for rotation, translation, permutation in zip(group.rotations, group.translations, permutations):
        gamma = build_bloch_ao_operation(cell.fractional_positions, cell.lattice_angstrom,
                                         cell.species, ao_labels, rotation, group.kpoint,
                                         translation_fractional=translation, symprec=symprec)
        bloch = [bloch_from_ao_operation(gamma.ao_operation, ao_atoms, k, rotation).matrix
                 for k in kpoints.fractional]

        def sew(spin, k, bands):
            target = permutation[k]
            return project_sewing_matrix(
                orbitals[spin][k][:, bands], orbitals[spin][target][:, bands],
                bloch[k], overlaps[k], overlaps[target],
                orthonormalize_basis=False, atol=atol,
            )

        occupied_maps.append([sew(spin, k, occ) for spin, (occ, _) in windows.items()
                              for k in range(len(kpoints.indices))])
        virtual_maps.append([sew(spin, k, virt) for spin, (_, virt) in windows.items()
                             for k in range(len(kpoints.indices))])
        if scope == "total_state":
            spin_maps = [[sew(spin, k, slice(count)) for k in range(len(kpoints.indices))]
                         for spin, count in enumerate(counts)]
            full_occupied_maps.append(spin_maps * (2 if len(orbitals) == 1 else 1))
    phase = None
    if scope == "total_state":
        phase = reference_determinant_characters(kpoints.fractional, full_occupied_maps,
                                                 group, atol=atol)
    if labels == "irrep":
        names = irrep_labels(reference, cell.lattice_angstrom, cell.fractional_positions,
                             cell.species_ids, "GM", symprec=symprec, atol=atol)
    elif labels == "c3v":
        names = c3v_labels(reference, atol=atol)
    else:
        names = None

    subspaces = []
    for root_block in roots:
        result = analyze_tda_exciton(
            data.x[:, np.asarray(root_block) - 1], blocks, kpoints.fractional,
            occupied_maps, virtual_maps, reference, reference_characters=phase, atol=atol,
        )
        subspaces.append(_serialize_subspace(result, root_block, data.energies_ev,
                           names.labels if names else {}, group, energy_atol_ev))
    return {
        "schema_version": 1, "task": "exciton", "channel": channel, "scope": scope,
        "metadata": calculation.metadata, "step": calculation.step, "q_fractional": [0, 0, 0], "kpoints": kpoints.fractional.tolist(),
        "k_weights_raw": kpoints.weights.tolist(), "little_group_order": group.order,
        "band_windows": [{"spin_code": spin, "occupied": [i + 1 for i in occ],
                          "virtual": [a + 1 for a in virt]}
                         for spin, (occ, virt) in windows.items()],
        "nph": int(data.x.shape[0]), "reference_backend": reference.backend,
        "label_source": names.source if names else "local irrep IDs",
        "tolerances": {"atol": atol, "symprec_angstrom": symprec,
                       "occupation_tol": occupation_tol, "energy_atol_ev": energy_atol_ev,
                       "kpoint_atol": group.atol},
        "raw_normalization_maxabs": calculation.raw_normalization_maxabs,
        "reference_characters": None if phase is None else [[z.real, z.imag] for z in phase],
        "subspaces": subspaces,
        "sha256": calculation.sha256,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path, help="JSON configuration with run_directory, channel and roots")
    parser.add_argument("-o", "--output", type=Path, help="write JSON to this file (default: stdout)")
    args = parser.parse_args(argv)
    try:
        config = json.loads(args.config.read_text())
        if not isinstance(config, dict):
            raise ValueError("configuration must be a JSON object")
        run = (args.config.parent / config.pop("run_directory")).resolve()
        if "distribution" in config:
            config["distribution"] = AbacusLRDistribution(**config["distribution"])
        report = analyze_abacus_exciton(run, **config)
        rendered = json.dumps(report, indent=2, allow_nan=False) + "\n"
        if args.output:
            with args.output.open("x") as output:
                output.write(rendered)
        else:
            sys.stdout.write(rendered)
    except (OSError, ValueError, TypeError, KeyError, RuntimeError, ImportError, NotImplementedError) as exc:
        print(f"stateid exciton: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
