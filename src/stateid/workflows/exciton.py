"""Spatial symmetry of q=0 TDA roots on a symmetry-closed k mesh."""

import numpy as np

from stateid._validation import positive_tolerance
from stateid.symmetry import (
    bloch_from_ao_operation, build_bloch_ao_operation, c3v_labels, irrep_labels,
    project_sewing_matrix, spgrep_irreps, symmetry_from_structure,
)
from stateid.symmetry.exciton import (
    ParticleHoleBlock, analyze_tda_exciton, kpoint_permutations,
    reference_determinant_characters,
)
from ._tda import prepare_tda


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


def analyze_exciton(calculation, *, roots, labels="local", scope="excitation_operator",
                    atol=1e-5, symprec=1e-6, energy_atol_ev=1e-3):
    """Analyze one-based root groups on a symmetry-closed k mesh.

    calculation is a TDAData instance with the cell and AO labels. For total_state,
    include the phase of the complete occupied determinant.
    """
    symprec = positive_tolerance(symprec, "symprec")
    positive_tolerance(energy_atol_ev, "energy_atol_ev")
    if scope not in {"excitation_operator", "total_state"}:
        raise ValueError("scope must be excitation_operator or total_state")
    if labels not in {"local", "c3v", "irrep"}:
        raise ValueError("labels must be local, c3v, or irrep")
    calculation, norm_error = prepare_tda(calculation, atol)
    data = calculation.data
    cell, points = calculation.cell, calculation.kpoints_fractional
    weights = calculation.weights
    orbitals, counts = calculation.orbital_coefficients, calculation.occupied_counts
    windows, overlaps = calculation.windows, calculation.overlaps
    ao_labels = calculation.ao_labels
    if cell is None or ao_labels is None:
        raise ValueError("exciton symmetry requires a cell and AO labels")
    if not isinstance(roots, (list, tuple)) or not roots:
        raise ValueError("roots must contain at least one group of one-based root numbers")
    for block in roots:
        if (not isinstance(block, (list, tuple)) or not block
                or any(type(i) is not int or not 1 <= i <= len(data.energies_ev) for i in block)
                or len(set(block)) != len(block)):
            raise ValueError("each root group must contain distinct valid one-based root numbers")

    rotations, translations = symmetry_from_structure(
        cell.lattice_angstrom, cell.fractional_positions, cell.species_ids, symprec=symprec)
    basis = calculation.basis_convention
    reference = spgrep_irreps(rotations, translations, [0, 0, 0],
                              bloch_phase=basis.bloch_phase, atol=1e-7)
    group = reference.group
    permutations = kpoint_permutations(points, group, atol=group.atol)
    if not np.allclose(weights[permutations], weights, atol=1e-8, rtol=0):
        raise ValueError("k weights differ across a symmetry orbit")

    blocks = tuple(ParticleHoleBlock(k, spin, len(occ), len(virt))
                   for spin, (occ, virt) in windows.items() for k in range(len(points)))
    ao_atoms = [label.atom_index for label in ao_labels]
    occupied_maps, virtual_maps, full_occupied_maps = [], [], []
    for rotation, translation, permutation in zip(group.rotations, group.translations, permutations):
        gamma = build_bloch_ao_operation(cell.fractional_positions, cell.lattice_angstrom,
                                         cell.species, ao_labels, rotation, group.kpoint,
                                         translation_fractional=translation, basis_convention=basis,
                                         symprec=symprec)
        bloch = []
        for k, target in zip(points, permutation):
            op = bloch_from_ao_operation(gamma.ao_operation, ao_atoms, k, rotation)
            bloch.append(op.matrix_at(points[target], atol=group.atol))

        def sew(spin, k, bands):
            target = permutation[k]
            return project_sewing_matrix(
                orbitals[spin][k][:, bands], orbitals[spin][target][:, bands],
                bloch[k], overlaps[k], overlaps[target],
                orthonormalize_basis=False, atol=atol,
            )

        occupied_maps.append([sew(spin, k, occ) for spin, (occ, _) in windows.items()
                              for k in range(len(points))])
        virtual_maps.append([sew(spin, k, virt) for spin, (_, virt) in windows.items()
                             for k in range(len(points))])
        if scope == "total_state":
            spin_maps = [[sew(spin, k, slice(count)) for k in range(len(points))]
                         for spin, count in enumerate(counts)]
            full_occupied_maps.append(spin_maps * (2 if len(orbitals) == 1 else 1))
    phase = None
    if scope == "total_state":
        phase = reference_determinant_characters(points, full_occupied_maps,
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
            data.x[:, np.asarray(root_block) - 1], blocks, points,
            occupied_maps, virtual_maps, reference, reference_characters=phase, atol=atol,
        )
        subspaces.append(_serialize_subspace(result, root_block, data.energies_ev,
                           names.labels if names else {}, group, energy_atol_ev))
    return {
        "schema_version": 1, "task": "exciton", "channel": calculation.channel, "scope": scope,
        "metadata": calculation.metadata, "step": calculation.step,
        "q_fractional": [0, 0, 0], "kpoints": points.tolist(),
        "k_weights_raw": weights.tolist(), "little_group_order": group.order,
        "band_windows": [{"spin_code": spin, "occupied": [i + 1 for i in occ],
                          "virtual": [a + 1 for a in virt]}
                         for spin, (occ, virt) in windows.items()],
        "nph": int(data.x.shape[0]), "reference_backend": reference.backend,
        "label_source": names.source if names else "local irrep IDs",
        "tolerances": {"atol": atol, "symprec_angstrom": symprec,
                       "energy_atol_ev": energy_atol_ev,
                       "kpoint_atol": group.atol},
        "raw_normalization_maxabs": norm_error,
        "reference_characters": None if phase is None else [[z.real, z.imag] for z in phase],
        "subspaces": subspaces,
        "sha256": calculation.sha256,
    }
