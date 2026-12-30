"""Spatial symmetry of fixed-momentum TDA roots on a symmetry-closed k mesh."""

from dataclasses import replace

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
from ._tda import prepare_tda, require_converged


def _serialize_subspace(result, names, group):
    diagnostics = result.symmetry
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
        "roots": list(result.roots),
        "energies_ev": result.energies_ev.tolist(),
        "irreps": {names.get(key, key): count for key, count in diagnostics.match.multiplicities.items()},
        "energy_commutator_maxabs_ev": result.energy_commutator_maxabs_ev,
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


def _ao_matrices(calculation, rotation, translation, permutation, symprec, k_atol):
    points = calculation.kpoints_fractional
    targets = points[permutation]
    if calculation.ao_matrix_builder is not None:
        matrices = calculation.ao_matrix_builder(rotation, translation, points, targets)
        if len(matrices) != len(points):
            raise ValueError("AO matrix builder must return one coefficient map per source k")
        return matrices

    cell, labels = calculation.cell, calculation.ao_labels
    gamma = build_bloch_ao_operation(cell.fractional_positions, cell.lattice_angstrom,
                                     cell.species, labels, rotation, np.zeros(3),
                                     translation_fractional=translation,
                                     basis_convention=calculation.basis_convention, symprec=symprec)
    atoms = [label.atom_index for label in labels]
    return [bloch_from_ao_operation(gamma.ao_operation, atoms, k, rotation).matrix_at(target, atol=k_atol)
            for k, target in zip(points, targets)]


def _orbital_sewings(calculation, group, permutations, *, total_state, atol, symprec):
    """Project each AO map at the hole and electron endpoints in the original MO gauges."""
    points, electrons = calculation.kpoints_fractional, calculation.electron_k_indices
    orbitals, overlaps = calculation.orbital_coefficients, calculation.overlaps
    blocks = []
    for spin in calculation.windows:
        for k in range(len(points)):
            occ, virt = calculation.transition_window(spin, k)
            blocks.append(ParticleHoleBlock(k, spin, len(occ), len(virt)))
    occupied_maps, virtual_maps, full_occupied_maps = [], [], []
    for rotation, translation, permutation in zip(group.rotations, group.translations, permutations):
        bloch = _ao_matrices(calculation, rotation, translation, permutation, symprec, group.atol)

        def sew(spin, k, bands, target_bands):
            target = permutation[k]
            return project_sewing_matrix(
                orbitals[spin][k][:, bands], orbitals[spin][target][:, target_bands],
                bloch[k], overlaps[k], overlaps[target],
                orthonormalize_basis=False, atol=atol,
            )

        occ_row, virt_row = [], []
        reference_row = [[] for _ in orbitals]
        for block in blocks:
            spin, k = block.spin, block.k_index
            occ, virt = calculation.transition_window(spin, k)
            target_occ, target_virt = calculation.transition_window(spin, permutation[k])
            hole_map = sew(spin, k, occ, target_occ)
            occ_row.append(hole_map)
            virt_row.append(sew(spin, electrons[k], virt, target_virt))
            if total_state:
                full = range(calculation.occupied_count(spin, k))
                target_full = range(calculation.occupied_count(spin, permutation[k]))
                reference_map = hole_map
                if occ != full or target_occ != target_full:
                    reference_map = sew(spin, k, full, target_full)
                reference_row[spin].append(reference_map)
        occupied_maps.append(occ_row)
        virtual_maps.append(virt_row)
        if total_state:
            # Both spin channels occupy the same orbitals in a restricted reference.
            full_occupied_maps.append(reference_row * (2 if len(orbitals) == 1 else 1))
    phase = None
    if total_state:
        phase = reference_determinant_characters(points, full_occupied_maps,
                                                 group, atol=atol)
    return blocks, occupied_maps, virtual_maps, phase


def _band_windows(calculation):
    records = []
    for spin, (occ, virt) in calculation.windows.items():
        if isinstance(occ, range) and isinstance(virt, range):
            records.append({"spin_code": spin, "occupied": [i + 1 for i in occ],
                            "virtual": [a + 1 for a in virt]})
        else:
            for k, electron in enumerate(calculation.electron_k_indices):
                occ, virt = calculation.transition_window(spin, k)
                records.append({"spin_code": spin, "hole_k_index": k, "electron_k_index": int(electron),
                                "occupied": [i + 1 for i in occ], "virtual": [a + 1 for a in virt]})
    return records


def _project_excitons(calculation, roots, scope, atol, symprec, energy_atol_ev):
    symprec = positive_tolerance(symprec, "symprec")
    positive_tolerance(energy_atol_ev, "energy_atol_ev")
    if scope not in {"excitation_operator", "total_state"}:
        raise ValueError("scope must be excitation_operator or total_state")
    calculation, norm_error = prepare_tda(calculation, atol)
    data = calculation.data
    cell, points = calculation.cell, calculation.kpoints_fractional
    weights = calculation.weights
    electrons, q = calculation.electron_k_indices, calculation.q_fractional
    if cell is None or (calculation.ao_labels is None and calculation.ao_matrix_builder is None):
        raise ValueError("exciton symmetry requires a cell and AO labels or an AO matrix builder")
    if not isinstance(roots, (list, tuple)) or not roots:
        raise ValueError("roots must contain at least one group of one-based root numbers")
    for block in roots:
        if (not isinstance(block, (list, tuple)) or not block
                or any(type(i) is not int or not 1 <= i <= len(data.energies_ev) for i in block)
                or len(set(block)) != len(block)):
            raise ValueError("each root group must contain distinct valid one-based root numbers")
        require_converged(data, block)

    rotations, translations = symmetry_from_structure(
        cell.lattice_angstrom, cell.fractional_positions, cell.species_ids, symprec=symprec)
    basis = calculation.basis_convention
    reference = spgrep_irreps(rotations, translations, q,
                              bloch_phase=basis.bloch_phase, atol=1e-7)
    group = reference.group
    permutations = kpoint_permutations(points, group, atol=group.atol)
    if not np.allclose(weights[permutations], weights, atol=1e-8, rtol=0):
        raise ValueError("k weights differ across a symmetry orbit")
    if not np.array_equal(permutations[:, electrons], electrons[permutations]):
        raise ValueError("symmetry operations must preserve the electron-hole pairing")

    blocks, occupied_maps, virtual_maps, phase = _orbital_sewings(
        calculation, group, permutations, total_state=(scope == "total_state"), atol=atol, symprec=symprec)
    results = []
    for root_block in roots:
        indices = np.asarray(root_block) - 1
        result = analyze_tda_exciton(
            data.x[:, indices], blocks, points,
            occupied_maps, virtual_maps, reference, electron_kpoints=points[electrons],
            reference_characters=phase, cell=cell, atol=atol,
        )
        selected = data.energies_ev[indices]
        delta = selected[:, None] - selected[None, :]
        error = max(float(np.max(np.abs(delta * rep.matrix)))
                    for rep in result.symmetry.representations)
        if error > energy_atol_ev:
            raise ValueError(f"roots {root_block} mix different excitation energies ({error:.3g} eV)")
        results.append(replace(result, roots=tuple(root_block), energies_ev=selected,
                               energy_commutator_maxabs_ev=error))
    return calculation, norm_error, tuple(results)


def project_excitons(calculation, *, roots, scope="excitation_operator",
                     atol=1e-5, symprec=1e-6, energy_atol_ev=1e-3):
    """Return checked ExcitonSymmetryAnalysis objects for selection rules.

    Use the same one-based root groups and checks as analyze_exciton.
    This keeps the matrices, Seitz representatives and reference phases.
    """
    return _project_excitons(calculation, roots, scope, atol, symprec, energy_atol_ev)[2]


def analyze_exciton(calculation, *, roots, labels="local", kpoint_name=None, scope="excitation_operator",
                    atol=1e-5, symprec=1e-6, energy_atol_ev=1e-3):
    """Analyze one-based root groups in the little group of TDAData.q_fractional.

    Use the occupied orbitals at k and virtual orbitals at electron_k_indices[k].
    For total_state, include the phase of the complete zero-momentum determinant.
    Conventional IrRep labels at finite q require an explicit table kpoint_name.
    """
    if labels not in {"local", "c3v", "irrep"}:
        raise ValueError("labels must be local, c3v, or irrep")
    if labels == "irrep":
        if kpoint_name is None and np.allclose(calculation.q_fractional, 0, atol=1e-7, rtol=0):
            kpoint_name = "GM"
        if not isinstance(kpoint_name, str) or not kpoint_name.strip():
            raise ValueError("irrep labels at finite q require an explicit kpoint_name")
    elif kpoint_name is not None:
        raise ValueError("kpoint_name is only applicable to irrep labels")

    calculation, norm_error, results = _project_excitons(
        calculation, roots, scope, atol, symprec, energy_atol_ev)
    data, cell = calculation.data, calculation.cell
    points, weights = calculation.kpoints_fractional, calculation.weights
    electrons, q = calculation.electron_k_indices, calculation.q_fractional
    reference = results[0].symmetry.reference
    phase, group = results[0].reference_characters, reference.group
    if labels == "irrep":
        names = irrep_labels(reference, cell.lattice_angstrom, cell.fractional_positions,
                             cell.species_ids, kpoint_name, symprec=symprec, atol=atol)
    elif labels == "c3v":
        names = c3v_labels(reference, atol=atol)
    else:
        names = None

    subspaces = [_serialize_subspace(result, names.labels if names else {}, group)
                 for result in results]
    return {
        "schema_version": 1, "task": "exciton", "channel": calculation.channel, "scope": scope,
        "metadata": calculation.metadata, "step": calculation.step,
        "q_fractional": q.tolist(), "kpoints": points.tolist(), "hole_kpoints": points.tolist(),
        "electron_kpoints": points[electrons].tolist(), "electron_k_indices": electrons.tolist(),
        "k_weights_raw": weights.tolist(), "little_group_order": group.order,
        "band_windows": _band_windows(calculation),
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
