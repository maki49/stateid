"""Little-group analysis of scalar orbitals at one sampled k point."""

import numpy as np

from stateid import __version__
from stateid._validation import matrix, metric, positive_tolerance
from stateid.bands import select_band_edges
from stateid.symmetry import (
    analyze_little_group, build_bloch_ao_operation, c3v_labels, irrep_labels,
    spgrep_irreps, symmetry_from_structure,
)
from stateid.symmetry.groups import real_array


def _maxabs(a):
    return float(np.max(np.abs(a)))


def _band_groups(numbers, bands):
    if not isinstance(bands, (list, tuple)) or not bands:
        raise ValueError("bands must be a nonempty list of band groups")
    lookup = {int(b): j for j, b in enumerate(numbers)}
    chosen = []
    for j, block in enumerate(bands):
        if (not isinstance(block, (list, tuple)) or not block
                or any(isinstance(b, bool) or not isinstance(b, (int, np.integer)) for b in block)
                or len(set(block)) != len(block)):
            raise ValueError("each band group must contain distinct integer labels")
        if any(b not in lookup for b in block):
            raise ValueError("requested band label is absent from the orbital data")
        chosen.append((f"subspace_{j + 1}", np.array([lookup[b] for b in block])))
    return chosen


def analyze_orbitals(orbitals, *, cell, ao_labels, kpoint_fractional, overlap,
                     full_occupation=None, hamiltonian_ry=None, bands=None,
                     labels="local", kpoint_name=None, kpoint_index=None,
                     k_weight_raw=None, metadata=None, sha256=None,
                     atol=1e-5, symprec=1e-6, energy_tol_ry=1e-6,
                     occupation_tol=1e-5, hamiltonian_tol_ry=1e-5):
    """Analyze scalar KS orbital subspaces at one sampled k point.

    Supply OrbitalData and the matching Structure, AO labels, fractional k
    and overlap matrix. Select bands by their labels in orbitals.band_numbers.
    Automatic band edges require energies, occupations and full_occupation.
    Supply H to check the eigen-equation and covariance.
    """
    tolerances = dict(atol=atol, symprec_angstrom=symprec, energy_tol_ry=energy_tol_ry,
                      occupation_tol=occupation_tol, hamiltonian_tol_ry=hamiltonian_tol_ry)
    for key, value in tolerances.items():
        if isinstance(value, (bool, np.bool_)):
            raise ValueError(f"{key} must be a positive number")
        tolerances[key] = positive_tolerance(value, key)
    if occupation_tol >= 0.5:
        raise ValueError("occupation_tol must be less than 0.5")
    if labels not in {"local", "c3v", "irrep"}:
        raise ValueError("labels must be local, c3v, or irrep")
    if labels == "irrep":
        if not isinstance(kpoint_name, str) or not kpoint_name.strip():
            raise ValueError("irrep labels require an explicit kpoint_name")
    elif kpoint_name is not None:
        raise ValueError("kpoint_name is only applicable to irrep labels")
    if orbitals.spin not in {"unspecified", "alpha", "beta"}:
        raise ValueError("spin must be unspecified, alpha, or beta")

    k = real_array(kpoint_fractional, (3,), "kpoint_fractional")
    c = matrix(orbitals.coefficients, "coefficients")
    nao, nband = c.shape
    if not nband or len(ao_labels) != nao or overlap is None:
        raise ValueError("require nonempty coefficients, matching AO labels and overlap")
    # Validate S, but keep the original entries for the raw C†SC and HC diagnostics.
    sk = matrix(overlap, "overlap")
    metric(sk, nao)
    numbers = np.asarray(orbitals.band_numbers)
    if (numbers.shape != (nband,) or numbers.dtype.kind not in "iu"
            or np.any(numbers < 1) or len(np.unique(numbers)) != nband):
        raise ValueError("band_numbers must give a distinct positive integer per column")
    energies = (None if orbitals.energies_ry is None
                else real_array(orbitals.energies_ry, (nband,), "energies_ry"))
    occupations = (None if orbitals.occupations is None
                   else real_array(orbitals.occupations, (nband,), "occupations"))
    norm_error = _maxabs(c.conj().T @ sk @ c - np.eye(nband))
    if not np.isfinite(norm_error) or norm_error > atol:
        raise ValueError(f"raw orbitals are not S-orthonormal: {norm_error:.3g}")

    edge_info = None
    if bands is None:
        if (energies is None or occupations is None or full_occupation is None
                or isinstance(full_occupation, (bool, np.bool_))):
            raise ValueError("band edges require energies_ry, occupations and full_occupation")
        edges = select_band_edges(energies, occupations, full_occupation=full_occupation,
                                  energy_tol=energy_tol_ry, occupation_tol=occupation_tol)
        chosen = [("local_valence_edge", edges.valence_indices),
                  ("local_conduction_edge", edges.conduction_indices)]
        edge_info = dict(gap_ry=edges.gap, full_occupation_raw=float(full_occupation))
    else:
        chosen = _band_groups(numbers, bands)

    w, t = symmetry_from_structure(cell.lattice_angstrom, cell.fractional_positions,
                                   cell.species_ids, symprec=symprec)
    basis = orbitals.basis_convention
    ref = spgrep_irreps(w, t, k, bloch_phase=basis.bloch_phase)
    ops = [build_bloch_ao_operation(cell.fractional_positions, cell.lattice_angstrom,
                                    cell.species, ao_labels, wg, k,
                                    translation_fractional=tg, basis_convention=basis, symprec=symprec)
           for wg, tg in zip(ref.group.rotations, ref.group.translations)]
    names = None
    if labels == "c3v":
        names = c3v_labels(ref, atol=atol)
    elif labels == "irrep":
        names = irrep_labels(ref, cell.lattice_angstrom, cell.fractional_positions,
                             cell.species_ids, kpoint_name, symprec=symprec, atol=atol)

    checks = dict(raw_normalization_maxabs=norm_error)
    if hamiltonian_ry is not None:
        hk = matrix(hamiltonian_ry, "hamiltonian_ry")
        if hk.shape != sk.shape or energies is None:
            raise ValueError("H must match S and requires energies_ry")
        if _maxabs(hk - hk.conj().T) > hamiltonian_tol_ry:
            raise ValueError("H must be Hermitian")
        eigen = _maxabs(hk @ c - (sk @ c) * energies)
        matrices = (op.matrix_at(k, atol=ref.group.atol) for op in ops)
        covariance = max(_maxabs(b.conj().T @ hk @ b - hk) for b in matrices)
        if not (eigen <= hamiltonian_tol_ry and covariance <= hamiltonian_tol_ry):
            raise ValueError("H/C/S consistency or Hamiltonian covariance exceeds tolerance")
        checks.update(eigen_equation_maxabs_ry=eigen, hamiltonian_covariance_maxabs_ry=covariance)

    analyses = []
    for title, columns in chosen:
        result = analyze_little_group(c[:, columns], ops, ref, sk, atol=atol)
        if not result.match.valid:
            raise ValueError(f"{title}: invalid irrep character decomposition")
        operations = []
        for j, (wg, tg, op, rep) in enumerate(zip(
                ref.group.rotations, ref.group.translations, ops, result.representations)):
            values = rep.eigenvalues
            operations.append(dict(
                index=j, rotation_fractional=wg.tolist(), translation_fractional=tg.tolist(),
                character_real=rep.character.real, character_imag=rep.character.imag,
                eigenvalues_real=values.real.tolist(), eigenvalues_imag=values.imag.tolist(),
                closure_error=rep.closure_error, ao_metric_error=rep.ao_metric_error,
                max_atom_error_angstrom=float(np.max(op.ao_operation.atom_errors))))
        analyses.append(dict(
            name=title, band_numbers=numbers[columns].tolist(),
            energies_ry=None if energies is None else energies[columns].tolist(),
            occupations_raw=None if occupations is None else occupations[columns].tolist(),
            irreps={names.labels[key] if names else key: n
                    for key, n in result.match.multiplicities.items()},
            local_irrep_ids=result.match.multiplicities, group_error=result.group_error,
            unitarity_error=result.unitarity_error, character_residual=result.match.residual,
            operations=operations,
            inversion_operation_indices=np.flatnonzero(
                np.all(ref.group.rotations == -np.eye(3), axis=(1, 2))).tolist()))
    return dict(
        schema_version=1, task="little_group", stateid_version=__version__,
        physical_scope="scalar KS orbital subspaces at one sampled k point",
        metadata={} if metadata is None else metadata, spin=orbitals.spin,
        kpoint_index=kpoint_index, kpoint_fractional=k.tolist(), k_weight_raw=k_weight_raw,
        nao=nao, little_group_order=ref.group.order, irrep_backend=ref.backend,
        label_source=names.source if names else "local IDs only; no conventional labels",
        selection="band_edges" if bands is None else "bands", band_edges=edge_info,
        checks=checks, tolerances=tolerances, subspaces=analyses, sha256={} if sha256 is None else sha256)
