"""Little-group analysis of scalar orbitals and SOC spinors at one sampled k point."""

import numpy as np

from stateid import __version__
from stateid._validation import matrix, metric, positive_tolerance
from stateid.bands import select_band_edges
from stateid.symmetry import (
    analyze_little_group, build_bloch_ao_operation, c3v_labels, irrep_labels,
    spgrep_irreps, symmetry_from_structure,
)
from stateid.symmetry.groups import real_array
from stateid.symmetry.tables import decompose_characters
from .spin_space import spin_space_references
from stateid.symmetry.magnetic import (
    analyze_magnetic_subspace, magnetic_spinor_reference, project_spinor_subspace, symmetry_from_moments,
)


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


def _orbital_operations(cell, ao_labels, basis, k, ref, spinor, symprec):
    matrices, atom_errors = [], []
    group = ref.group
    for i, (w, t) in enumerate(zip(group.rotations, group.translations)):
        source = -k if spinor and group.time_reversals[i] else k
        op = build_bloch_ao_operation(cell.fractional_positions, cell.lattice_angstrom,
                                      cell.species, ao_labels, w, source, translation_fractional=t,
                                      basis_convention=basis, symprec=symprec)
        spatial = op.matrix_at(k, atol=group.atol)
        matrices.append(np.kron(spatial, ref.spin_matrices[i]) if spinor else spatial)
        atom_errors.append(float(np.max(op.ao_operation.atom_errors)))
    return matrices, atom_errors


def _operation_record(i, group, rep, atom_error):
    anti = group.time_reversals is not None and bool(group.time_reversals[i])
    record = dict(index=i, rotation_fractional=group.rotations[i].tolist(),
                  translation_fractional=group.translations[i].tolist(),
                  closure_error=rep.closure_error, ao_metric_error=rep.ao_metric_error,
                  max_atom_error_angstrom=atom_error)
    if group.time_reversals is not None:
        record["antiunitary"] = anti
    if anti:
        square = rep.matrix @ rep.matrix.conj()
        values = np.linalg.eigvals(square)
        record.update(square_operation_index=int(group.multiplication[i, i]),
                      square_eigenvalues_real=values.real.tolist(),
                      square_eigenvalues_imag=values.imag.tolist())
    else:
        char, values = np.trace(rep.matrix), np.linalg.eigvals(rep.matrix)
        record.update(character_real=char.real, character_imag=char.imag,
                      eigenvalues_real=values.real.tolist(), eigenvalues_imag=values.imag.tolist())
    return record


def analyze_orbitals(orbitals, *, cell, ao_labels, kpoint_fractional, overlap,
                     full_occupation=None, hamiltonian_ry=None, bands=None,
                     labels="local", kpoint_name=None, kpoint_index=None,
                     k_weight_raw=None, metadata=None, sha256=None, magnetic_moments=None,
                     atol=1e-5, symprec=1e-6, mag_symprec=1e-5, energy_tol_ry=1e-6,
                     occupation_tol=1e-5, hamiltonian_tol_ry=1e-5, spin_space=None):
    """Analyze KS subspaces at one k. Spinor AO rows are (spatial AO, up/down).

    Supply OrbitalData and the matching Structure, AO labels, fractional k
    and overlap matrix. Select bands by their labels in orbitals.band_numbers.
    Automatic band edges require energies, occupations and full_occupation.
    Supply H to check the eigen-equation and covariance. Converged site moments
    are signed scalars for a collinear channel and Cartesian vectors for spinors.
    For ordered SOC-free spinors pass spin_space={} or supply ssgreps_root and
    spin_frame in that dictionary to identify and compare the two SSG references.
    """
    tolerances = dict(atol=atol, symprec_angstrom=symprec, mag_symprec_ub=mag_symprec,
                      energy_tol_ry=energy_tol_ry,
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
    spinor = orbitals.spin == "spinor"
    if orbitals.spin not in {"unspecified", "alpha", "beta", "spinor"}:
        raise ValueError("spin must be unspecified, alpha, beta, or spinor")
    if spinor and labels != "local":
        raise ValueError("spinor corepresentations require labels.mode=local")
    if magnetic_moments is not None and orbitals.spin == "unspecified":
        raise ValueError("magnetic_moments require an explicit spin channel or spinor")
    if magnetic_moments is None and spinor:
        raise ValueError("spinor analysis requires converged magnetic_moments (explicit zero vectors for nonmagnetic SOC)")
    if spin_space is not None and (not spinor or not isinstance(spin_space, dict)
                                   or spin_space.keys() - {"ssgreps_root", "spin_frame", "include_matrices"}):
        raise ValueError("spin_space requires SOC-free spinors and supported reference options")
    if spin_space is not None and (metadata or {}).get("spin_orbit_coupling") is True:
        raise ValueError("spin-space analysis requires SOC-free orbitals")
    if spin_space is None and (metadata or {}).get("spin_orbit_coupling") is False and spinor:
        raise ValueError("SOC-free spinors require spin_space analysis")

    k = real_array(kpoint_fractional, (3,), "kpoint_fractional")
    c = matrix(orbitals.coefficients, "coefficients")
    nao, nband = c.shape
    if not nband or len(ao_labels) * (2 if spinor else 1) != nao or overlap is None:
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

    basis = orbitals.basis_convention
    if spin_space is not None:
        ssg_info, (ref,) = spin_space_references(cell, magnetic_moments, [k],
            bloch_phase=basis.bloch_phase, symprec=symprec, mag_symprec=mag_symprec, **spin_space)
    elif spinor:
        w, t, reversal = symmetry_from_moments(cell, magnetic_moments, spinor=True,
                                               symprec=symprec, mag_symprec=mag_symprec)
        ref = magnetic_spinor_reference(cell.lattice_angstrom, w, t, reversal, k,
                                       bloch_phase=basis.bloch_phase)
    else:
        if magnetic_moments is None:
            w, t = symmetry_from_structure(cell.lattice_angstrom, cell.fractional_positions,
                                           cell.species_ids, symprec=symprec)
        else:
            w, t, _ = symmetry_from_moments(cell, magnetic_moments, spinor=False,
                                            symprec=symprec, mag_symprec=mag_symprec)
        ref = spgrep_irreps(w, t, k, bloch_phase=basis.bloch_phase)
    anti = ref.group.time_reversals if spinor else np.zeros(ref.group.order, dtype=bool)
    ops, atom_errors = _orbital_operations(cell, ao_labels, basis, k, ref, spinor, symprec)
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
        covariance = max(_maxabs(b.conj().T @ hk @ b - (hk.conj() if a else hk))
                         for b, a in zip(ops, anti))
        if not (eigen <= hamiltonian_tol_ry and covariance <= hamiltonian_tol_ry):
            raise ValueError(f"H/C/S consistency or Hamiltonian covariance exceeds tolerance "
                             f"(eigen-equation {eigen:.3g} Ry, covariance {covariance:.3g} Ry)")
        checks.update(eigen_equation_maxabs_ry=eigen, hamiltonian_covariance_maxabs_ry=covariance)

    analyses = []
    for title, columns in chosen:
        extra = {}
        if spin_space is not None:
            reps, unitarity, law = project_spinor_subspace(c[:, columns], ops, ref.group, sk, atol=atol)
            chi = [np.trace(reps[i].matrix) for i in np.flatnonzero(~anti)]
            catalog = ref.report["corepresentations"]
            rows = {r["ssgreps"]: row for r, row in zip(catalog, ref.characters)}
            norms = [{"a": 1, "b": 4, "c": 2, None: 1}[r["wigner_type"]] for r in catalog]
            match = decompose_characters(chi, rows, squared_norms=norms, atol=atol)
            if not match.valid:
                raise ValueError("invalid spin-space corepresentation decomposition")
            counts = match.multiplicities
            extra["irssg_multiplicities"] = {r["irssg"]: counts[r["ssgreps"]] for r in catalog
                                               if r["ssgreps"] in counts}
        elif spinor:
            reps, match, counts, unitarity, law = analyze_magnetic_subspace(
                c[:, columns], ops, ref, sk, atol=atol)
            extra["unitary_irrep_multiplicities"] = match.multiplicities
        else:
            result = analyze_little_group(c[:, columns], ops, ref, sk, atol=atol)
            reps, match = result.representations, result.match
            counts, unitarity, law = match.multiplicities, result.unitarity_error, result.group_error
            if not match.valid:
                raise ValueError(f"{title}: invalid irrep character decomposition")
        if magnetic_moments is not None and energies is not None:
            diff = energies[columns, None] - energies[None, columns]
            residual = max(_maxabs(diff * r.matrix) for r in reps)
            if residual > energy_tol_ry:
                raise ValueError(f"{title}: symmetry mixes states of different energies ({residual:.3g} Ry)")
            extra["energy_covariance_maxabs_ry"] = residual
        operations = [_operation_record(i, ref.group, rep, atom_errors[i]) for i, rep in enumerate(reps)]
        if spin_space is not None:
            for op, rep, entry in zip(operations, reps, ref.report["operations"]):
                op.update(ssgreps_id=entry["ssgreps_id"], irssg_id=entry["irssg_id"])
                if spin_space.get("include_matrices"):
                    op.update(matrix_real=rep.matrix.real.tolist(), matrix_imag=rep.matrix.imag.tolist())
        analyses.append(dict(
            name=title, band_numbers=numbers[columns].tolist(),
            energies_ry=None if energies is None else energies[columns].tolist(),
            occupations_raw=None if occupations is None else occupations[columns].tolist(),
            irreps={names.labels[key] if names else key: n for key, n in counts.items()},
            local_irrep_ids=counts, group_error=law,
            unitarity_error=unitarity, character_residual=match.residual, **extra,
            operations=operations,
            inversion_operation_indices=np.flatnonzero(
                ~anti & np.all(ref.group.rotations == -np.eye(3), axis=(1, 2))).tolist()))
    details = {}
    scope = "scalar KS orbital subspaces at one sampled k point"
    if orbitals.spin in {"alpha", "beta"}:
        scope = "unitary spatial little group of one collinear KS spin channel"
        if magnetic_moments is None and hamiltonian_ry is None:
            scope = "geometric little-group projection of one collinear spin channel; magnetic symmetry unverified"
    if magnetic_moments is not None:
        details["magnetic_moments_ub"] = np.asarray(magnetic_moments).tolist()
    if spin_space is not None:
        scope = "double-valued spin-space little group of SOC-free KS spinors at one sampled k point"
        details.update(spin_space_group=ssg_info, spin_space_table=ref.report,
                       spatial_nao=len(ao_labels), spinor_row_order="spatial AO, then up/down",
                       unitary_order=int(sum(~anti)), antiunitary_order=int(anti.sum()))
    elif spinor:
        scope = "double-valued magnetic little group of SOC KS spinors at one sampled k point"
        details.update(spatial_nao=len(ao_labels), spinor_row_order="spatial AO, then up/down",
                       unitary_order=len(ref.unitary_indices), antiunitary_order=int(anti.sum()),
                       representation_catalog={key: dict(wigner_type=value.wigner_type,
                           dimension=value.dimension, unitary_constituents=list(value.constituents))
                           for key, value in ref.coreps.items()})
    return dict(
        schema_version=1, task="spin_space_group" if spin_space is not None else "little_group", stateid_version=__version__,
        physical_scope=scope, **details,
        metadata={} if metadata is None else metadata, spin=orbitals.spin,
        kpoint_index=kpoint_index, kpoint_fractional=k.tolist(), k_weight_raw=k_weight_raw,
        nao=nao, little_group_order=ref.group.order, irrep_backend="SSGReps + IRSSG" if spin_space is not None else ref.backend,
        label_source=("SSGReps local IDs and matched IRSSG symbols" if spin_space is not None else
                      names.source if names else "local IDs only; no conventional labels"),
        selection="band_edges" if bands is None else "bands", band_edges=edge_info,
        checks=checks, tolerances=tolerances, subspaces=analyses, sha256={} if sha256 is None else sha256)
