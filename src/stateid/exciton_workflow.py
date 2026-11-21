"""Analyze Q=0 ABACUS LR-TDDFT/TDA roots from a single geometry."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from stateid._validation import positive_tolerance
from stateid.io import (
    AbacusLRDistribution, abacus_tda_files, read_abacus_tda, read_ao_labels,
    read_csr, read_input_parameters, read_kpoints_info, read_scf_log,
    read_structure, read_wavefunctions,
)
from stateid.realspace import k_cartesian_to_fractional
from stateid.symmetry import (
    bloch_from_ao_operation, build_bloch_ao_operation, c3v_labels, irrep_labels,
    project_sewing_matrix, spgrep_irreps, symmetry_from_structure,
)
from stateid.symmetry.exciton import (
    ParticleHoleBlock, analyze_tda_exciton, kpoint_permutations,
    reference_determinant_characters,
)


def _only_file(paths):
    matches = [path for path in paths if path.is_file()]
    if not matches:
        raise FileNotFoundError("expected " + " or ".join(str(path) for path in paths))
    if len(matches) != 1:
        raise ValueError(f"ambiguous output layout: {matches}")
    return matches[0]


def _wavefunction_files(out, nspin, nk, gamma_only):
    """Select one consistent file family as emitted by the single-step writers."""
    spin_ids = (1, 2) if nspin == 2 else (1,)
    if gamma_only:
        stems = [[f"wfs{spin}"] for spin in spin_ids]
    else:
        stems = [[f"wfk{k}" + (f"s{spin}" if nspin == 2 else "")
                  for k in range(1, nk + 1)] for spin in spin_ids]
    stem_families = [stems, [["wf"]]] if gamma_only and nspin == 1 else [stems]
    families = [
        [[directory / f"{stem}{step}_nao.txt" for stem in row] for row in file_stems]
        for directory in (out / "WFC", out) for step in ("g1", "") for file_stems in stem_families
    ]
    present = [paths for paths in families if any(path.is_file() for row in paths for path in row)]
    if len(present) != 1 or not all(path.is_file() for row in present[0] for path in row):
        raise ValueError("expected one complete single-step WFC family for all k and spin channels")
    return present[0]


def _read_ks(out, cell, points, nspin, gamma_only, occupation_tol):
    nk = len(points.indices)
    if gamma_only and (nk != 1 or np.max(np.abs(points.fractional)) > 1e-8):
        raise ValueError("gamma_only WFC requires a single Gamma point")
    paths = _wavefunction_files(out, nspin, nk, gamma_only)
    rows, occupied_counts = [], []
    for spin, row in enumerate(paths):
        counts = []
        orbitals = []
        for k, path in enumerate(row):
            data = read_wavefunctions(path, format="gamma_text" if gamma_only else "k_text",
                                      spin=("alpha", "beta")[spin] if nspin == 2 else "unspecified")
            if not gamma_only:
                actual_k = k_cartesian_to_fractional(data.k_cartesian, cell.lattice_vectors)
                if data.k_index != spin * nk + k + 1 or not np.allclose(
                        actual_k, points.fractional[k], atol=1e-7, rtol=0):
                    raise ValueError(f"{path}: WFC k index or coordinates disagree with KPT.info")
            weight = float(points.weights[k])
            if weight <= 0:
                raise ValueError("positive KPT.info weights are required to recover occupations")
            fraction = data.occupations / (weight * (2 if nspin == 1 else 1))
            occupied = np.abs(fraction - 1) <= occupation_tol
            if not np.all(occupied | (np.abs(fraction) <= occupation_tol)):
                raise ValueError(f"{path}: fractional or inconsistent occupations")
            count = int(np.count_nonzero(occupied))
            if not np.array_equal(occupied, np.arange(len(occupied)) < count):
                raise ValueError(f"{path}: occupied bands must be a contiguous KS prefix")
            counts.append(count)
            orbitals.append(data.coefficients)
        if len(set(counts)) != 1:
            raise ValueError("occupied band count differs across the k mesh")
        rows.append(orbitals)
        occupied_counts.append(counts[0])
    if len({matrix.shape for row in rows for matrix in row}) != 1:
        raise ValueError("WFC dimensions differ across the k mesh or spin channels")
    return rows, occupied_counts, paths


def _lr_windows(parameters, channel, occupied_counts, nband):
    """Reproduce the shared core cutoff and spin-specific HOMO boundary."""
    if channel not in {"singlet", "triplet", "openshell"}:
        raise ValueError("channel must be singlet, triplet, or openshell")
    if (channel == "openshell") != (len(occupied_counts) == 2):
        raise ValueError("singlet/triplet require scalar nspin=1; openshell requires nspin=2")
    largest = max(occupied_counts)
    requested_occ, requested_virt = int(parameters["nocc"]), int(parameters["nvirt"])
    core = largest - (largest if requested_occ <= 0 else min(requested_occ, largest))
    stop = largest + (nband - largest if requested_virt <= 0 else min(requested_virt, nband - largest))
    if not all(core < count < stop for count in occupied_counts):
        raise ValueError("no complete occupied/virtual LR window")
    return {spin: (range(core, count), range(count, stop))
            for spin, count in enumerate(occupied_counts)}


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
                          distribution=None):
    """Return checked irreps for explicit groups of one-based native root numbers.

    SCF and LR must be from the same static ks-lr run. The default labels the
    excitation operator. Scope "total_state" also verifies the full occupied
    reference and includes its determinant character. All sampled k points
    must be closed under the spatial group, without symmetry unfolding.
    """
    positive_tolerance(atol)
    positive_tolerance(symprec, "symprec")
    if positive_tolerance(occupation_tol, "occupation_tol") >= 0.5:
        raise ValueError("occupation_tol must be less than 0.5")
    positive_tolerance(energy_atol_ev, "energy_atol_ev")
    if scope not in {"excitation_operator", "total_state"}:
        raise ValueError("scope must be excitation_operator or total_state")
    if labels not in {"local", "c3v", "irrep"}:
        raise ValueError("labels must be local, c3v, or irrep")
    if not isinstance(suffix, str) or not suffix or Path(suffix).name != suffix:
        raise ValueError("suffix must be a nonempty directory suffix")
    run = Path(run_directory).resolve()
    out = run / f"OUT.{suffix}"
    log = out / "running_scf.log"
    metadata = read_scf_log(log)
    if not metadata["converged"]:
        raise ValueError("SCF did not converge")
    parameters = read_input_parameters(out / "INPUT.info")
    if (parameters.get("basis_type") != "lcao" or parameters.get("calculation") != "scf"
            or parameters.get("esolver_type") != "ks-lr"):
        raise ValueError("expected a static LCAO ks-lr calculation")
    if parameters.get("lr_solver") == "spectrum":
        raise ValueError("spectrum mode does not provide freshly solved TDA roots")
    nspin = int(parameters["nspin"])
    if nspin not in (1, 2) or parameters.get("lspinorb", "0") not in {"0", "false"}:
        raise ValueError("requires collinear scalar WFC and no SOC")
    gamma_flag = parameters.get("gamma_only")
    if gamma_flag not in {"0", "1", "true", "false"}:
        raise ValueError("expected an explicit gamma_only value in INPUT.info")
    cell = read_structure(run / "STRU")
    final_path = out / "STRU_FINAL"
    final = read_structure(final_path)
    if final.species != cell.species:
        raise ValueError("original and calculated atom orders differ")
    delta = final.fractional_positions - cell.fractional_positions
    if (not np.allclose(
            final.lattice_angstrom, cell.lattice_angstrom, atol=1e-7, rtol=0)
            or not np.allclose(delta, np.rint(delta), atol=1e-7, rtol=0)):
        raise ValueError("original and calculated geometries differ")
    kpoints = read_kpoints_info(out / "KPT.info")
    orbitals, counts, wfc_paths = _read_ks(out, cell, kpoints, nspin,
                                          gamma_flag in {"1", "true"}, occupation_tol)
    windows = _lr_windows(parameters, channel, counts, orbitals[0][0].shape[1])
    data = read_abacus_tda(out, channel=channel, nk=len(kpoints.indices), windows=windows,
                           distribution=distribution, atol=atol)
    if not isinstance(roots, (list, tuple)) or not roots:
        raise ValueError("roots must contain at least one group of one-based root numbers")
    for block in roots:
        if (not isinstance(block, (list, tuple)) or not block
                or any(type(i) is not int or not 1 <= i <= len(data.energies_ev) for i in block)
                or len(set(block)) != len(block)):
            raise ValueError("each root group must contain distinct valid one-based root numbers")

    label_path = _only_file([out / "Orbital", out / "nao.txt"])
    overlap_path = _only_file([out / "srg1_nao.csr", out / "sr_nao.csr"])
    ao_labels = read_ao_labels(label_path)
    real_overlap = read_csr(overlap_path)
    if real_overlap.lattice_vectors is not None and not np.allclose(
            real_overlap.lattice_constant_angstrom * real_overlap.lattice_vectors,
            cell.lattice_angstrom, atol=1e-5, rtol=0):
        raise ValueError("CSR and STRU cells differ")
    overlaps = real_overlap.to_k(kpoints.fractional)
    if real_overlap.basis_size != len(ao_labels) or orbitals[0][0].shape[0] != len(ao_labels):
        raise ValueError("C/S/AO dimensions differ")
    norm_error = max(float(np.max(np.abs(c.conj().T @ overlap @ c - np.eye(c.shape[1]))))
                     for row in orbitals for c, overlap in zip(row, overlaps))
    if norm_error > atol:
        raise ValueError(f"raw WFC coefficients are not S-orthonormal ({norm_error:.3g})")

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
            full_occupied_maps.append(spin_maps * (2 if nspin == 1 else 1))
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
    native_files = abacus_tda_files(out, channel=channel, distribution=distribution)
    files = [log, run / "STRU", final_path, out / "INPUT.info", out / "KPT.info",
             label_path, overlap_path, *native_files,
             *(file for row in wfc_paths for file in row)]
    return {
        "schema_version": 1, "task": "exciton", "channel": channel, "scope": scope,
        "metadata": metadata, "q_fractional": [0, 0, 0], "kpoints": kpoints.fractional.tolist(),
        "k_weights_raw": kpoints.weights.tolist(), "little_group_order": group.order,
        "band_windows": [{"spin_code": spin, "occupied": [i + 1 for i in occ],
                          "virtual": [a + 1 for a in virt]}
                         for spin, (occ, virt) in windows.items()],
        "nph": int(data.x.shape[0]), "reference_backend": reference.backend,
        "label_source": names.source if names else "local irrep IDs",
        "tolerances": {"atol": atol, "symprec_angstrom": symprec,
                       "occupation_tol": occupation_tol, "energy_atol_ev": energy_atol_ev,
                       "kpoint_atol": group.atol},
        "raw_normalization_maxabs": norm_error,
        "reference_characters": None if phase is None else [[z.real, z.imag] for z in phase],
        "subspaces": subspaces,
        "sha256": {str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in files},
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
