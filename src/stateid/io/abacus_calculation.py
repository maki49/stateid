"""Load scalar or SOC KS orbitals, or one synchronized scalar ABACUS KS/TDA frame."""

from dataclasses import dataclass, replace
from pathlib import Path
import re

import numpy as np

from stateid._validation import metric, positive_tolerance
from stateid.models import AOLabel, KPointData, LRData, OrbitalData, Structure, TDAData
from stateid.realspace import k_cartesian_to_fractional
from .abacus import read_wavefunctions
from .abacus_lr import abacus_tda_files, read_abacus_tda
from .ao_labels import read_ao_labels
from .csr import read_csr
from .metadata import read_input_parameters, read_kpoints_info, read_scf_log, read_structure
from .reader import hash_file


@dataclass(frozen=True)
class AbacusTDACalculation:
    """KS orbitals and native TDA roots from a single evaluated geometry."""

    data: LRData
    cell: Structure
    kpoints: KPointData
    orbitals: tuple[tuple[OrbitalData, ...], ...]  # spin, then spatial k
    overlaps: np.ndarray  # (nk, nao, nao)
    occupied_counts: tuple[int, ...]  # all occupied KS bands, including core
    windows: dict[int, tuple[range, range]]  # zero-based LR occupied and virtual windows
    ao_labels: tuple[AOLabel, ...] | None
    parameters: dict[str, str]  # raw INPUT.info values
    metadata: dict
    sha256: dict[str, str]
    raw_normalization_maxabs: float
    step: int | None  # zero-based, None for static SCF
    channel: str | None = None

    def to_tda_data(self):
        """Convert the selected frame without reading any files again."""
        if self.channel is None:
            raise ValueError("the TDA spin channel is required")
        return TDAData(
            data=self.data, channel=self.channel, cell=self.cell,
            kpoints_fractional=self.kpoints.fractional, weights=self.kpoints.weights,
            orbital_coefficients=self.orbital_coefficients, overlaps=self.overlaps,
            occupied_counts=self.occupied_counts, windows=self.windows, ao_labels=self.ao_labels,
            unreduced=self.parameters.get("symmetry") == "-1", step=self.step,
            metadata=self.metadata, sha256=self.sha256,
            basis_convention=self.orbitals[0][0].basis_convention,
        )

    @property
    def orbital_coefficients(self):
        return tuple(tuple(orbital.coefficients for orbital in row) for row in self.orbitals)


def _wavefunction_files(out, nspin, nk, gamma_only, step):
    """Select one consistent file family as emitted by the single-step writers."""
    spin_ids = (1, 2) if nspin == 2 else (1,)
    if gamma_only:
        stems = [[f"wfs{spin}"] for spin in spin_ids]
    else:
        stems = [[f"wfk{k}" + (f"s{spin}" if nspin == 2 else "")
                  for k in range(1, nk + 1)] for spin in spin_ids]
    stem_families = [stems, [["wf"]]] if gamma_only and nspin == 1 else [stems]
    suffixes = ("g1", "") if step is None else (f"g{step + 1}",)
    families = [
        [[directory / f"{stem}{suffix}_nao.txt" for stem in row] for row in file_stems]
        for directory in (out / "WFC", out) for suffix in suffixes for file_stems in stem_families
    ]
    present = [paths for paths in families if any(path.is_file() for row in paths for path in row)]
    if len(present) != 1 or not all(path.is_file() for row in present[0] for path in row):
        raise ValueError("expected one complete single-step WFC family for all k and spin channels")
    return present[0]


def _read_ks(out, input_cell, points, nspin, gamma_only, occupation_tol, step):
    nk = len(points.indices)
    if gamma_only and (nk != 1 or np.max(np.abs(points.fractional)) > 1e-8):
        raise ValueError("gamma_only WFC requires a single Gamma point")
    paths = _wavefunction_files(out, nspin, nk, gamma_only, step)
    ionic_step = 1 if step is None else step + 1
    rows, occupied_counts = [], []
    for spin, row in enumerate(paths):
        counts = []
        orbitals = []
        for k, path in enumerate(row):
            data = read_wavefunctions(path, format="gamma_text" if gamma_only else "k_text",
                                      spin=("alpha", "beta")[spin] if nspin == 2 else "unspecified")
            if data.ionic_step is not None and data.ionic_step != ionic_step:
                raise ValueError(f"{path}: WFC header does not match ionic step {ionic_step}")
            if not gamma_only:
                actual_k = k_cartesian_to_fractional(data.k_cartesian, input_cell.lattice_vectors)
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
            orbitals.append(data)
        if len(set(counts)) != 1:
            raise ValueError("occupied band count differs across the k mesh")
        rows.append(tuple(orbitals))
        occupied_counts.append(counts[0])
    if len({orbital.coefficients.shape for row in rows for orbital in row}) != 1:
        raise ValueError("WFC dimensions differ across the k mesh or spin channels")
    return tuple(rows), tuple(occupied_counts), paths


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


def _file_variant(paths, *, optional=False):
    available = [path for path in paths if path.is_file()]
    if not available:
        if optional:
            return None
        raise FileNotFoundError("expected " + " or ".join(str(path) for path in paths))
    if len(available) != 1:
        raise ValueError(f"ambiguous output layout: {available}")
    return available[0]


def _check_positions(species, positions, cell, *, description):
    if species != cell.species:
        raise ValueError(f"{description} atom orders differ")
    delta = positions - cell.fractional_positions
    if not np.allclose(delta, np.rint(delta), atol=1e-7, rtol=0):
        raise ValueError(f"{description} fractional positions differ")


def _cell_for_step(run, out, step):
    original = read_structure(run / "STRU")
    if step is None:
        path = out / "STRU_FINAL"
        selected = read_structure(path)
        _check_positions(selected.species, selected.fractional_positions, original,
                         description="original and calculated geometries")
        cell = original
    else:
        ionic_step = step + 1
        path = out / f"STRU{ionic_step}"
        markers = re.findall(r"^# RELAX STEP\s+(\d+)\b", path.read_text(), re.M)
        if markers != [str(ionic_step)]:
            raise ValueError(f"{path}: expected an evaluated RELAX STEP {ionic_step} structure")
        selected = read_structure(path)
        if selected.species != original.species:
            raise ValueError("original and evaluated atom orders differ")
        if step == 0:
            _check_positions(selected.species, selected.fractional_positions, original,
                             description="original and first evaluated geometries")
        cell = selected
    if not np.allclose(selected.lattice_angstrom, original.lattice_angstrom, atol=1e-7, rtol=0):
        raise ValueError("original and calculated cells differ")
    return original, cell, path


def _converged_moments(log, species, spinor):
    """Read only the atom-resolved Cartesian/signed table following SCF convergence."""
    _, _, final = log.read_text().partition("#SCF IS CONVERGED#")
    lines = final.splitlines()
    header = ["Total", "Magnetism", "(uB)"] + (["x", "y", "z"] if spinor else [])
    starts = [i for i, line in enumerate(lines) if line.split() == header]
    if not starts:
        return None
    if len(starts) != 1:
        raise ValueError("ambiguous final atomic magnetism tables")
    start = starts[0] + 2
    counts, moments = {}, []
    for atom, element in enumerate(species):
        counts[element] = counts.get(element, 0) + 1
        fields = lines[start + atom].split() if start + atom < len(lines) else []
        if len(fields) != (4 if spinor else 2) or fields[0] != f"{element}{counts[element]}":
            raise ValueError("final atomic magnetism table disagrees with STRU atom order")
        moments.append(list(map(float, fields[1:])) if spinor else float(fields[1]))
    if start + len(species) >= len(lines) or set(lines[start + len(species)].strip()) != {"-"}:
        raise ValueError("unexpected number of rows in the final atomic magnetism table")
    if not np.all(np.isfinite(moments)):
        raise ValueError("final atomic moments must be finite")
    return moments


def _orbital_csr(path, cell, nao, spin_index):
    data = read_csr(path)
    if data.basis_size != nao or data.spin_index not in (None, spin_index):
        raise ValueError(f"{path}: CSR dimensions or spin index disagree with the WFC")
    if data.format == "abacus_new" and data.ionic_step != 1:
        raise ValueError(f"{path}: CSR header does not match the static SCF step")
    if data.lattice_vectors is not None and not np.allclose(
            data.lattice_vectors * data.lattice_constant_angstrom, cell.lattice_angstrom,
            atol=1e-5, rtol=0):
        raise ValueError("CSR/STRU physical cell mismatch")
    if data.fractional_positions is not None:
        _check_positions(data.species, data.fractional_positions, cell, description="CSR and STRU")
    return data


def read_abacus_magnetic_structure(run_directory, *, suffix="stateid"):
    """Read geometry and converged vector moments without opening orbital or matrix files."""
    run = Path(run_directory).resolve()
    out = run / f"OUT.{suffix}"
    log, input_info = out / "running_scf.log", out / "INPUT.info"
    meta, params = read_scf_log(log), read_input_parameters(input_info)
    if not meta["converged"] or params.get("calculation") != "scf":
        raise ValueError("magnetic structure requires a converged static SCF calculation")
    _, cell, final = _cell_for_step(run, out, None)
    nspin = int(params["nspin"])
    if nspin not in (1, 2, 4):
        raise ValueError("unsupported ABACUS nspin in magnetic structure")
    if nspin == 1:
        moments = np.zeros((len(cell.species), 3))
        source = "spin-unpolarized SCF"
    else:
        moments = _converged_moments(log, cell.species, nspin == 4)
        if moments is not None and nspin == 2:
            moments = np.column_stack((np.zeros((len(moments), 2)), moments))
        source = "running_scf.log final atomic magnetism (uB)"
    return cell, moments, source, (run / "STRU", final, input_info, log)


def read_abacus_orbital_inputs(run_directory, *, k_index=None, k_fractional=None,
                               spin="unspecified", suffix="stateid", read_hamiltonian=False,
                               full_occupation=None, spin_space=False):
    """Read the arguments for analyze_orbitals from one static LCAO run."""
    if (k_index is None) == (k_fractional is None):
        raise ValueError("specify exactly one of k_index and k_fractional")
    if not isinstance(suffix, str) or not suffix or Path(suffix).name != suffix:
        raise ValueError("suffix must be a nonempty directory suffix")
    run = Path(run_directory).resolve()
    out = run / f"OUT.{suffix}"
    files = [run / "STRU", out / "STRU_FINAL", out / "running_scf.log",
             out / "INPUT.info", out / "KPT.info"]
    meta = read_scf_log(out / "running_scf.log")
    if not meta["converged"]:
        raise ValueError("SCF did not converge")
    inp = read_input_parameters(out / "INPUT.info")
    if inp.get("basis_type") != "lcao" or inp.get("calculation") != "scf":
        raise ValueError("workflow requires a single LCAO SCF calculation")
    nspin = int(inp["nspin"])
    if nspin not in (1, 2, 4) or inp.get("gamma_only") not in {"0", "false"}:
        raise ValueError("workflow requires nspin=1/2/4 and gamma_only=0 complex WFC")
    soc = inp.get("lspinorb", "0").lower()
    if spin_space and (nspin != 4 or soc not in {"0", "false"}):
        raise ValueError("spin-space band projection requires nspin=4 without SOC")
    if nspin == 4:
        if not spin_space and soc not in {"1", "true"}:
            raise ValueError("nspin=4 without SOC requires a separate spin-space group analysis")
        if spin not in {"unspecified", "spinor"}:
            raise ValueError("nspin=4 requires the entire spinor")
        spin, channel = "spinor", 0
    elif soc not in {"0", "false"}:
        raise ValueError("SOC requires nspin=4 spinor coefficients")
    elif nspin == 1:
        if spin != "unspecified":
            raise ValueError("nspin=1 requires spin=unspecified")
        channel = 0
    else:
        if spin not in {"alpha", "beta"}:
            raise ValueError("nspin=2 requires an explicit alpha/beta spin")
        channel = ("alpha", "beta").index(spin)
    _, cell, _ = _cell_for_step(run, out, None)
    points = read_kpoints_info(out / "KPT.info")
    if k_index is not None:
        if isinstance(k_index, bool) or not isinstance(k_index, (int, np.integer)) or k_index < 1:
            raise ValueError("k_index must be a positive integer")
        candidates = np.flatnonzero(points.indices == k_index)
    else:
        point = np.asarray(k_fractional)
        if point.shape != (3,) or point.dtype.kind not in "iuf" or not np.all(np.isfinite(point)):
            raise ValueError("k_fractional must be a finite real three-vector")
        delta = points.fractional - point
        candidates = np.flatnonzero(np.max(abs(delta - np.rint(delta)), axis=1) < 1e-7)
    if len(candidates) != 1:
        raise ValueError("requested k point must match exactly one sampled KPT.info row")
    ik = int(candidates[0])
    k = points.fractional[ik]
    spin_suffixes = ("s4", "") if nspin == 4 else ((f"s{channel + 1}" if nspin == 2 else ""),)
    wfc_path = _file_variant([directory / f"wfk{ik + 1}{s}{step}_nao.txt"
                              for directory in (out / "WFC", out) for s in spin_suffixes
                              for step in ("g1", "")])
    label_path = _file_variant([out / "Orbital", out / "nao.txt"])
    sr_path = _file_variant([out / "srg1_nao.csr", out / "sr_nao.csr"])
    files.extend((wfc_path, label_path, sr_path))
    data = read_wavefunctions(wfc_path, format="k_text", spin=spin)
    actual_k = k_cartesian_to_fractional(data.k_cartesian, cell.lattice_vectors)
    if (data.k_index != channel * len(points.indices) + ik + 1
            or not np.allclose(actual_k, k, atol=1e-7, rtol=0)):
        raise ValueError("WFC k index/coordinate disagrees with metadata")
    if data.ionic_step not in (None, 1):
        raise ValueError("WFC header does not match the SCF step")
    labels = read_ao_labels(label_path)
    nao = len(labels) * (2 if nspin == 4 else 1)
    if data.coefficients.shape[0] != nao:
        raise ValueError("C/AO label dimensions differ")
    sr = _orbital_csr(sr_path, cell, nao, 1)
    if sr.fractional_positions is not None:
        # Preserve STRU precision in the lattice images used by the CSR/WFC writers.
        shifts = np.rint(sr.fractional_positions - cell.fractional_positions)
        cell = replace(cell, fractional_positions=cell.fractional_positions + shifts)
    hk = None
    if read_hamiltonian:
        hpath = _file_variant([out / f"hrs{channel + 1}{step}_nao.csr" for step in ("g1", "")])
        files.append(hpath)
        hr = _orbital_csr(hpath, cell, nao, channel + 1)
        if hr.fractional_positions is not None and not np.allclose(
                hr.fractional_positions, cell.fractional_positions, atol=1e-7, rtol=0):
            raise ValueError("H and S use different AO cell representatives")
        hk = hr.to_k(k, basis_convention=data.basis_convention)
    weight = float(points.weights[ik])
    if full_occupation is None:
        full_occupation = (2 if nspin == 1 else 1) * weight
    moments = None if nspin == 1 else _converged_moments(out / "running_scf.log", cell.species, nspin == 4)
    if nspin == 4:
        meta["spin_orbit_coupling"] = soc in {"1", "true"}
    if moments is not None:
        meta["magnetic_moments_source"] = "running_scf.log final atomic magnetism (uB)"
    return dict(
        cell=cell, orbitals=data, ao_labels=labels, kpoint_fractional=k,
        magnetic_moments=moments,
        kpoint_index=int(points.indices[ik]), k_weight_raw=weight, full_occupation=full_occupation,
        overlap=sr.to_k(k, basis_convention=data.basis_convention), hamiltonian_ry=hk,
        metadata=meta, sha256={str(path): hash_file(path) for path in files},
    )


def read_abacus_tda_calculation(run_directory, *, channel, suffix="stateid", step=None,
                                atol=1e-5, occupation_tol=1e-4, distribution=None):
    """Read scalar TDA and its KS reference from one ABACUS ks-lr run.

    Static SCF uses unnumbered native amplitude files. For a fixed-cell
    relaxation, step is the zero-based LR suffix. Geometry comes from the
    evaluated STRU{step+1} and S(R) must contain that ionic step and matching
    atom coordinates. WFC files must have that step suffix as well. Atomic
    orbital labels may be absent when only spin observables are needed.
    """
    positive_tolerance(atol)
    if positive_tolerance(occupation_tol, "occupation_tol") >= 0.5:
        raise ValueError("occupation_tol must be less than 0.5")
    if not isinstance(suffix, str) or not suffix or Path(suffix).name != suffix:
        raise ValueError("suffix must be a nonempty directory suffix")
    if step is not None:
        if (isinstance(step, (bool, np.bool_))
                or not isinstance(step, (int, np.integer)) or step < 0):
            raise ValueError("step must be a nonnegative integer LR file suffix")
        step = int(step)
    run = Path(run_directory).resolve()
    out = run / f"OUT.{suffix}"
    ionic_step = 1 if step is None else step + 1
    info = out / "INPUT.info"
    parameters = read_input_parameters(info)
    calculation = "scf" if step is None else "relax"
    if (parameters.get("basis_type") != "lcao" or parameters.get("calculation") != calculation
            or parameters.get("esolver_type") != "ks-lr"):
        raise ValueError(f"expected an LCAO ks-lr calculation with calculation={calculation}")
    if parameters.get("lr_solver") == "spectrum":
        raise ValueError("spectrum mode does not provide freshly solved TDA roots")
    if int(parameters.get("kpar", "1")) != 1:
        raise ValueError("native TDA reader requires one k-point pool")
    nspin = int(parameters["nspin"])
    if nspin not in (1, 2) or parameters.get("lspinorb", "0") not in {"0", "false"}:
        raise ValueError("requires collinear scalar WFC and no SOC")
    gamma_flag = parameters.get("gamma_only")
    if gamma_flag not in {"0", "1", "true", "false"}:
        raise ValueError("expected an explicit gamma_only value in INPUT.info")

    log = out / f"running_{calculation}.log"
    metadata = read_scf_log(log, ionic_step=None if step is None else ionic_step)
    if not metadata["converged"]:
        raise ValueError("SCF did not converge for the selected frame")
    input_cell, cell, evaluated = _cell_for_step(run, out, step)
    kpt_path = out / "KPT.info"
    kpoints = read_kpoints_info(kpt_path)
    orbitals, counts, wfc_paths = _read_ks(
        out, input_cell, kpoints, nspin, gamma_flag in {"1", "true"}, occupation_tol, step)
    nao, nband = orbitals[0][0].coefficients.shape
    windows = _lr_windows(parameters, channel, counts, nband)
    data = read_abacus_tda(out, channel=channel, nk=len(kpoints.indices), windows=windows,
                           step=step, distribution=distribution, atol=atol)

    overlap_variants = [out / f"srg{ionic_step}_nao.csr"]
    if step is None:
        overlap_variants.append(out / "sr_nao.csr")
    overlap_path = _file_variant(overlap_variants)
    real_overlap = read_csr(overlap_path)
    if (step is not None or real_overlap.format == "abacus_new") and real_overlap.ionic_step != ionic_step:
        raise ValueError(f"{overlap_path}: overlap header does not match ionic step {ionic_step}")
    if real_overlap.lattice_vectors is not None and not np.allclose(
            real_overlap.lattice_constant_angstrom * real_overlap.lattice_vectors,
            cell.lattice_angstrom, atol=1e-5, rtol=0):
        raise ValueError("CSR and STRU cells differ")
    if step is not None and real_overlap.fractional_positions is None:
        raise ValueError("relaxation requires positions in the selected overlap CSR header")
    if real_overlap.fractional_positions is not None:
        _check_positions(real_overlap.species, real_overlap.fractional_positions, cell,
                         description="CSR and evaluated geometry")
        # This is the atom-cell gauge used by the CSR writer.
        cell = replace(cell, fractional_positions=real_overlap.fractional_positions)
    if real_overlap.basis_size != nao:
        raise ValueError("WFC and S(R) dimensions differ")
    sk = real_overlap.to_k(kpoints.fractional, basis_convention=orbitals[0][0].basis_convention)
    overlaps = np.stack([metric(value, nao) for value in sk])
    identity = np.eye(nband)
    norm_error = max(float(np.max(np.abs(orbital.coefficients.conj().T @ overlap
                                         @ orbital.coefficients - identity)))
                     for row in orbitals for orbital, overlap in zip(row, overlaps))
    if norm_error > atol:
        raise ValueError(f"raw WFC coefficients are not S-orthonormal ({norm_error:.3g})")

    label_path = _file_variant([out / "Orbital", out / "nao.txt"], optional=True)
    ao_labels = None if label_path is None else read_ao_labels(label_path)
    if ao_labels is not None and (len(ao_labels) != nao or any(
            label.atom_index >= len(cell.species) or cell.species[label.atom_index] != label.species
            for label in ao_labels)):
        raise ValueError("AO labels disagree with WFC dimensions or STRU atom order")
    native_files = abacus_tda_files(out, channel=channel, step=step, distribution=distribution)
    files = [log, run / "STRU", evaluated, info, kpt_path, overlap_path, *native_files,
             *(file for row in wfc_paths for file in row)]
    if label_path is not None:
        files.append(label_path)
    return AbacusTDACalculation(
        data=data, cell=cell, kpoints=kpoints, orbitals=orbitals, overlaps=overlaps,
        occupied_counts=counts, windows=windows, ao_labels=ao_labels, parameters=parameters,
        metadata=metadata, sha256={str(path): hash_file(path) for path in files},
        raw_normalization_maxabs=norm_error, step=step, channel=channel)
