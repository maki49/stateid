"""FHI-aims periodic geometry, ELSI SCF matrices and text band output."""

from collections import Counter
from pathlib import Path
import re

import numpy as np

from stateid.models import AOLabel, BasisConvention, OrbitalData, Structure
from .elsi import read_elsi_csc
from .errors import UnsupportedFormatError
from .reader import hash_file


_BASIS = BasisConvention(bloch_phase=1, bloch_ratom=0, coeff_m_negative="1_M", coeff_m_positive="1_M")


def _map_to_center_cell(fractional):
    """Match FHI-aims map_to_center_cell, including its shift at cell boundaries."""
    # Fortran NINT rounds half integers away from zero.
    remainder, integer = np.modf(fractional - 1e-8)
    nearest = integer + np.sign(remainder) * (np.abs(remainder) >= .5)
    return fractional - nearest


def _band_rows(text, quantity, band_segment, k_index):
    header = (rf"^# Complex {quantity} for band number\s+(\d+), k-point number\s+(\d+), "
              r"at relative reciprocal-space coordinates: (.+)$")
    points = re.findall(header, text, re.M)
    if len(points) != 1:
        raise UnsupportedFormatError(f"expected one FHI-aims {quantity} header")
    segment, index, coordinates = points[0]
    if (int(segment), int(index)) != (band_segment, k_index):
        raise ValueError(f"unexpected band segment or k-point number in {quantity}")
    k = np.array(coordinates.split(), float)
    if k.shape != (3,) or not np.all(np.isfinite(k)):
        raise ValueError(f"invalid k-point coordinates in {quantity}")
    rows = [line.split() for line in text.splitlines() if line.strip() and not line.startswith("#")]
    return k, rows


def _complex_matrix(rows, shape):
    values = np.array(rows, float)
    if values.shape != (shape[0], 2 * shape[1]) or not np.all(np.isfinite(values)):
        raise ValueError("invalid FHI-aims matrix dimensions or entries")
    return values[:, 0::2] + 1j * values[:, 1::2]


def _ao_labels(rows, species):
    """Read complete radial shells in increasing basis index order."""
    labels = []
    shells = Counter()
    while len(labels) < len(rows):
        row = rows[len(labels)]
        if len(row) < 6 or row[2] not in ("atomic", "hydro") or row[4] not in ("s", "p", "d"):
            raise UnsupportedFormatError("expected FHI-aims atomic or hydro s/p/d orbitals")
        atom = int(row[1]) - 1
        ell = "spd".index(row[4])
        if not 0 <= atom < len(species) or int(row[3]) <= ell:
            raise ValueError("invalid FHI-aims atom or principal quantum number")

        # Different radial functions can have the same n and l in FHI-aims.
        shells[atom, ell] += 1
        for m in range(-ell, ell + 1):
            index = len(labels)
            if index >= len(rows) or len(rows[index]) < 6 or rows[index][1:5] != row[1:5]:
                raise ValueError("incomplete FHI-aims radial shell")
            if int(rows[index][0]) != index + 1 or int(rows[index][5]) != m:
                raise ValueError("invalid FHI-aims basis index or magnetic quantum number")
            labels.append(AOLabel(atom, species[atom], ell, shells[atom, ell], m))
    if len({label.atom_index for label in labels}) != len(species):
        raise ValueError("FHI-aims basis must cover every atom")
    return tuple(labels)


def _basis_rows(path):
    """Convert basis-indices.out to the label columns used by the band writer."""
    lines = path.read_text().strip().splitlines()
    if lines and lines[0].split() == ["fn.", "type", "at.", "n", "l", "m"]:
        lines = lines[1:]
    elif lines and lines[0].strip() == "$basis.indices.aims" and lines[-1].strip() == "$end":
        lines = lines[1:-1]
    else:
        raise UnsupportedFormatError("expected FHI-aims basis-indices.out")
    rows = []
    for line in lines:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        index, kind, atom, n, ell, m = line.split()
        if ell not in ("0", "1", "2"):
            raise UnsupportedFormatError("expected s/p/d orbitals in basis-indices.out")
        rows.append([index, atom, kind, n, "spd"[int(ell)], m])
    return rows


def _scf_kpoint(log, k_index):
    """Recover an unshifted grid point from the six decimals in aims.out."""
    points = re.findall(rf"^\s*\| k-point:\s+{k_index} at\s+(.+?)\s*, weight:\s+(\S+)", log, re.M)
    grids = re.findall(r"^\s*k_grid\s+(\d+)\s+(\d+)\s+(\d+)", log, re.M)
    if len(points) != 1 or len(grids) != 1:
        raise ValueError(f"expected one k_grid and k point {k_index} in output k_point_list")
    printed = np.array(points[0][0].split(), float)
    weight = float(points[0][1])
    grid = np.array(grids[0], int)
    if (printed.shape != (3,) or not np.all(np.isfinite(printed)) or np.any(grid < 1)
            or not np.isfinite(weight) or weight <= 0):
        raise ValueError("invalid FHI-aims k point, grid or weight")
    k = np.rint(printed * grid) / grid
    if not np.allclose(k, printed, atol=5e-7, rtol=0):
        raise UnsupportedFormatError("expected an unshifted FHI-aims k grid")
    return k, weight


def _scf_states(log, k_index, k, nao):
    """Read occupations and KS energies from the converged iteration."""
    scf = log.partition("Self-consistency cycle converged.")[0]
    final = scf.rpartition("Begin self-consistency iteration #")[2]
    _, marker, table = final.rpartition("Writing Kohn-Sham eigenvalues.")
    if not marker:
        raise ValueError("missing final FHI-aims eigenvalue table")
    if not re.search(r"Number of k-points\s*:\s*1\b", log):
        pattern = rf"^\s*K-point:\s+{k_index} at\s+(.+?)\s+\(in units of recip\. lattice\)"
        headers = list(re.finditer(pattern, table, re.M))
        if len(headers) != 1:
            raise ValueError(f"expected one final eigenvalue table for k point {k_index}")
        printed = np.array(headers[0][1].split(), float)
        if printed.shape != (3,) or not np.allclose(printed, k, atol=5e-7, rtol=0):
            raise ValueError(f"missing or inconsistent final eigenvalues for k point {k_index}")
        table = table[headers[0].end():]
    lines = table.strip().splitlines()
    if not lines or lines[0].split() != "State Occupation Eigenvalue [Ha] Eigenvalue [eV]".split():
        raise ValueError("missing FHI-aims state header")
    rows = []
    for line in lines[1:]:
        fields = line.split()
        if not fields or not fields[0].isdigit():
            break
        rows.append(fields[:3])
    n_states = len(rows)
    # AITRANSS can increase the initial state count to the full basis size.
    counts = re.findall(r"all\s+(\d+) available KS-states will be", log)
    if not counts:
        counts = re.findall(r"Number of Kohn-Sham states \(occupied \+ empty\):\s+(\d+)", log)
    if not 0 < n_states <= nao or counts != [str(n_states)]:
        raise ValueError("inconsistent FHI-aims KS state count")
    states = np.array(rows, float)
    if (states.shape != (n_states, 3) or not np.all(np.isfinite(states))
            or not np.array_equal(states[:, 0], np.arange(1, n_states+1))):
        raise ValueError("invalid FHI-aims KS state table")
    return states[:, 1], 2 * states[:, 2]


class AimsReader:
    """Read periodic FHI-aims structures and scalar KS orbitals."""

    protected_filenames = ("control.in", "geometry.in", "geometry.in_plot_band")

    def read_structure(self, path):
        """Read geometry.in in atom order and map the atoms to the center cell."""
        lattice, positions, species, cartesian = [], [], [], []
        for line in Path(path).read_text().splitlines():
            row = line.partition("#")[0].split()
            if not row:
                continue
            if row[0] == "lattice_vector" and len(row) == 4:
                lattice.append(row[1:])
            elif row[0] in ("atom", "atom_frac") and len(row) == 5:
                positions.append(row[1:4])
                species.append(row[4])
                cartesian.append(row[0] == "atom")
            else:
                raise UnsupportedFormatError(f"unsupported geometry.in line: {line}")
        if len(lattice) != 3 or not positions:
            raise UnsupportedFormatError("expected three lattice vectors and at least one atom in geometry.in")
        lattice = np.array(lattice, float)
        positions = np.array(positions, float)
        if (not np.all(np.isfinite(lattice)) or not np.all(np.isfinite(positions))
                or np.linalg.matrix_rank(lattice) != 3):
            raise ValueError("invalid FHI-aims lattice or atomic positions")
        mode = "atom_frac"
        if any(cartesian):
            positions[cartesian] = np.linalg.solve(lattice.T, positions[cartesian].T).T
            mode = "atom" if all(cartesian) else "mixed"
        return Structure(lattice, _map_to_center_cell(positions), tuple(species),
                         coordinate_mode=mode, source=str(path))

    def read_orbital_inputs(self, run_directory, *, k_index=1, band_segment=None):
        """Read one SCF k point from ELSI files or one point on an output band.

        Indices start at 1. An explicit band_segment selects text band output.
        Without it, use the SCF grid for ELSI runs and segment 1 for band runs.
        """
        segment = 1 if band_segment is None else band_segment
        for name, value in (("k_index", k_index), ("band_segment", segment)):
            if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < 1:
                raise ValueError(f"{name} must be a positive integer")
        run = Path(run_directory).resolve()
        geometry_path = run / "geometry.in"
        log_path = run / "aims.out"
        log = log_path.read_text()
        ids = re.findall(r"aims_uuid\s*:\s*(\S+)", log)
        if len(ids) != 1:
            raise ValueError("expected one aims_uuid in aims.out")
        if log.count("Self-consistency cycle converged.") != 1 or "Have a nice day." not in log:
            raise ValueError("require one converged, normally completed FHI-aims calculation")
        if (re.findall(r"Number of spin channels\s*:\s*(\d+)", log) != ["1"]
                or "Non-relativistic treatment of kinetic energy." not in log):
            raise UnsupportedFormatError("require spin none and relativistic none")

        cell = self.read_structure(geometry_path)
        basis_path = run / "basis-indices.out"
        if band_segment is None and any(run.glob("C_spin_01_kpt_*.csc")):
            suffix = f"spin_01_kpt_{k_index:06d}.csc"
            files = (run / f"C_{suffix}", run / f"S_{suffix}", basis_path)
            inputs = self._elsi_inputs(log, cell, k_index, *files)
        else:
            suffix = f"band_{segment}.kpt_{k_index}.out"
            files = (run / f"KS_eigenvectors.{suffix}", run / f"KS_overlap_matrix.{suffix}")
            if basis_path.is_file():
                files += (basis_path,)
            inputs = self._band_inputs(log, cell, k_index, segment, *files)
        inputs["metadata"]["aims_uuid"] = ids[0]
        return dict(cell=cell, kpoint_index=int(k_index), full_occupation=2.,
                    sha256={str(path): hash_file(path) for path in (geometry_path, log_path, *files)},
                    **inputs)

    def _elsi_inputs(self, log, cell, k_index, vector_path, overlap_path, basis_path):
        labels = _ao_labels(_basis_rows(basis_path), cell.species)
        nao = len(labels)
        k, weight = _scf_kpoint(log, k_index)
        occupations, energies = _scf_states(log, k_index, k, nao)
        coefficients = read_elsi_csc(vector_path)
        overlap = read_elsi_csc(overlap_path)
        if coefficients.shape != (nao, nao) or overlap.shape != (nao, nao):
            raise ValueError("ELSI matrices and basis-indices.out have different dimensions")
        # ELSI stores a square matrix even when FHI-aims retains fewer states.
        n_states = len(energies)
        orbitals = OrbitalData(
            coefficients=coefficients[:, :n_states].toarray(), energies_ry=energies, occupations=occupations,
            band_numbers=np.arange(1, n_states+1), source=str(vector_path), k_index=int(k_index),
            basis_convention=_BASIS,
        )
        return dict(orbitals=orbitals, ao_labels=labels, kpoint_fractional=k, k_weight_raw=weight,
                    overlap=overlap.toarray(), metadata={"energy_reference": "internal_zero"})

    def _band_inputs(self, log, cell, k_index, band_segment, vector_path, overlap_path, basis_path=None):
        vectors = vector_path.read_text()
        overlap = overlap_path.read_text()
        ids = [re.findall(r"aims_uuid\s*:\s*(\S+)", text) for text in (log, vectors, overlap)]
        if any(item != ids[0] for item in ids[1:]):
            raise ValueError("expected one matching aims_uuid in aims.out, eigenvectors and overlap matrix")
        units = re.findall(r"value of 1 Hartree used in FHI-aims is\s*:\s*([\d.]+) eV", log)
        hartree_ev = float(units[0]) if len(units) == 1 else np.nan
        if not np.isfinite(hartree_ev) or hartree_ev <= 0:
            raise ValueError("missing or invalid FHI-aims Hartree conversion")

        k, rows = _band_rows(vectors, "Kohn-Sham eigenvectors", band_segment, k_index)
        sk, srows = _band_rows(overlap, "overlap matrix", band_segment, k_index)
        if not np.array_equal(k, sk):
            raise ValueError("FHI-aims eigenvectors and overlap matrix have different k points")
        headers = [row[3:] for row in map(str.split, vectors.splitlines()) if row[:3] == ["#", "/", "\\"]]
        if len(headers) != 3 or not headers[0] or len({len(row) for row in headers}) != 1:
            raise ValueError("expected state numbers, energies and occupations")
        bands = np.array(headers[0], int)
        energies, occupations = np.array(headers[1:], float)
        if not np.all(np.isfinite([energies, occupations])):
            raise ValueError("non-finite FHI-aims energies or occupations")
        labels = _ao_labels(rows, cell.species)
        if basis_path is not None and _basis_rows(basis_path) != [row[:6] for row in rows]:
            raise ValueError("basis-indices.out disagrees with the FHI-aims eigenvector rows")
        nao = len(labels)
        if len(bands) > nao or not np.array_equal(bands, np.arange(1, len(bands) + 1)):
            raise ValueError("inconsistent FHI-aims basis or state numbering")
        orbitals = OrbitalData(
            coefficients=_complex_matrix([r[6:] for r in rows], (nao, len(bands))),
            energies_ry=energies * (2 / hartree_ev), occupations=occupations,
            band_numbers=bands, source=str(vector_path), k_index=int(k_index), basis_convention=_BASIS,
        )
        return dict(
            orbitals=orbitals, ao_labels=labels, kpoint_fractional=k,
            overlap=_complex_matrix(srows, (nao, nao)),
            metadata={"band_segment": int(band_segment), "energy_reference": "chemical_potential"},
        )
