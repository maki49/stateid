"""FHI-aims text band output at Gamma, with one atomic 1s orbital per atom."""

from pathlib import Path
import re

import numpy as np

from stateid.models import AOLabel, BasisConvention, OrbitalData, Structure
from .errors import UnsupportedFormatError


_BASIS = BasisConvention(bloch_phase=1, bloch_ratom=0, coeff_m_negative="1_M", coeff_m_positive="1_M")


def _structure(text):
    rows = [line.split() for line in text.splitlines() if line.strip() and not line.lstrip().startswith("#")]
    if (len(rows) < 4 or any(len(r) != 4 or r[0] != "lattice_vector" for r in rows[:3])
            or any(len(r) != 5 or r[0] != "atom" for r in rows[3:])):
        raise UnsupportedFormatError("expected three lattice vectors and Cartesian atoms in geometry.in_plot_band")
    lattice = np.array([r[1:] for r in rows[:3]], float)
    positions = np.array([r[1:4] for r in rows[3:]], float)
    if (not np.all(np.isfinite(lattice)) or not np.all(np.isfinite(positions))
            or np.linalg.matrix_rank(lattice) != 3):
        raise ValueError("invalid FHI-aims band geometry")
    return Structure(lattice, np.linalg.solve(lattice.T, positions.T).T, tuple(r[4] for r in rows[3:]))


def _gamma_rows(text, quantity):
    header = (rf"^# Complex {quantity} for band number\s+1, k-point number\s+1, "
              r"at relative reciprocal-space coordinates: (.+)$")
    points = re.findall(header, text, re.M)
    if len(points) != 1 or not np.array_equal(np.array(points[0].split(), float), np.zeros(3)):
        raise UnsupportedFormatError(f"expected {quantity} at Gamma as the first point of band path 1")
    return [line.split() for line in text.splitlines() if line.strip() and not line.startswith("#")]


def _complex_matrix(rows, shape):
    values = np.array(rows, float)
    if values.shape != (shape[0], 2 * shape[1]) or not np.all(np.isfinite(values)):
        raise ValueError("invalid FHI-aims matrix dimensions or entries")
    return values[:, 0::2] + 1j * values[:, 1::2]


class AimsReader:
    """Read scalar FHI-aims band output."""

    def read_orbital_inputs(self, run_directory):
        """Return keyword arguments for analyze_orbitals at Gamma on band path 1.

        Request output eigenvectors and output overlap_matrix. The eigenvector
        header gives energies relative to the chemical potential in eV.
        """
        run = Path(run_directory)
        log = (run / "aims.out").read_text()
        geometry = (run / "geometry.in_plot_band").read_text()
        vector_path = run / "KS_eigenvectors.band_1.kpt_1.out"
        vectors = vector_path.read_text()
        overlap = (run / "KS_overlap_matrix.band_1.kpt_1.out").read_text()
        ids = [re.findall(r"aims_uuid\s*:\s*(\S+)", text) for text in (log, geometry, vectors, overlap)]
        if len(ids[0]) != 1 or any(item != ids[0] for item in ids[1:]):
            raise ValueError("expected one matching aims_uuid in all four files")
        if log.count("Self-consistency cycle converged.") != 1 or "Have a nice day." not in log:
            raise ValueError("require one converged, normally completed FHI-aims calculation")
        if (re.findall(r"Number of spin channels\s*:\s*(\d+)", log) != ["1"]
                or "Non-relativistic treatment of kinetic energy." not in log):
            raise UnsupportedFormatError("require spin none and relativistic none")
        units = re.findall(r"value of 1 Hartree used in FHI-aims is\s*:\s*([\d.]+) eV", log)
        hartree_ev = float(units[0]) if len(units) == 1 else np.nan
        if not np.isfinite(hartree_ev) or hartree_ev <= 0:
            raise ValueError("missing or invalid FHI-aims Hartree conversion")

        cell = _structure(geometry)
        rows = _gamma_rows(vectors, "Kohn-Sham eigenvectors")
        srows = _gamma_rows(overlap, "overlap matrix")
        headers = [row[3:] for row in map(str.split, vectors.splitlines()) if row[:3] == ["#", "/", "\\"]]
        if len(headers) != 3 or not headers[0] or len({len(row) for row in headers}) != 1:
            raise ValueError("expected state numbers, energies and occupations")
        bands = np.array(headers[0], int)
        energies, occupations = np.array(headers[1:], float)
        if not np.all(np.isfinite([energies, occupations])):
            raise ValueError("non-finite FHI-aims energies or occupations")
        nao = len(cell.species)
        if len(rows) != nao or not np.array_equal(bands, np.arange(1, len(bands) + 1)):
            raise ValueError("inconsistent FHI-aims basis or state numbering")
        labels = []
        for index, row in enumerate(rows, 1):
            if len(row) < 6 or row[2:6] != ["atomic", "1", "s", "0"]:
                raise UnsupportedFormatError("only one atomic 1s orbital per atom is supported")
            atom = int(row[1]) - 1
            if int(row[0]) != index or not 0 <= atom < nao:
                raise ValueError("invalid FHI-aims basis or atom index")
            labels.append(AOLabel(atom, cell.species[atom], 0, 1, 0))
        if len(set(labels)) != nao:
            raise ValueError("duplicate 1s orbital for the same atom")
        orbitals = OrbitalData(
            coefficients=_complex_matrix([r[6:] for r in rows], (nao, len(bands))),
            energies_ry=energies * (2 / hartree_ev), occupations=occupations,
            band_numbers=bands, source=str(vector_path), basis_convention=_BASIS,
        )
        return dict(
            cell=cell, orbitals=orbitals, ao_labels=tuple(labels), kpoint_fractional=np.zeros(3),
            overlap=_complex_matrix(srows, (nao, nao)), full_occupation=2.,
            metadata={"aims_uuid": ids[0][0], "energy_reference": "chemical_potential"},
        )
