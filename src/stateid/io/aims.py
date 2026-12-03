"""FHI-aims text band output in an s/p/d basis."""

from collections import Counter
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
    """Read complete radial shells in the order of the eigenvector rows."""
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


class AimsReader:
    """Read scalar FHI-aims band output."""

    def read_orbital_inputs(self, run_directory, *, band_segment=1, k_index=1):
        """Return keyword arguments for analyze_orbitals at one band-path point.

        Both indices start at 1. k_index counts points within band_segment.
        Request output eigenvectors and output overlap_matrix. The eigenvector
        header gives energies relative to the chemical potential in eV.
        """
        for name, value in (("band_segment", band_segment), ("k_index", k_index)):
            if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < 1:
                raise ValueError(f"{name} must be a positive integer")
        run = Path(run_directory)
        log = (run / "aims.out").read_text()
        geometry = (run / "geometry.in_plot_band").read_text()
        suffix = f"band_{band_segment}.kpt_{k_index}.out"
        vector_path = run / f"KS_eigenvectors.{suffix}"
        vectors = vector_path.read_text()
        overlap = (run / f"KS_overlap_matrix.{suffix}").read_text()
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
        nao = len(labels)
        if len(bands) > nao or not np.array_equal(bands, np.arange(1, len(bands) + 1)):
            raise ValueError("inconsistent FHI-aims basis or state numbering")
        orbitals = OrbitalData(
            coefficients=_complex_matrix([r[6:] for r in rows], (nao, len(bands))),
            energies_ry=energies * (2 / hartree_ev), occupations=occupations,
            band_numbers=bands, source=str(vector_path), k_index=int(k_index), basis_convention=_BASIS,
        )
        return dict(
            cell=cell, orbitals=orbitals, ao_labels=labels, kpoint_fractional=k, kpoint_index=int(k_index),
            overlap=_complex_matrix(srows, (nao, nao)), full_occupation=2.,
            metadata={"aims_uuid": ids[0][0], "band_segment": int(band_segment),
                      "energy_reference": "chemical_potential"},
        )
