"""Scalar KS velocities from ABACUS LibRPA v0 or pyabacus-call in the TDA gauge."""

from pathlib import Path

import numpy as np
from scipy.constants import physical_constants

from stateid.symmetry.groups import real_array
from .metadata import ABACUS_BOHR_TO_ANGSTROM

# Conversion used by output_spectrum_mo_librpa in the ABACUS writer.
_HARTREE_EV = 27.211396


def _values(stream, count):
    row = np.fromiter(map(float, stream.readline().split()), dtype=float)
    if row.size != count or not np.isfinite(row).all():
        raise ValueError(f"{stream.name}: expected {count} finite numbers")
    return row


def _expect(stream, *indices):
    if tuple(map(int, stream.readline().split())) != indices:
        raise ValueError(f"{stream.name}: expected header or indices {indices}")


def _end(stream):
    if any(line.strip() for line in stream):
        raise ValueError(f"{stream.name}: unexpected trailing records")


def _complex_block(stream, size):
    values = np.loadtxt(stream, max_rows=size, comments=None, ndmin=2)
    if values.shape != (size, 2) or not np.isfinite(values).all():
        raise ValueError(f"{stream.name}: expected {size} finite real/imaginary pairs")
    return values[:, 0] + 1j * values[:, 1]


def _reference_shape(frame):
    nk, ns = len(frame.weights), len(frame.orbital_coefficients)
    if ns not in (1, 2) or not nk or any(len(row) != nk for row in frame.orbital_coefficients):
        raise ValueError("expected scalar KS coefficients at every k")
    if frame.cell is None:
        raise ValueError("a cell is required to verify the velocity reference")
    nao, nb = frame.orbital_coefficients[0][0].shape
    return nk, ns, nb, nao


def _match_geometry(source, frame, lattice, sites, points):
    cell = frame.cell
    bohr = cell.bohr_to_angstrom or physical_constants["Bohr radius"][0] * 1e10
    if (lattice.shape != (3, 3) or sites.shape != (len(cell.species), 3)
            or not np.allclose(lattice * bohr, cell.lattice_angstrom, rtol=0, atol=1e-6)
            or not np.allclose(sites, cell.fractional_positions @ lattice, rtol=0, atol=1e-6)):
        raise ValueError(f"{source}: structure differs from the TDA reference")
    if points.shape != (len(frame.weights), 3) or points.shape != np.shape(frame.kpoints_fractional):
        raise ValueError(f"{source}: k mesh dimensions differ from the TDA reference")
    delta = points - frame.kpoints_fractional
    if not np.isfinite(delta).all() or not np.allclose(delta, np.rint(delta), rtol=0, atol=1e-7):
        raise ValueError(f"{source}: k order differs from the TDA reference")


def _match_columns(source, columns, frame, spin, k):
    c = frame.orbital_coefficients[spin][k]
    if c.shape != columns.shape or not np.allclose(columns, c, atol=1e-8, rtol=1e-8):
        raise ValueError(f"{source}: KS coefficients differ from the TDA gauge at k={k+1}")


def _check_structure(path, frame):
    cell = frame.cell
    with path.open() as stream:
        lattice = np.array([_values(stream, 3) for _ in range(3)])
        reciprocal = np.array([_values(stream, 3) for _ in range(3)])
        _expect(stream, len(cell.species))
        sites = np.array([_values(stream, 4) for _ in cell.species])
        _values(stream, 3)  # v0 mesh dimensions, possibly zero for explicit KPT
        points = np.array([_values(stream, 3) for _ in frame.weights])
        for k in range(len(points)):
            _expect(stream, k + 1)  # symmetry -1
        _end(stream)
    if (not np.allclose(lattice @ reciprocal.T, 2*np.pi*np.eye(3), rtol=0, atol=1e-6)
            or not np.array_equal(sites[:, 3], cell.species_ids)):
        raise ValueError(f"{path}: structure differs from the TDA reference")
    _match_geometry(path, frame, lattice, sites[:, :3], points @ lattice.T / (2*np.pi))


def _check_coefficients(path, frame, shape):
    nk, ns, nb, nao = shape
    with path.open() as stream:
        for k in range(nk):
            _expect(stream, k + 1)
            values = _complex_block(stream, nao * nb * ns).reshape(nao, nb, ns)
            for spin in range(ns):
                _match_columns(path, values[:, :, spin], frame, spin, k)
        _end(stream)


def _read_energies(path, frame, shape):
    nk, ns, nb, _ = shape
    energies = np.empty((ns, nk, nb))
    weights = np.asarray(frame.weights) / np.sum(frame.weights)
    with path.open() as stream:
        for dimension in shape:
            _expect(stream, dimension)
        _values(stream, 1)  # Fermi level in Hartree
        for k in range(nk):
            for spin in range(ns):
                _expect(stream, k + 1, spin + 1)
                rows = np.array([_values(stream, 4) for _ in range(nb)])
                occupation = (np.arange(nb) < frame.occupied_count(spin, k)) * (2 / ns) * nk * weights[k]
                if (not np.array_equal(rows[:, 0], np.arange(1, nb + 1))
                        or not np.allclose(rows[:, 1], occupation, rtol=0, atol=1e-5)
                        or not np.allclose(rows[:, 2] * _HARTREE_EV, rows[:, 3], rtol=0, atol=1e-8)):
                    raise ValueError(f"{path}: inconsistent band numbers, occupations or energies")
                energies[spin, k] = rows[:, 2]
        _end(stream)
    return energies


def read_abacus_velocity(directory, frame):
    """Read (energies_ha, velocity_au) for analyze_exciton_zeeman.

    directory is the same run's rpa_outdir with out_librpa_ver 0 and
    symmetry -1. Match the structure, k order and KS columns against TDAData.
    """
    directory = Path(directory)
    shape = _reference_shape(frame)
    nk, ns, nb, _ = shape
    _check_structure(directory / "stru_out.txt", frame)
    _check_coefficients(directory / "KS_eigenvector.txt", frame, shape)
    energies = _read_energies(directory / "band_out.txt", frame, shape)
    velocity = np.empty((ns, nk, 3, nb, nb), complex)
    with (directory / "velocity_matrix.txt").open() as stream:
        for dimension in shape:
            _expect(stream, dimension)
        for spin in range(ns):
            for k in range(nk):
                for axis in range(3):
                    _expect(stream, axis + 1, k + 1, spin + 1)
                    matrix = _complex_block(stream, nb * nb).reshape(nb, nb, order="F")
                    if not np.allclose(matrix, matrix.conj().T, rtol=0, atol=1e-8):
                        raise ValueError(f"{stream.name}: non-Hermitian velocity matrix")
                    velocity[spin, k, axis] = matrix / (_HARTREE_EV * ABACUS_BOHR_TO_ANGSTROM)
        _end(stream)
    return energies, velocity


def read_pyabacus_velocity(ground, frame, *, velocity_au=None, method="auto", libxc=None):
    """Return (energies_ha, velocity_au) for a TDAData and its pyabacus-call ground state.

    Pass ScalarOrbitals or PeriodicOrbitals. By default lr.velocity.ks_velocity
    computes all bands in memory. To reuse its result, pass the original
    (k, xyz, bra, ket) array from the same ground as velocity_au. Both outputs
    have a leading singleton spin axis, in the original ground-state k order.
    """
    nk, ns, nb, nao = _reference_shape(frame)
    if ns != 1 or frame.channel not in ("singlet", "triplet"):
        raise NotImplementedError("pyabacus-call velocities require a closed-shell scalar reference")
    if tuple(ground.symbols) != frame.cell.species:
        raise ValueError("pyabacus-call: atomic species differ from the TDA reference")
    _match_geometry("pyabacus-call", frame, ground.lattice, ground.sites, ground.k)
    weights = real_array(frame.weights, (nk,), "TDA weights")
    if (np.any(weights <= 0) or np.shape(ground.weights) != (nk,)
            or not np.allclose(ground.weights, weights / weights.sum(), rtol=0, atol=1e-8)):
        raise ValueError("pyabacus-call: k weights differ from the TDA reference")
    if ground.c.shape != (nk, nao, nb):
        raise ValueError("pyabacus-call: KS dimensions differ from the TDA reference")
    for k in range(nk):
        _match_columns("pyabacus-call", ground.c[k], frame, 0, k)
    counts = np.array([frame.occupied_count(0, k) for k in range(nk)])
    expected = 2 * (np.arange(nb) < counts[:, None])
    if (np.shape(ground.occupations) != (nk, nb)
            or not np.allclose(ground.occupations, expected, rtol=0, atol=2e-6)):
        raise ValueError("pyabacus-call: occupations differ from the TDA reference")
    energies = real_array(ground.e, (nk, nb), "pyabacus-call KS energies (Ry)")

    if velocity_au is None:
        from lr.velocity import ks_velocity
        velocity_au = ks_velocity(ground, method=method, libxc=libxc)
    elif method != "auto" or libxc is not None:
        raise ValueError("method and libxc only apply when computing the velocity")
    velocity = np.asarray(velocity_au)
    if velocity.shape != (nk, 3, nb, nb) or velocity.dtype.kind not in "fciu":
        raise ValueError("expected ks_velocity with shape (nk, 3, nband, nband)")
    for block in velocity:
        if (not np.isfinite(block).all()
                or not np.allclose(block, block.conj().swapaxes(-2, -1), rtol=0, atol=1e-9)):
            raise ValueError("pyabacus-call: expected finite Hermitian velocity matrices")
    # WFC energies are in Ry. ks_velocity already returns Hartree Bohr.
    return energies[None] * 0.5, velocity[None]
