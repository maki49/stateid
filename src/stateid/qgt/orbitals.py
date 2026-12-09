"""Nonorthogonal AO and KS derivatives in the positive-exponent cell Bloch gauge."""

from dataclasses import dataclass

import numpy as np

from stateid._validation import metric, positive_tolerance


def _axes(k, lattice, directions):
    arrays = [np.asarray(a) for a in (k, lattice, directions)]
    if any(a.dtype.kind not in "fiu" or not np.isfinite(a).all() for a in arrays):
        raise ValueError("k, lattice and directions must be finite real arrays")
    k, lattice, axes = arrays
    if (k.shape != (3,) or lattice.shape != (3, 3) or np.linalg.matrix_rank(lattice) != 3
            or axes.ndim != 2 or axes.shape[1] != 3 or not 1 <= len(axes) <= 3
            or np.linalg.matrix_rank(axes) != len(axes)):
        raise ValueError("expected fractional k, three lattice rows and independent Cartesian directions")
    return k, lattice, axes


def bloch_gradient(operator, k_fractional, lattice, directions=np.eye(3)):
    """Differentiate an unfurled RealSpaceMatrix along Cartesian wavevector directions (A12).

    Lattice rows carry the length unit. The fractional k only sets the evaluation
    point; d/dk along a Cartesian vector carries one power of the lattice length.
    """
    k, lattice, axes = _axes(k_fractional, lattice, directions)
    if operator.representation != "real_space":
        raise ValueError("momentum derivatives require resolved R blocks, including at Gamma")
    phase = np.exp(2j * np.pi * (operator.translations @ k))
    dr = axes @ (operator.translations @ lattice).T
    return np.asarray((1j * dr * phase) @ operator.values).reshape(
        len(axes), operator.basis_size, operator.basis_size)


@dataclass(frozen=True)
class AOGeometry:
    """S, ∂i S, B_i=<u|∂i u>, J_ij=<∂i u|∂j u>, with derivative axes first."""

    overlap: np.ndarray
    overlap_gradient: np.ndarray
    connection: np.ndarray
    derivative_gram: np.ndarray


def ao_geometry_from_moments(overlap, position, position2, k_fractional, lattice,
                             directions=np.eye(3)):
    """Build A14 using <0μ|r_a|Rν> and <0μ|r_a r_b|Rν> in the same length unit as lattice."""
    k, lattice, axes = _axes(k_fractional, lattice, directions)
    if len(position) != 3 or len(position2) != 3 or any(len(row) != 3 for row in position2):
        raise ValueError("supply three Cartesian first moments and a 3x3 array of second moments")
    for operator in (*position, *(op for row in position2 for op in row)):
        if operator.basis_size != overlap.basis_size or operator.representation != "real_space":
            raise ValueError("AO moments must use the same basis and resolved real-space blocks")
    ds = bloch_gradient(overlap, k, lattice, axes)
    r = np.asarray([op.to_k(k) for op in position])
    dr = np.asarray([bloch_gradient(op, k, lattice, axes) for op in position])
    rr = np.asarray([[op.to_k(k) for op in row] for row in position2])
    b = ds - 1j * np.einsum("ia,amn->imn", axes, r)
    j = (np.einsum("ia,jb,abmn->ijmn", axes, axes, rr)
         + 1j * np.einsum("ia,ajmn->ijmn", axes, dr))
    return AOGeometry(overlap.to_k(k), ds, b, j)


@dataclass(frozen=True)
class BandDerivatives:
    """Derivatives in the local parallel frame; external_gram projects outside the chosen window."""

    coefficients: np.ndarray     # (direction, AO, band)
    energy: np.ndarray           # (direction, band, band); full perturbation inside degeneracies
    connection: np.ndarray       # (direction, band, band)
    external_gram: np.ndarray    # (direction, direction, band, band)


@dataclass(frozen=True)
class BandWindow:
    """KS energies and AO columns for a transition leg; a stationary leg needs no response."""

    energies: np.ndarray
    coefficients: np.ndarray
    derivative: BandDerivatives | None = None

    def __post_init__(self):
        e, c = np.asarray(self.energies), np.asarray(self.coefficients)
        if (e.ndim != 1 or not e.size or e.dtype.kind not in "fiu" or c.ndim != 2
                or not c.shape[0] or c.shape[1] != len(e) or c.dtype.kind not in "fiuc"
                or not np.isfinite(e).all() or not np.isfinite(c).all()):
            raise ValueError("invalid KS window energies or AO coefficients")
        object.__setattr__(self, "energies", e.astype(float, copy=False))
        object.__setattr__(self, "coefficients", c)


def differentiate_bands(energies, coefficients, h_gradient, ao, bands, *, gap_atol=1e-8, atol=1e-7):
    """Generalized-eigenvector response (A9–A11) and physical band geometry (A15–A17).

    Supply all S-orthonormal eigenvectors of the finite AO Hamiltonian, even
    when only a small window of zero-based band indices enters the exciton.
    A degenerate block is parallel transported together.
    """
    positive_tolerance(atol)
    if not np.isfinite(gap_atol) or gap_atol < 0:
        raise ValueError("gap_atol must be finite and nonnegative in the input energy units")
    e = np.asarray(energies)
    c = np.asarray(coefficients, dtype=complex)
    if (e.ndim != 1 or not len(e) or e.dtype.kind not in "fiu" or not np.isfinite(e).all()
            or c.shape != (len(e), len(e)) or not np.isfinite(c).all()):
        raise ValueError("the complete square KS eigenbasis with finite energies is required")
    e = e.astype(float, copy=False)
    if ao.overlap is None:
        raise ValueError("supply the same-point AO overlap explicitly")
    s = metric(ao.overlap, len(e))
    if not np.allclose(c.conj().T @ s @ c, np.eye(len(e)), rtol=0, atol=atol):
        raise ValueError("KS eigenvectors must be S-orthonormal")
    indices = np.asarray(bands)
    if (indices.ndim != 1 or not len(indices) or indices.dtype.kind not in "iu"
            or np.min(indices) < 0 or np.max(indices) >= len(e) or len(set(indices)) != len(indices)):
        raise ValueError("select distinct zero-based KS bands")
    dh, ds, b, j = (np.asarray(x, dtype=complex) for x in
                    (h_gradient, ao.overlap_gradient, ao.connection, ao.derivative_gram))
    if (dh.ndim != 3 or not 1 <= len(dh) <= 3 or dh.shape[1:] != s.shape or ds.shape != dh.shape
            or b.shape != dh.shape or j.shape != (len(dh), *dh.shape)
            or not all(np.isfinite(x).all() for x in (dh, ds, b, j))):
        raise ValueError("incompatible AO derivative shapes or nonfinite values")
    def adj(x):
        return x.conj().swapaxes(-1, -2)
    if (not np.allclose(dh, adj(dh), rtol=0, atol=atol)
            or not np.allclose(ds, b + adj(b), rtol=0, atol=atol)
            or not np.allclose(j, adj(j).swapaxes(0, 1), rtol=0, atol=atol)):
        raise ValueError("AO derivatives violate Hermiticity or B+B†=dS")

    window = c[:, indices]
    outside = np.setdiff1d(np.arange(len(e)), indices)
    gaps = e[indices] - e[:, None]
    together = abs(gaps) <= gap_atol
    if together[outside].any():
        raise ValueError("band window cuts an unresolved KS degeneracy")
    perturbation = c.conj().T @ dh @ window - (c.conj().T @ ds @ window) * e[indices]
    basis_connection = c.conj().T @ b @ window
    mixing = -basis_connection.copy()
    np.divide(perturbation, gaps, where=~together, out=mixing)
    physical = mixing + basis_connection
    energy = np.where(together[indices], perturbation[:, indices], 0.)
    # A17 splits the omitted KS bands from motion outside the entire AO span.
    ext = (adj(physical[:, outside])[:, None] @ physical[:, outside][None, :]
           + window.conj().T @ j @ window
           - adj(basis_connection)[:, None] @ basis_connection[None, :])
    gram = ext.transpose(0, 2, 1, 3).reshape(len(dh)*len(indices), -1)
    if np.linalg.eigvalsh(gram)[0] < -atol * max(1., np.max(abs(gram))):
        raise ValueError("projected band derivative Gram matrix is not positive semidefinite")
    return BandWindow(e[indices], window, BandDerivatives(c @ mixing, energy,
                                                          physical[:, indices], ext))
