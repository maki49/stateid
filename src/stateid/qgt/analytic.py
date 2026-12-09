"""Single-sector TDA eigenspace response and quantum geometry (A7, A8 and A30)."""

import numpy as np
from scipy.linalg import null_space, solve

from stateid._validation import positive_tolerance
from .response import transition_geometry
from .tensor import QuantumGeometricTensor


def response_qgt(a, da, blocks, energies, eigenvectors, roots, *, eta=1., solver="sum",
                 covariant=False, atol=1e-7, gap_atol=1e-8):
    """Project the TDA eigenvector derivative and add the physical outside-window contribution.

    roots are zero-based columns of the supplied eigensystem. The sum requires
    a complete spectrum. The dense projected Sternheimer solve also accepts
    just the selected eigenpairs, and checks their gap to the full complement.
    """
    positive_tolerance(atol)
    if not np.isfinite(gap_atol) or gap_atol < 0:
        raise ValueError("gap_atol must be finite and nonnegative")
    a, da, e, vectors = map(np.asarray, (a, da, energies, eigenvectors))
    if (a.ndim != 2 or a.shape != (len(a), len(a)) or not len(a) or da.ndim != 3
            or da.shape[1:] != a.shape or not 1 <= len(da) <= 3 or e.ndim != 1
            or e.dtype.kind not in "fiu" or vectors.shape != (len(a), len(e))
            or not all(np.isfinite(y).all() for y in (a, da, e, vectors))):
        raise ValueError("incompatible TDA Hamiltonian, derivatives or eigenpairs")
    e = e.astype(float, copy=False)
    if (not np.allclose(a, a.conj().T, rtol=0, atol=atol)
            or not np.allclose(da, da.conj().swapaxes(1, 2), rtol=0, atol=atol)):
        raise ValueError("A and its derivatives must be Hermitian")
    if (not np.allclose(vectors.conj().T @ vectors, np.eye(len(e)), rtol=0, atol=atol)
            or not np.allclose(a @ vectors, vectors*e, rtol=0, atol=atol)):
        raise ValueError("supplied roots are not orthonormal eigenvectors of A")
    indices = np.asarray(roots)
    if (indices.ndim != 1 or not len(indices) or indices.dtype.kind not in "iu"
            or np.min(indices) < 0 or np.max(indices) >= len(e) or len(set(indices)) != len(indices)):
        raise ValueError("invalid selected columns of the TDA eigensystem")
    if solver not in ("sum", "sternheimer") or solver == "sum" and len(e) != len(a):
        raise ValueError("use a complete spectrum for sum, or select sternheimer")
    x = vectors[:, indices]
    gx, external = transition_geometry(blocks, x, eta, len(da))
    rhs = da @ x
    if not covariant:
        rhs = rhs + gx * e[indices] - a @ gx

    if solver == "sum":
        outside = np.setdiff1d(np.arange(len(e)), indices)
        gaps = e[indices] - e[outside, None]
        if (abs(gaps) <= gap_atol).any():
            raise ValueError("selected exciton subspace cuts an unresolved degeneracy")
        y = (vectors[:, outside].conj().T @ rhs) / gaps
    else:
        complement = null_space(x.conj().T)
        ar = complement.conj().T @ a @ complement
        spectrum = np.linalg.eigvalsh(ar)
        if (abs(e[indices] - spectrum[:, None]) <= gap_atol).any():
            raise ValueError("selected exciton subspace cuts an unresolved degeneracy")
        br = complement.conj().T @ rhs
        y = np.empty_like(br, dtype=complex)
        if len(ar):
            identity = np.eye(len(ar))
            for s, energy in enumerate(e[indices]):
                y[:, :, s] = solve(ar - energy*identity, -br[:, :, s].T, assume_a="her").T
    tensor = np.einsum("irs,jrt->ijst", y.conj(), y, optimize=True) + external
    return QuantumGeometricTensor(tensor)
