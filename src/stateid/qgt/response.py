"""Moving electron-hole transition windows and derivatives of a Hermitian TDA kernel."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import block_diag

from .orbitals import BandWindow


@dataclass(frozen=True)
class TransitionWindow:
    """One (relative k, spin) block, with the hole index outermost in X."""

    valence: BandWindow
    conduction: BandWindow

    @property
    def shape(self):
        return len(self.valence.energies), len(self.conduction.energies)


def _check_windows(blocks, eta, ndim):
    if not blocks or not 1 <= ndim <= 3 or not np.isfinite(eta) or not 0 <= eta <= 1:
        raise ValueError("provide transition windows, 1–3 directions and eta in [0,1]")
    for block in blocks:
        for window, speed in ((block.valence, eta - 1), (block.conduction, eta)):
            if speed:
                d = window.derivative
                e, c = window.energies, window.coefficients
                if (d is None or d.coefficients.shape != (ndim, *c.shape)
                        or d.energy.shape != (ndim, len(e), len(e)) or d.connection.shape != d.energy.shape
                        or d.external_gram.shape != (ndim, *d.energy.shape)
                        or not all(np.isfinite(x).all() for x in
                                   (d.coefficients, d.energy, d.connection, d.external_gram))):
                    raise ValueError("each moving band window needs derivatives along every direction")


def project_kernel(factors, factor_gradient, kernel, kernel_gradient):
    """F† W F and its total derivative (A24/A25). W can be a diagonal vector, e.g. v(G+Q)."""
    f, df, w, dw = (np.asarray(x) for x in (factors, factor_gradient, kernel, kernel_gradient))
    if (f.ndim != 2 or df.ndim != 3 or df.shape[1:] != f.shape
            or w.shape not in ((len(f),), (len(f), len(f))) or dw.shape != (len(df), *w.shape)
            or not all(np.isfinite(x).all() for x in (f, df, w, dw))):
        raise ValueError("incompatible form factors, kernel or explicit kernel derivatives")
    if w.ndim == 1:
        wf = w[:, None] * f
        dwf = dw[:, :, None] * f + w[:, None] * df
    else:
        wf = w @ f
        dwf = dw @ f + w @ df
    derivative = df.conj().swapaxes(1, 2) @ wf + f.conj().T @ dwf
    return f.conj().T @ wf, derivative


def assemble_tda_response(blocks, kernel, kernel_gradient, *, eta=1.):
    """A and ordinary ∂A from KS windows and an explicit AO-pair kernel (A22–A24).

    Kernel axes concatenate the (hole AO, electron AO) products of each block.
    Supply its fixed-coefficient derivative explicitly, including the derivative
    of any Bloch form factors folded into the kernel. All energies have one unit.
    """
    dw = np.asarray(kernel_gradient)
    if dw.ndim != 3:
        raise ValueError("kernel_gradient must contain the explicit derivative for each direction")
    ndim = len(dw)
    _check_windows(blocks, eta, ndim)
    factors, gaps = [], []
    dfactors = [[] for _ in range(ndim)]
    denergies = [[] for _ in range(ndim)]
    for block in blocks:
        v, c = block.valence, block.conduction
        nv, nc = block.shape
        f = np.kron(v.coefficients.conj(), c.coefficients)
        factors.append(f)
        gaps.extend((c.energies[None, :] - v.energies[:, None]).ravel())
        for i in range(ndim):
            df = np.zeros_like(f, dtype=complex)
            de = np.zeros((nv*nc, nv*nc), complex)
            if eta != 1:
                df += (eta-1) * np.kron(v.derivative.coefficients[i].conj(), c.coefficients)
                de -= (eta-1) * np.kron(v.derivative.energy[i].conj(), np.eye(nc))
            if eta != 0:
                df += eta * np.kron(v.coefficients.conj(), c.derivative.coefficients[i])
                de += eta * np.kron(np.eye(nv), c.derivative.energy[i])
            dfactors[i].append(df)
            denergies[i].append(de)
    a, da = project_kernel(block_diag(*factors), [block_diag(*row) for row in dfactors], kernel, dw)
    return a + np.diag(gaps), da + np.stack([block_diag(*row) for row in denergies])


def transition_geometry(blocks, x, eta, ndim):
    """Apply Γ_i to the selected roots and contract X† M_ij X without a transition² geometry array."""
    _check_windows(blocks, eta, ndim)
    if sum(np.prod(block.shape) for block in blocks) != len(x):
        raise ValueError("transition windows do not span the Hamiltonian in the stated order")
    gx = np.zeros((ndim, *x.shape), complex)
    external = np.zeros((ndim, ndim, x.shape[1], x.shape[1]), complex)
    start = 0
    for block in blocks:
        nv, nc = block.shape
        stop = start + nv*nc
        xb = x[start:stop].reshape(nv, nc, -1)
        gb = gx[:, start:stop].reshape(ndim, nv, nc, -1)
        if eta != 1:
            v = block.valence.derivative
            gb += (eta-1) * np.einsum("ivw,wcs->ivcs", v.connection.conj(), xb)
            external += (eta-1)**2 * np.einsum("vcs,ijvw,wct->ijst", xb.conj(),
                                                v.external_gram.conj(), xb, optimize=True)
        if eta != 0:
            c = block.conduction.derivative
            gb += eta * np.einsum("icd,vds->ivcs", c.connection, xb)
            external += eta**2 * np.einsum("vcs,ijcd,vdt->ijst", xb.conj(),
                                           c.external_gram, xb, optimize=True)
        start = stop
    return gx, external
