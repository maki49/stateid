"""Intrinsic orbital moments and first-order Zeeman splitting of a root multiplet."""

from dataclasses import dataclass

import numpy as np

from ._validation import positive_tolerance


@dataclass(frozen=True)
class BandMoments:
    """Cartesian matrices (3, bra band, ket band) in the requested band order."""

    electric_ea0: np.ndarray
    magnetic_mu_b: np.ndarray
    same_energy: np.ndarray  # (bra, ket), selects the static first-order blocks


def band_moments(energies_ha, velocity_au, *, bands=None, band_atol_ha=1e-8):
    """Intrinsic E1 and orbital M1 matrices at one spin and k (Pozo–Souza, Eq. 24).

    Supply Hartree energies and Cartesian velocity matrices in atomic units,
    (3, nband, nband). Give zero-based indices in bands for both output axes. The
    intermediate sum uses every supplied band outside both endpoint multiplets.
    """
    positive_tolerance(band_atol_ha, "band_atol_ha")
    energies = np.asarray(energies_ha)
    if (energies.ndim != 1 or not energies.size or energies.dtype.kind not in "fiu"
            or not np.all(np.isfinite(energies))):
        raise ValueError("energies_ha must be a finite real vector")
    energies = energies.astype(float)
    n = len(energies)
    velocity = np.asarray(velocity_au, dtype=complex)
    if (velocity.shape != (3, n, n) or not np.isfinite(velocity).all()
            or not np.allclose(velocity, velocity.conj().swapaxes(-2, -1), atol=1e-9, rtol=0)):
        raise ValueError("velocity_au must contain three finite Hermitian band matrices")
    selected = np.arange(n) if bands is None else np.asarray(bands)
    if (selected.ndim != 1 or not selected.size or selected.dtype.kind not in "iu"
            or selected.min() < 0 or selected.max() >= n or len(np.unique(selected)) != len(selected)):
        raise ValueError("bands must be distinct zero-based KS indices")

    # Treat rounding within each multiplet uniformly, including in denominators.
    order = np.argsort(energies)
    for group in np.split(order, np.flatnonzero(np.diff(energies[order]) > band_atol_ha) + 1):
        if np.ptp(energies[group]) > band_atol_ha:
            raise ValueError("ambiguous chain of nearly degenerate KS energies")
        energies[group] = energies[group].mean()
    gaps = energies[None, :] - energies[selected, None]
    same = gaps == 0
    if np.any(same[:, np.setdiff1d(order, selected)]):
        raise ValueError("band window cuts a KS degeneracy")
    if np.all(same):
        raise ValueError("need intermediate bands outside the degenerate KS block")

    # Interblock velocity on each leg excludes the union of the two multiplets.
    inter = np.where(same, 0., velocity[:, selected, :])
    divided = np.divide(inter, gaps, out=np.zeros_like(inter), where=~same)
    electric = -1j * divided[:, :, selected]
    magnetic = np.empty_like(electric)
    for axis, (b, c) in enumerate(((1, 2), (2, 0), (0, 1))):
        term = divided[b] @ inter[c].conj().T - divided[c] @ inter[b].conj().T
        # The adjoint supplies the other energy denominator and reverses the cross product.
        magnetic[axis] = (term - term.conj().T) / (2j)
    if not np.isfinite(electric).all() or not np.isfinite(magnetic).all():
        raise ValueError("non-finite band moments")
    return BandMoments(electric, magnetic, same[:, selected])


@dataclass(frozen=True)
class ExcitonZeeman:
    """Root-frame moments and dimensionless slopes in ascending order.

    The columns of eigenvectors rotate the input roots to the field branches.
    Transition matrices are <0|O|S> (Cartesian, input root). Circular strengths
    are in branch order with columns (+, -) in units of (e a0)².
    """

    moment_mu_b: np.ndarray
    slopes: np.ndarray
    eigenvectors: np.ndarray
    electric_transition_ea0: np.ndarray | None
    magnetic_transition_mu_b: np.ndarray | None
    circular_strengths: np.ndarray | None
    g_factor: float | None

    @property
    def g_magnitude(self):
        """Unsigned doublet splitting divided by μB B in the weak-field limit."""
        if len(self.slopes) == 2:
            return float(self.slopes[1] - self.slopes[0])
        return None


def circular_strengths(dipoles, axis):
    """E1 absorption strengths along a Cartesian unit axis, e± = (e1 ± i e2)/√2."""
    e1 = np.cross(axis, np.eye(3)[np.argmin(np.abs(axis))])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    plus = (e1 + 1j * e2) / np.sqrt(2)
    return abs(dipoles.conj().T @ np.column_stack((plus, plus.conj())))**2
