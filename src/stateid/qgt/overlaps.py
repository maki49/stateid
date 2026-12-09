"""Cell-periodic band links and the electron-hole contraction in Eq. (11)."""

from dataclasses import dataclass
from typing import Mapping

import numpy as np
from scipy.spatial import cKDTree


class MomentumMesh:
    """Locate an unfolded fractional momentum and retain the reciprocal image."""

    def __init__(self, points, atol=1e-7):
        points = np.asarray(points)
        if (points.ndim != 2 or points.shape[1] != 3 or not len(points)
                or points.dtype.kind not in "fiu" or not np.isfinite(points).all()):
            raise ValueError("expected a nonempty (nk, 3) real fractional mesh")
        self.points = points.astype(float, copy=True)
        self.atol = atol
        # Roundoff can map a tiny negative input to exactly one.
        self.tree = cKDTree((self.points % 1) % 1, boxsize=1.)
        if self.tree.query_pairs(atol, p=np.inf):
            raise ValueError("k mesh contains repeated points modulo a reciprocal vector")

    def locate(self, point):
        point = np.asarray(point)
        if point.shape != (3,) or point.dtype.kind not in "fiu" or not np.isfinite(point).all():
            raise ValueError("expected a finite real fractional momentum")
        matches = self.tree.query_ball_point((point % 1) % 1, self.atol, p=np.inf)
        if len(matches) != 1:
            raise ValueError(f"momentum {point.tolist()} has {len(matches)} matches on the k mesh")
        index = matches[0]
        return index, np.rint(point - self.points[index]).astype(int)


class BandLinks:
    """Raw M_mn(k,q), indexed by (bra k, ket k, Gx, Gy, Gz), all indices zero-based."""

    def __init__(self, kpoints_fractional, band_indices, matrices: Mapping):
        self.mesh = MomentumMesh(kpoints_fractional)
        bands = np.asarray(band_indices)
        if (bands.ndim != 1 or not len(bands) or bands.dtype.kind not in "iu"
                or np.min(bands) < 0 or len(set(bands)) != len(bands)):
            raise ValueError("band_indices must list distinct zero-based KS bands in file order")
        self.band_indices = bands.copy()
        self._band_columns = {band: i for i, band in enumerate(bands)}
        self.matrices = {}
        nk = len(self.mesh.points)
        for key, value in matrices.items():
            if (len(key) != 5 or any(isinstance(i, bool) or not isinstance(i, (int, np.integer))
                                     for i in key) or not (0 <= key[0] < nk and 0 <= key[1] < nk)):
                raise ValueError("invalid (source, target, reciprocal image) link key")
            value = np.asarray(value, dtype=complex)
            if value.shape != (len(bands), len(bands)) or not np.isfinite(value).all():
                raise ValueError("invalid band overlap dimensions or values")
            self.matrices[tuple(key)] = value

    def between(self, left, right, bra_bands, ket_bands):
        """Select a physical link on the unfolded edge, using the adjoint if only its reverse exists."""
        i, gi = self.mesh.locate(left)
        j, gj = self.mesh.locate(right)
        shift = gj - gi
        key = (i, j, *shift)
        if i == j and not shift.any():
            # A stationary leg can contain bands excluded from the Wannier export.
            return np.equal.outer(bra_bands, ket_bands).astype(float)
        if key in self.matrices:
            overlap = self.matrices[key]
        elif (j, i, *-shift) in self.matrices:
            overlap = self.matrices[j, i, *-shift].conj().T
        else:
            raise ValueError(f"missing band link (zero-based k, k', G) {key}")
        try:
            rows = [self._band_columns[b] for b in bra_bands]
            cols = [self._band_columns[b] for b in ket_bands]
        except KeyError as error:
            raise ValueError(f"KS band {error.args[0]} absent from the .mmn band map") from error
        return overlap[np.ix_(rows, cols)]


@dataclass(frozen=True)
class TransitionBlock:
    """One (relative k, spin) product window. X axes are (occupied, virtual, selected root)."""

    spin: int
    hole: np.ndarray
    electron: np.ndarray
    occupied: range
    virtual: range
    x: np.ndarray


def exciton_overlap(left, right, band_links):
    """X_left† [(L_v)* ⊗ L_c] X_right, summed over corresponding relative-k/spin blocks."""
    if not left or len(left) != len(right):
        raise ValueError("sectors must cover the same relative-k and spin blocks")
    total = np.zeros((left[0].x.shape[-1], right[0].x.shape[-1]), complex)
    for a, b in zip(left, right):
        if a.spin != b.spin:
            raise ValueError("transition blocks have different spins")
        links = band_links[a.spin]
        hole = links.between(a.hole, b.hole, a.occupied, b.occupied)
        electron = links.between(a.electron, b.electron, a.virtual, b.virtual)
        total += np.einsum("vcs,vw,cd,wdt->st", a.x.conj(), hole.conj(), electron, b.x,
                           optimize=True)
    return total
