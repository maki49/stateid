"""K-point, KS orbital and scalar response data for LCAO analyses."""

from dataclasses import dataclass, field
from typing import Callable, Sequence

import numpy as np

from .basis import DEFAULT_BASIS, AOLabel, BasisConvention
from .structure import Structure


@dataclass(frozen=True)
class PhononModes:
    """Mass-weighted Cartesian eigenvectors at one primitive-cell q.

    Columns have atom-major rows (x, y, z) and may span only part of the
    spectrum. The displacement phase is exp(+2 pi i q.(R+tau)) for
    'phonopy' or exp(+2 pi i q.R) for 'cell'. Specify the actual q used
    for the eigenvectors, before reciprocal folding. Without frequencies
    all columns are analyzed together. Band numbers are one-based.
    """

    cell: Structure
    q_fractional: np.ndarray
    eigenvectors: np.ndarray
    phase_convention: str
    frequencies_thz: np.ndarray | None = None
    band_numbers: np.ndarray | None = None
    masses: np.ndarray | None = None


@dataclass(frozen=True)
class KPointData:
    indices: np.ndarray  # one-based spatial k labels, BEFORE spin duplication
    fractional: np.ndarray
    weights: np.ndarray  # raw printed values; no normalization/occupancy inference
    source: str


@dataclass(frozen=True)
class OrbitalData:
    """One k point and spin channel, with one band label per column.

    For spin="spinor", coefficients use interleaved Cartesian spin-z components
    (AO 1 up, AO 1 down, AO 2 up, AO 2 down, ...). S and H use the same rows.
    Energies and occupations may be None when selecting bands explicitly.
    """

    coefficients: np.ndarray  # (nao, nband), columns are orbitals
    energies_ry: np.ndarray | None
    occupations: np.ndarray | None  # raw values in the source occupation convention
    band_numbers: np.ndarray  # positive labels, in coefficient column order
    spin: str = "unspecified"
    source: str = ""
    k_index: int | None = None  # one-based file label; not inferred from filename
    k_cartesian: np.ndarray | None = None  # Cartesian k in 2pi/lat0 units
    ionic_step: int | None = None  # one-based when the WFC header provides it
    basis_convention: BasisConvention = DEFAULT_BASIS


@dataclass(frozen=True)
class LRData:
    x: np.ndarray  # (nph, nstate)
    y: np.ndarray | None
    energies_ev: np.ndarray
    transitions: np.ndarray  # (nph,5): hole k, spin_hole, occupied, spin_particle, virtual
    method: str  # TDA or full_lr
    source: str = ""
    converged: np.ndarray | None = None  # per-root flags when supplied by the solver


@dataclass(frozen=True)
class TDAData:
    """Complete spin-conserving X in one momentum sector and its scalar KS reference.

    Supply one spatial channel for singlet/triplet or alpha then beta for
    openshell. The occupied columns come first. Counts and band ranges can
    be uniform or specified per mesh point. All band and k indices are zero-based.
    In each transition (k, s, i, s, a), i belongs to k and a belongs to
    electron_k_indices[k], with k_e - k_h = q modulo G. At Gamma the
    default pairing is the identity. Multi-k spin requires unreduced=True.

    Symmetry uses cell and ao_labels or a native AO matrix builder. The latter
    maps (fractional rotation, translation, source points, their folded symmetry images)
    to one active AO coefficient matrix per source, in the target's Bloch gauge.
    """

    data: LRData
    channel: str
    kpoints_fractional: np.ndarray  # (nk, 3)
    weights: np.ndarray  # (nk,)
    orbital_coefficients: tuple[tuple[np.ndarray, ...], ...]  # [spin][k][ao, band]
    overlaps: np.ndarray  # (nk, nao, nao)
    occupied_counts: tuple[int | tuple[int, ...], ...]
    windows: dict[int, tuple[range | tuple[range, ...], range | tuple[range, ...]]]
    cell: Structure | None = None
    ao_labels: tuple[AOLabel, ...] | None = None
    unreduced: bool = False
    step: int | None = None
    metadata: dict = field(default_factory=dict)
    sha256: dict[str, str] = field(default_factory=dict)
    basis_convention: BasisConvention = DEFAULT_BASIS
    q_fractional: np.ndarray = field(default_factory=lambda: np.zeros(3))
    electron_k_indices: np.ndarray | None = None
    ao_matrix_builder: Callable[[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
                                Sequence[np.ndarray]] | None = None

    def occupied_count(self, spin, k):
        counts = self.occupied_counts[spin]
        return counts[k] if isinstance(counts, tuple) else counts

    def transition_window(self, spin, k):
        """Return the occupied range at the hole and the virtual range at its electron."""
        occ, virt = self.windows[spin]
        electron = k if self.electron_k_indices is None else self.electron_k_indices[k]
        return (occ[k] if isinstance(occ, tuple) else occ,
                virt[electron] if isinstance(virt, tuple) else virt)


def paired_electron_indices(points, q, indices, *, atol=1e-7):
    """Validate the k_e = k_h + q permutation on the shared orbital mesh."""
    nk = len(points)
    if indices is None:
        if not np.allclose(q, np.rint(q), atol=atol, rtol=0):
            raise ValueError("finite q requires explicit electron_k_indices")
        return np.arange(nk)
    indices = np.asarray(indices)
    if (indices.shape != (nk,) or indices.dtype.kind not in "iu"
            or not np.array_equal(np.sort(indices), np.arange(nk))):
        raise ValueError("electron_k_indices must be a permutation of the k mesh")
    delta = points[indices] - points - q
    if not np.allclose(delta, np.rint(delta), atol=atol, rtol=0):
        raise ValueError("electron minus hole momentum must equal q modulo G")
    return indices
