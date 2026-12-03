"""K-point, orbital and response data for scalar LCAO analyses."""

from dataclasses import dataclass, field

import numpy as np

from .basis import DEFAULT_BASIS, AOLabel, BasisConvention
from .structure import Structure


@dataclass(frozen=True)
class KPointData:
    indices: np.ndarray  # one-based spatial k labels, BEFORE spin duplication
    fractional: np.ndarray
    weights: np.ndarray  # raw printed values; no normalization/occupancy inference
    source: str


@dataclass(frozen=True)
class OrbitalData:
    """One k point and spin channel, with one band label per column.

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
    transitions: np.ndarray  # (nph,5): k, spin_hole, occupied, spin_particle, virtual
    method: str  # TDA or full_lr
    source: str = ""


@dataclass(frozen=True)
class TDAData:
    """Complete spin-conserving X and the matching scalar KS reference at q=0.

    Supply one spatial channel for singlet/triplet or alpha then beta for
    openshell. The first occupied_counts[spin] columns contain all occupied
    orbitals. Windows and transition rows use zero-based column indices.
    Symmetry requires cell and ao_labels. Multi-k spin requires unreduced=True.
    """

    data: LRData
    channel: str
    kpoints_fractional: np.ndarray  # (nk, 3)
    weights: np.ndarray  # (nk,)
    orbital_coefficients: tuple[tuple[np.ndarray, ...], ...]  # [spin][k][ao, band]
    overlaps: np.ndarray  # (nk, nao, nao)
    occupied_counts: tuple[int, ...]
    windows: dict[int, tuple[range, range]]  # spin -> occupied, virtual
    cell: Structure | None = None
    ao_labels: tuple[AOLabel, ...] | None = None
    unreduced: bool = False
    step: int | None = None
    metadata: dict = field(default_factory=dict)
    sha256: dict[str, str] = field(default_factory=dict)
    basis_convention: BasisConvention = DEFAULT_BASIS
