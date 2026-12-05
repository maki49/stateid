"""Atomic orbital labels and phase conventions for scalar Bloch sums."""

from dataclasses import dataclass
from numbers import Integral


@dataclass(frozen=True)
class BasisConvention:
    """Bloch phase and real spherical harmonic conventions.

    For an atom at fractional position tau and a lattice translation R,
    the Bloch phase is exp(2 pi i bloch_phase k · (R + bloch_ratom tau)).

    For fixed l, the real spherical harmonics S_m are linear combinations
    of the complex spherical harmonics Y_m.

        m < 0    S_m = i (u Y_m - v Y_{-m}) / sqrt(2)
        m = 0    S_0 = Y_0
        m > 0    S_m =   (u Y_m + v Y_{-m}) / sqrt(2)

    coeff_m_negative sets (u, v) for m < 0 and coeff_m_positive sets
    (u, v) for m > 0. Each field accepts two values.

        "1_M"    (u, v) = (1, (-1)^m)
        "M_1"    (u, v) = ((-1)^m, 1)

    AO labels specify the order within each shell.
    """

    bloch_phase: int = 1
    bloch_ratom: int = 0
    coeff_m_negative: str = "M_1"
    coeff_m_positive: str = "1_M"

    def __post_init__(self):
        for name, choices in (("bloch_phase", (-1, 1)), ("bloch_ratom", (-1, 0, 1))):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, Integral) or value not in choices:
                raise ValueError(f"{name} must be an integer in {choices}")
        for name in ("coeff_m_negative", "coeff_m_positive"):
            value = getattr(self, name)
            if not isinstance(value, str) or value not in ("1_M", "M_1"):
                raise ValueError(f"{name} must be 1_M or M_1")


@dataclass(frozen=True)
class AOLabel:
    """One coefficient row: zero-based atom, signed m, one-based zeta."""
    atom_index: int
    species: str
    ell: int
    zeta: int
    m: int


DEFAULT_BASIS = BasisConvention()
