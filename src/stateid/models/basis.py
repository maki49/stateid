"""Atomic orbital labels and phase conventions for scalar Bloch sums."""

from dataclasses import dataclass
from numbers import Integral


@dataclass(frozen=True)
class BasisConvention:
    """Bloch phase exp(2 pi i bloch_phase k.(R + bloch_ratom tau)).

    For each sign of m, 1_M denotes the pair (1, (-1)^m) and M_1
    denotes ((-1)^m, 1). AO labels specify the order within each shell.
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
