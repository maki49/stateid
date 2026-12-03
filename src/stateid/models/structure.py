"""Crystal structure shared by readers and workflows."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Structure:
    """Primitive cell with row lattice vectors and unwrapped atom positions."""

    lattice_angstrom: np.ndarray
    fractional_positions: np.ndarray
    species: tuple[str, ...]

    @property
    def species_ids(self):
        """Positive type IDs for spglib, in order of first occurrence."""
        types = {s: i + 1 for i, s in enumerate(dict.fromkeys(self.species))}
        return np.array([types[s] for s in self.species])
