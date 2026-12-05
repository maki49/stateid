"""Crystal structure shared by readers and workflows."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Structure:
    """Primitive cell with row lattice vectors and unwrapped atom positions.

    Readers can retain the original length scale, coordinate mode and
    trailing fields for each atom. Analysis uses lattice_angstrom.
    """

    lattice_angstrom: np.ndarray
    fractional_positions: np.ndarray
    species: tuple[str, ...]
    lattice_constant_bohr: float | None = None
    bohr_to_angstrom: float | None = None
    coordinate_mode: str | None = None
    atom_fields: tuple[tuple[str, ...], ...] = ()
    source: str = ""

    @property
    def lattice_vectors(self):
        """Dimensionless lattice rows in the input length unit, if specified."""
        if self.lattice_constant_bohr is None or self.bohr_to_angstrom is None:
            return None
        return self.lattice_angstrom / (self.lattice_constant_bohr * self.bohr_to_angstrom)

    @property
    def species_ids(self):
        """Positive type IDs for spglib, in order of first occurrence."""
        types = {s: i + 1 for i, s in enumerate(dict.fromkeys(self.species))}
        return np.array([types[s] for s in self.species])
