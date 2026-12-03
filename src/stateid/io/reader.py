"""Protocol for reading individual output files."""

from typing import Any, Protocol

import numpy as np

from stateid.models import LRData, OrbitalData


class OutputReader(Protocol):
    """Future backends implement explicit methods instead of guessing formats."""

    def read_output(self, path) -> dict[str, Any]: ...
    def read_wavefunctions(self, path, *, format: str, spin: str) -> OrbitalData: ...
    def read_overlap(self, path, *, format: str, kpoints=None, frame=None, atol=1e-8) -> np.ndarray: ...
    def read_lr_eigenvectors(self, path, *, format: str) -> LRData: ...
