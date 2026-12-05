"""Shared utilities and protocol for reading output files."""

import hashlib
from typing import Any, Protocol

import numpy as np

from stateid.models import LRData, OrbitalData


def hash_file(path):
    """Return the SHA256 digest of an input file."""
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


class OutputReader(Protocol):
    """Future backends implement explicit methods instead of guessing formats."""

    def read_output(self, path) -> dict[str, Any]: ...
    def read_wavefunctions(self, path, *, format: str, spin: str) -> OrbitalData: ...
    def read_overlap(self, path, *, format: str, kpoints=None, frame=None, atol=1e-8) -> np.ndarray: ...
    def read_lr_eigenvectors(self, path, *, format: str) -> LRData: ...
