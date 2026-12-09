"""Quantum metric and Berry curvature in the selected exciton root frame."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class QuantumGeometricTensor:
    """Axes (direction i, direction j, bra root, ket root)."""

    tensor: np.ndarray

    @property
    def metric(self):
        return (self.tensor + self.tensor.swapaxes(0, 1)) / 2

    @property
    def curvature(self):
        return 1j * (self.tensor - self.tensor.swapaxes(0, 1))
