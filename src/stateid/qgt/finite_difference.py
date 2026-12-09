"""Projected central differences of cell-periodic exciton subspaces."""

import numpy as np

from stateid._validation import positive_tolerance
from .tensor import QuantumGeometricTensor


def finite_difference_qgt(overlap, steps, *, atol=1e-5):
    """Second-order QGT from Eq. (11) links among nodes 0, -1,+1,-2,+2,...

    Node 0 is the center; signs and absolute values label neighbor and axis.
    On a diagonal use the symmetric subspace fidelity loss (axial links).
    Off-diagonals use central differences of projectors and direct cross-axis links.
    """
    positive_tolerance(atol)
    steps = np.asarray(steps)
    if (steps.ndim != 1 or not 1 <= len(steps) <= 3 or steps.dtype.kind not in "fiu"
            or not np.isfinite(steps).all() or np.any(steps <= 0)):
        raise ValueError("supply one positive finite step length per direction")
    gram = np.asarray(overlap(0, 0))
    if gram.ndim != 2 or not len(gram) or gram.shape[0] != gram.shape[1]:
        raise ValueError("central overlap must be a nonempty square matrix")
    identity = np.eye(len(gram))
    if not np.allclose(gram, identity, atol=atol, rtol=0):
        raise ValueError("central exciton roots are not orthonormal")

    def edge(a, b):
        value = np.asarray(overlap(a, b))
        if value.shape != gram.shape or not np.isfinite(value).all():
            raise ValueError("overlap dimensions or values disagree with the selected subspace")
        sigmas = np.linalg.svd(value, compute_uv=False)
        if sigmas[0] > 1 + atol:
            raise ValueError("physical overlap singular value exceeds one beyond tolerance")
        if a == 0 and sigmas[-1] <= atol:
            raise ValueError("center and neighbor have singular overlap; check root tracking")
        return value

    tensor = np.empty((len(steps), len(steps), *gram.shape), complex)
    central = {}
    for i, hi in enumerate(steps):
        axis = i + 1
        for a in (-axis, axis):
            central[a] = edge(0, a)
        tensor[i, i] = sum(identity - central[a] @ central[a].conj().T
                           for a in (-axis, axis)) / (2 * hi**2)
        for j in range(i):
            cross = np.zeros_like(identity, dtype=complex)
            for a in (-axis, axis):
                for b in (-(j+1), j+1):
                    # U0† Pa (1-P0) Pb U0. All root gauges except the central one cancel.
                    middle = edge(a, b) - central[a].conj().T @ central[b]
                    cross += np.sign(a*b) * central[a] @ middle @ central[b].conj().T
            tensor[i, j] = cross / (4 * hi * steps[j])
            tensor[j, i] = tensor[i, j].conj().T
    return QuantumGeometricTensor(tensor)
