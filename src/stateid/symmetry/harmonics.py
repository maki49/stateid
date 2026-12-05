"""Complex and real spherical harmonics in a fixed internal m order."""

import operator

import numpy as np

from stateid._validation import matrix
from stateid.models.basis import DEFAULT_BASIS


def magnetic_order(ell):
    """Return m=(0,+1,-1,...,+ell,-ell), the internal shell order."""
    if isinstance(ell, bool):
        raise ValueError("ell must be a nonnegative integer")
    try:
        ell = operator.index(ell)
    except TypeError as exc:
        raise ValueError("ell must be a nonnegative integer") from exc
    if ell < 0:
        raise ValueError("ell must be a nonnegative integer")
    return (0,) + tuple(m for n in range(1, ell + 1) for m in (n, -n))


def _harmonic_signs(order, basis_convention):
    """Signs relative to the real polynomials used in ao._values."""
    signs = np.ones(len(order))
    for i, m in enumerate(order):
        if m < 0 and basis_convention.coeff_m_negative == "1_M":
            signs[i] = (-1)**m
        if m > 0 and basis_convention.coeff_m_positive == "M_1":
            signs[i] = (-1)**m
    return signs


def complex_to_real_basis(ell, *, basis_convention=DEFAULT_BASIS):
    """Return B_mm'=<Y_l^m|S_l^m'>; both axes use magnetic_order(ell).

    For the default convention and m>0: S_m=(Y_m+(-1)^m Y_-m)/sqrt(2),
    S_-m=(-i Y_m+i(-1)^m Y_-m)/sqrt(2).
    """
    order = magnetic_order(ell)
    b = np.zeros((len(order), len(order)), dtype=complex)
    b[0, 0] = 1
    for m in range(1, ell + 1):
        p, n = 2 * m - 1, 2 * m
        b[p, p], b[n, p] = 1 / np.sqrt(2), (-1)**m / np.sqrt(2)
        b[p, n], b[n, n] = -1j / np.sqrt(2), 1j * (-1)**m / np.sqrt(2)
    return b * _harmonic_signs(order, basis_convention)


def rotation_in_real_basis(complex_rotation, ell, *, basis_convention=DEFAULT_BASIS):
    """Change basis B†D_Y B, preserving the supplied operation convention."""
    b = complex_to_real_basis(ell, basis_convention=basis_convention)
    d = matrix(complex_rotation, "complex_rotation")
    if d.shape != b.shape:
        raise ValueError("rotation dimension does not match ell")
    return b.conj().T @ d @ b
