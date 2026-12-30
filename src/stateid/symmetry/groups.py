"""Seitz cosets in a primitive cell, with explicit optional time reversal."""
from dataclasses import dataclass
import numpy as np
from stateid._validation import positive_tolerance


def real_array(value, shape, name):
    a = np.asarray(value)
    if a.shape != shape or not np.isrealobj(a) or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be a finite real array of shape {shape}")
    return a.astype(float)


def fractional_rotation(value, *, atol=1e-8):
    positive_tolerance(atol)
    w = real_array(value, (3, 3), "fractional rotation")
    if not np.allclose(w, np.rint(w), atol=atol, rtol=0):
        raise ValueError("fractional rotation must be integer")
    w = np.rint(w).astype(int)
    if not np.isclose(abs(np.linalg.det(w)), 1, atol=atol, rtol=0):
        raise ValueError("fractional rotation must be unimodular")
    return w


def transform_kpoint(kpoint, rotation, *, atol=1e-8):
    """Return W^{-T} k without folding; W acts on direct fractional columns."""
    k = real_array(kpoint, (3,), "kpoint")
    return np.linalg.solve(fractional_rotation(rotation, atol=atol).T, k)


def cartesian_rotations(lattice, group, *, atol=1e-7):
    """Polar-vector operations for a row lattice, including improper rotations."""
    positive_tolerance(atol)
    a = real_array(lattice, (3, 3), "lattice")
    if np.linalg.matrix_rank(a) != 3:
        raise ValueError("lattice must be nonsingular")
    rotations = a.T @ group.rotations @ np.linalg.inv(a.T)
    if not np.allclose(rotations.transpose(0, 2, 1) @ rotations, np.eye(3), atol=atol, rtol=0):
        raise ValueError("rotations do not preserve the Cartesian metric of the lattice")
    return rotations


def _operations(rotations, translations, atol, time_reversals=None):
    values = np.asarray(rotations)
    if values.ndim != 3 or values.shape[1:] != (3, 3) or len(values) == 0:
        raise ValueError("rotations must be a nonempty (n,3,3) array")
    w = np.array([fractional_rotation(v, atol=atol) for v in values])
    t = real_array(translations, (len(w), 3), "translations")
    anti = np.zeros(len(w), dtype=bool) if time_reversals is None else np.asarray(time_reversals)
    if (anti.shape != (len(w),) or anti.dtype.kind not in "biu"
            or not np.all((anti == 0) | (anti == 1))):
        raise ValueError("time_reversals must supply a boolean or 0/1 per operation")
    if len({(tuple(v.flat), a) for v, a in zip(w, anti)}) != len(w):
        raise ValueError("use primitive-cell coset representatives: repeated rotations "
                         "(centering translations or duplicate operations) are unsupported")
    return w, t


def _products(rotations, translations, anti, atol):
    index = {(tuple(w.flat), a): i for i, (w, a) in enumerate(zip(rotations, anti))}
    size = len(rotations)
    table = np.empty((size, size), dtype=int)
    shifts = np.empty((size, size, 3), dtype=int)
    for a, wa in enumerate(rotations):
        try:
            table[a] = [index[tuple(w.flat), anti[a] ^ b] for w, b in
                        zip(wa @ rotations, anti)]
        except KeyError as exc:
            raise ValueError("operations are not closed under multiplication") from exc
        delta = translations[a] + translations @ wa.T - translations[table[a]]
        if not np.allclose(delta, np.rint(delta), atol=atol, rtol=0):
            raise ValueError("Seitz products are not closed modulo lattice translations")
        shifts[a] = np.rint(delta).astype(int)
    return table, shifts


@dataclass(frozen=True)
class LittleGroup:
    indices: np.ndarray  # indices in the caller's full operation list
    rotations: np.ndarray
    translations: np.ndarray
    kpoint: np.ndarray
    reciprocal_shifts: np.ndarray  # (-1)^theta W^{-T} k - k
    multiplication: np.ndarray
    lattice_shifts: np.ndarray  # g_a g_b = {I|L_ab} g_c
    factor_system: np.ndarray  # translation phase, times the double-cover sign for spinors
    atol: float
    bloch_phase: int = 1
    time_reversals: np.ndarray | None = None

    @property
    def phase_kpoint(self):
        """Wave vector in the positive-exponent convention of reference tables."""
        return self.bloch_phase * self.kpoint

    @property
    def order(self):
        return len(self.indices)


def find_little_group(rotations, translations, kpoint, *, bloch_phase=1, atol=1e-8,
                      time_reversals=None):
    """Select (-1)^theta W^{-T}k = k + G and build the Seitz product law.

    Input is a complete group modulo primitive translations, with one Seitz
    representative per (rotation, time reversal). Integer translations are retained.
    Geometry and electronic invariance are separate checks.
    """
    positive_tolerance(atol)
    if (isinstance(bloch_phase, bool) or not isinstance(bloch_phase, (int, np.integer))
            or bloch_phase not in (-1, 1)):
        raise ValueError("bloch_phase must be +1 or -1")
    w, t = _operations(rotations, translations, atol, time_reversals)
    anti = np.zeros(len(w), dtype=bool) if time_reversals is None else np.asarray(time_reversals, dtype=bool)
    full_table, full_shifts = _products(w, t, anti, atol)
    k = real_array(kpoint, (3,), "kpoint")
    dk = np.array([(-1 if a else 1) * np.linalg.solve(op.T, k) - k for op, a in zip(w, anti)])
    selected = np.flatnonzero(np.max(abs(dk - np.rint(dk)), axis=1) <= atol)
    if not len(selected):
        raise ValueError("no identity operation in the little group")
    wl, tl = w[selected], t[selected]
    if len(selected) == len(w):
        product, shifts = full_table, full_shifts
    else:
        product, shifts = _products(wl, tl, anti[selected], atol)
    factor = np.exp(-2j * np.pi * bloch_phase * (shifts @ k))
    return LittleGroup(selected, wl, tl, k.copy(), np.rint(dk[selected]).astype(int),
                       product, shifts, factor, atol, bloch_phase,
                       None if time_reversals is None else anti[selected])


def symmetry_from_structure(lattice, positions, numbers, *, symprec=1e-6):
    """Discover geometric operations with optional spglib; no electronic claim.

    Returned operations use the supplied cell. Centered/nonprimitive output
    must be converted explicitly before find_little_group; AO rows are never
    silently moved into a new cell.
    """
    positive_tolerance(symprec, "symprec")
    try:
        import spglib
    except ImportError as exc:
        raise ImportError("install stateid[symmetry] for symmetry discovery") from exc
    lattice = real_array(lattice, (3, 3), "lattice")
    p = np.asarray(positions)
    if p.ndim != 2 or p.shape[1:] != (3,) or not len(p):
        raise ValueError("positions must be a nonempty (nat,3) array")
    p = real_array(p, p.shape, "positions")
    n = real_array(numbers, (len(p),), "numbers")
    if np.any(n <= 0) or np.any(n != np.rint(n)) or np.linalg.matrix_rank(lattice) != 3:
        raise ValueError("require positive integer species numbers and nonsingular lattice")
    result = spglib.get_symmetry((lattice, p, n.astype(int)), symprec=symprec)
    if result is None:
        raise ValueError("spglib could not identify geometric symmetry")
    return result["rotations"], result["translations"]


def representation_errors(matrices, group):
    """Check D_a D_b^(*theta_a) = omega_ab D_ab and unitarity."""
    d = np.asarray(matrices, dtype=complex)
    if (d.ndim != 3 or d.shape[0] != group.order or d.shape[1] == 0
            or d.shape[1] != d.shape[2] or not np.all(np.isfinite(d))):
        raise ValueError("matrices must be finite (little_group_order, dim, dim)")
    dim = d.shape[1]
    unitary = max(np.linalg.norm(x.conj().T @ x - np.eye(dim)) for x in d) / np.sqrt(dim)
    law = 0.
    for a in range(group.order):
        right = d.conj() if group.time_reversals is not None and group.time_reversals[a] else d
        diff = d[a] @ right - group.factor_system[a, :, None, None] * d[group.multiplication[a]]
        law = max(law, np.max(np.linalg.norm(diff, axis=(1, 2))) / np.sqrt(dim))
    return float(unitary), float(law)
