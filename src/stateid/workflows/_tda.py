"""Common validation and transition indexing for the two TDA workflows."""

from dataclasses import replace

import numpy as np

from stateid._validation import matrix, metric, positive_tolerance
from stateid.symmetry.groups import real_array


def _ordered_transitions(data, windows, nk):
    """Map arbitrary input rows to (spin, k, occupied, virtual), virtual fastest."""
    rows = np.asarray(data.transitions)
    if rows.shape != (len(data.x), 5) or rows.dtype.kind not in "iu":
        raise ValueError("transitions must have one integer (k, spin_h, i, spin_p, a) row per X row")
    # Small integer dtypes can overflow when we flatten the product indices.
    rows = rows.astype(np.intp, copy=False)
    if np.any(rows[:, 1] != rows[:, 3]):
        raise NotImplementedError("only spin-conserving TDA transitions are supported")
    size = sum(nk * len(occ) * len(virt) for occ, virt in windows.values())
    if size != len(rows):
        raise ValueError("TDA amplitudes must cover the complete transition windows")

    # Compute each row's destination directly. Validate indices before using
    # them as offsets, including spin codes absent from the declared windows.
    destinations = np.full(size, -1, dtype=np.intp)
    offset = 0
    for spin, (occ, virt) in windows.items():
        selected = rows[:, 1] == spin
        k, i, a = rows[selected][:, [0, 2, 4]].T
        if (np.any(k >= nk) or np.any(k < 0) or np.any(i < occ.start) or np.any(i >= occ.stop)
                or np.any(a < virt.start) or np.any(a >= virt.stop)):
            raise ValueError("transition outside the declared k or band window")
        destinations[selected] = offset + (k * len(occ) + i - occ.start) * len(virt) + a - virt.start
        offset += nk * len(occ) * len(virt)
    indices = np.arange(size)
    if np.array_equal(destinations, indices):
        return data
    order = np.full(size, -1, dtype=np.intp)
    if np.any(destinations < 0):
        raise ValueError("transition has an invalid spin code")
    order[destinations] = indices
    if np.any(order < 0):
        raise ValueError("each transition must occur exactly once")
    return replace(data, x=data.x[order], transitions=rows[order])


def prepare_tda(calculation, atol):
    """Validate the reference and return a canonical view plus the raw C†SC error."""
    if isinstance(atol, (bool, np.bool_)):
        raise ValueError("atol must be a positive number")
    atol = positive_tolerance(atol)
    data = calculation.data
    if data.method != "TDA" or data.y is not None:
        raise NotImplementedError("analysis requires TDA X without response Y")
    x = matrix(data.x, "X")
    if not min(x.shape) or x.shape[1] > x.shape[0]:
        raise ValueError("require at least one TDA root and no more roots than transitions")
    energies = real_array(data.energies_ev, (x.shape[1],), "energies_ev")
    norms = np.einsum("ir,ir->r", x.conj(), x).real
    if not np.allclose(norms, 1, atol=atol, rtol=0):
        raise ValueError("TDA roots must have unit norm")
    if calculation.channel not in {"singlet", "triplet", "openshell"}:
        raise ValueError("channel must be singlet, triplet, or openshell")
    nspin = 2 if calculation.channel == "openshell" else 1
    counts = calculation.occupied_counts
    orbitals = calculation.orbital_coefficients
    if (len(orbitals) != nspin or len(counts) != nspin
            or set(calculation.windows) != set(range(nspin))):
        raise ValueError("orbital channels, occupied_counts and windows must match the spin channel")
    points = np.asarray(calculation.kpoints_fractional)
    if points.ndim != 2 or not len(points):
        raise ValueError("require a nonempty k mesh")
    nk = len(points)
    points = real_array(points, (nk, 3), "kpoints_fractional")
    weights = real_array(calculation.weights, (nk,), "weights")
    if np.any(weights <= 0):
        raise ValueError("TDA requires positive k weights")
    overlaps = np.asarray(calculation.overlaps)
    if overlaps.ndim != 3 or overlaps.shape[0] != nk:
        raise ValueError("overlaps must have shape (nk, nao, nao)")
    nao = overlaps.shape[1]
    if calculation.ao_labels is not None and len(calculation.ao_labels) != nao:
        raise ValueError("AO label count and overlap dimensions differ")
    for sk in overlaps:
        metric(sk, nao)
    windows = {}
    norm_error = 0.
    for spin, row in enumerate(orbitals):
        count = counts[spin]
        occ, virt = calculation.windows[spin]
        if (not isinstance(count, (int, np.integer)) or isinstance(count, bool)
                or any(not isinstance(w, range) or not w or w.step != 1 for w in (occ, virt))
                or occ.start < 0 or occ.stop > count or virt.start < count):
            raise ValueError("invalid occupied/virtual band windows or occupied count")
        windows[spin] = (occ, virt)
        if len(row) != nk:
            raise ValueError("each spin must supply one coefficient matrix per k point")
        for c, sk in zip(row, overlaps):
            if (not isinstance(c, np.ndarray) or c.ndim != 2 or c.shape[0] != nao
                    or c.shape[1] < virt.stop or not np.all(np.isfinite(c))):
                raise ValueError("coefficient dimensions or values disagree with the basis and windows")
            error = float(np.max(np.abs(c.conj().T @ sk @ c - np.eye(c.shape[1]))))
            if not np.isfinite(error) or error > atol:
                raise ValueError("raw orbitals are not S-orthonormal")
            norm_error = max(norm_error, error)
    data = _ordered_transitions(replace(data, x=x, energies_ev=energies), windows, nk)
    return replace(calculation, data=data, windows=windows, overlaps=overlaps,
                   orbital_coefficients=tuple(orbitals), occupied_counts=tuple(map(int, counts)),
                   kpoints_fractional=points, weights=weights), norm_error
