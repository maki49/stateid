"""Common validation and transition indexing for TDA workflows."""

from dataclasses import replace

import numpy as np

from stateid._validation import matrix, metric, positive_tolerance
from stateid.models.data import paired_electron_indices
from stateid.symmetry.groups import real_array


def _ordered_transitions(calculation):
    """Order X as (spin, hole k, occupied i, virtual a at the paired electron k)."""
    data = calculation.data
    rows = np.asarray(data.transitions)
    if rows.shape != (len(data.x), 5) or rows.dtype.kind not in "iu":
        raise ValueError("transitions must have one integer (k, spin_h, i, spin_p, a) row per X row")
    # Small integer dtypes can overflow when we flatten the product indices.
    rows = rows.astype(np.intp, copy=False)
    if np.any(rows[:, 1] != rows[:, 3]):
        raise NotImplementedError("only spin-conserving TDA transitions are supported")

    nk = len(calculation.kpoints_fractional)
    size = len(rows)
    destinations = np.full(size, -1, dtype=np.intp)
    offset = 0
    for spin in calculation.windows:
        limits = [(occ.start, occ.stop, virt.start, virt.stop) for occ, virt in
                  (calculation.transition_window(spin, k) for k in range(nk))]
        i0, i1, a0, a1 = np.asarray(limits).T
        nvirt = a1 - a0
        starts = np.r_[0, np.cumsum((i1 - i0) * nvirt)]
        selected = rows[:, 1] == spin
        k, i, a = rows[selected][:, [0, 2, 4]].T
        if (np.any(k >= nk) or np.any(k < 0) or np.any(i < i0[k]) or np.any(i >= i1[k])
                or np.any(a < a0[k]) or np.any(a >= a1[k])):
            raise ValueError("transition outside the declared k or band window")
        destinations[selected] = offset + starts[k] + (i - i0[k]) * nvirt[k] + a - a0[k]
        offset += starts[-1]
    if offset != size:
        raise ValueError("TDA amplitudes must cover the complete transition windows")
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


def _per_k(value, nk):
    if isinstance(value, tuple):
        if len(value) != nk:
            raise ValueError("per-k counts and band windows must match the k mesh")
        return value
    return (value,) * nk


def _uniform_or_per_k(values):
    return values[0] if all(v == values[0] for v in values) else tuple(values)


def require_converged(data, root_numbers):
    if data.converged is not None and not np.all(data.converged[np.asarray(root_numbers) - 1]):
        raise ValueError("selected TDA roots did not converge")


def selected_roots(frame, roots, atol, gap_atol_ev):
    """Select an orthonormal group isolated from the rest of the supplied spectrum."""
    indices = np.asarray(roots)
    x = frame.data.x
    if (indices.ndim != 1 or not len(indices) or indices.dtype.kind not in "iu"
            or min(indices) < 1 or max(indices) > x.shape[1] or len(set(indices)) != len(indices)):
        raise ValueError("roots must be distinct one-based root numbers in every sector")
    require_converged(frame.data, indices)
    indices = indices.astype(int) - 1
    selected = x[:, indices]
    if not np.allclose(selected.conj().T @ selected, np.eye(len(indices)), atol=atol, rtol=0):
        raise ValueError("selected root group is not orthonormal")
    others = np.setdiff1d(np.arange(x.shape[1]), indices)
    energies = frame.data.energies_ev
    if others.size and np.min(abs(energies[indices, None] - energies[others])) <= gap_atol_ev:
        raise ValueError("selected root group cuts an unresolved exciton degeneracy")
    return selected


def transition_blocks(frame, amplitudes):
    """Split canonical rows into (occupied, virtual, root) views by spin and hole k."""
    chunks = {}
    offset = 0
    for spin in frame.windows:
        for k in range(len(frame.weights)):
            occ, virt = frame.transition_window(spin, k)
            end = offset + len(occ) * len(virt)
            chunks[spin, k] = (occ, virt, amplitudes[offset:end].reshape(len(occ), len(virt), -1))
            offset = end
    return chunks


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
    converged = data.converged
    if converged is not None:
        converged = np.asarray(converged)
        if converged.shape != energies.shape or converged.dtype.kind != 'b':
            raise ValueError("converged must have one boolean per TDA root")
    norms = np.einsum("ir,ir->r", x.conj(), x).real
    if converged is not None:
        norms = norms[converged]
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
    q = real_array(calculation.q_fractional, (3,), "q_fractional")
    electrons = paired_electron_indices(points, q, calculation.electron_k_indices)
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
    windows, occupied_counts = {}, []
    norm_error = 0.
    for spin, row in enumerate(orbitals):
        if len(row) != nk:
            raise ValueError("each spin must supply one coefficient matrix per k point")
        spin_counts = _per_k(counts[spin], nk)
        occ, virt = calculation.windows[spin]
        occ_ranges, virt_ranges = _per_k(occ, nk), _per_k(virt, nk)
        for c, sk, count, occ, virt in zip(row, overlaps, spin_counts, occ_ranges, virt_ranges):
            if (not isinstance(count, (int, np.integer)) or isinstance(count, bool)
                    or any(not isinstance(w, range) or not w or w.step != 1 for w in (occ, virt))
                    or occ.start < 0 or occ.stop > count or virt.start < count):
                raise ValueError("invalid occupied/virtual band windows or occupied count")
            if (not isinstance(c, np.ndarray) or c.ndim != 2 or c.shape[0] != nao
                    or c.shape[1] < virt.stop or not np.all(np.isfinite(c))):
                raise ValueError("coefficient dimensions or values disagree with the basis and windows")
            error = float(np.max(np.abs(c.conj().T @ sk @ c - np.eye(c.shape[1]))))
            if not np.isfinite(error) or error > atol:
                raise ValueError("raw orbitals are not S-orthonormal")
            norm_error = max(norm_error, error)
        windows[spin] = (_uniform_or_per_k(occ_ranges), _uniform_or_per_k(virt_ranges))
        occupied_counts.append(_uniform_or_per_k(tuple(map(int, spin_counts))))
    frame = replace(calculation, data=replace(data, x=x, energies_ev=energies, converged=converged),
                    windows=windows, overlaps=overlaps, orbital_coefficients=tuple(orbitals),
                    occupied_counts=tuple(occupied_counts), kpoints_fractional=points,
                    weights=weights, q_fractional=q, electron_k_indices=electrons)
    return replace(frame, data=_ordered_transitions(frame)), norm_error
