"""Align spin-space-group operations and compare spin-1/2 little-group characters."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation

from .ao import match_periodic_sites
from .groups import LittleGroup, fractional_rotation, real_array, representation_errors

# IRSSG 1.0.4 prints geometry and spin lifts to 3 decimals, characters to 2.
_OP_TOL = 0.0008
_CHAR_TOL = 0.008


def _spatial_setting(data, setting, origin):
    inv = np.linalg.inv(setting)
    rotations = np.array([fractional_rotation(inv @ w @ setting) for w in data["rotations"]])
    translations = (data["translations"] + data["rotations"] @ origin - origin) @ inv.T
    return rotations, translations


def _spin_lift(frame):
    x, y, z, w = Rotation.from_matrix(frame).as_quat()
    return np.array([[w-1j*z, -y-1j*x], [y-1j*x, w+1j*z]])


def _spatial_candidates(native, w, t, anti):
    candidates = []
    for idx, op in native.items():
        if op.anti == anti and np.array_equal(op.rotation, w):
            delta = op.translation - t
            if np.max(abs(delta - np.rint(delta))) <= _OP_TOL:
                candidates.append(idx)
    return candidates


def align_spin_frame(cell, moments, full, setting, origin, native, *, frame, symprec, mag_symprec):
    """Require every spin-space operation to preserve the supplied moment pattern."""
    rotations, translations = _spatial_setting(full, setting, origin)
    spins = full["spin"]
    maps, candidates = [], []
    for w, t, anti in zip(rotations, translations, full["anti"]):
        mapped = cell.fractional_positions @ w.T + t
        perm, _, _ = match_periodic_sites(cell.fractional_positions, mapped, cell.lattice_angstrom,
                                           cell.species, symprec)
        maps.append(perm)
        ids = _spatial_candidates(native, w, t, anti)
        if not ids:
            raise ValueError("IRSSG and SSGReps spatial settings do not match")
        candidates.append(ids)
    targets = moments[maps]
    def moments_residual(f):
        return moments @ (f @ spins @ f.T).transpose(0, 2, 1) - targets
    def matches(f):
        used = []
        for spin, ids in zip(f @ spins @ f.T, candidates):
            hits = [i for i in ids if np.max(abs(native[i].spin - spin)) <= _OP_TOL]
            if len(hits) != 1:
                return False
            used.extend(hits)
        return len(used) == len(native) == len(set(used))
    def valid(f):
        return np.max(np.linalg.norm(moments_residual(f), axis=-1)) <= mag_symprec and matches(f)

    if frame is not None:
        f = real_array(frame, (3, 3), "spin_frame")
        if (abs(np.linalg.det(f)-1) > 1e-8 or np.max(abs(f.T @ f-np.eye(3))) > 1e-8
                or not valid(f)):
            raise ValueError("spin_frame must be a proper rotation mapping all sites, moments and native spin operations")
        return f
    # Fix the otherwise free azimuth of collinear order to the IRSSG finite spin-only section.
    starts = list(Rotation.create_group("O").as_matrix())
    axis = moments[np.argmax(np.linalg.norm(moments, axis=1))]
    z = axis / np.linalg.norm(axis)
    x = np.cross(z, np.eye(3)[np.argmin(abs(z))])
    x /= np.linalg.norm(x)
    starts = [np.eye(3), np.column_stack([x, np.cross(z, x), z]), *starts]
    for start in starts:
        if valid(start):
            return start
    for start in starts:
        fit = least_squares(lambda v: moments_residual(Rotation.from_rotvec(v).as_matrix() @ start).ravel(),
                            np.zeros(3), gtol=1e-13, ftol=1e-13, xtol=1e-13)
        f = Rotation.from_rotvec(fit.x).as_matrix() @ start
        if valid(f):
            return f
    raise ValueError("could not align the spin frames and magnetic moments; supply an explicit spin_frame")


@dataclass(frozen=True)
class SpinSpaceTable:
    group: LittleGroup
    spin_matrices: np.ndarray
    characters: np.ndarray  # full coreps restricted to unitary columns, SSGReps lifts
    report: dict


def compare_spin_tables(data, native, table, setting, origin, frame, k, *, bloch_phase=1):
    """Match complete Bloch-character rows after aligning Seitz representatives and SU(2) lifts."""
    w, t = _spatial_setting(data, setting, origin)
    anti, mul = data["anti"], data["multiplication"]
    k = real_array(k, (3,), "kpoint")
    phase_k = bloch_phase * k
    if not np.allclose(table.kpoint, phase_k, atol=6e-7, rtol=0):
        raise ValueError("IRSSG returned a different k point")
    u = frame @ data["spin"] @ frame.T
    lift = _spin_lift(frame)
    spins = np.array([lift @ v @ (lift.T if a else lift.conj().T) for v, a in zip(data["lifts"], anti)])
    native_ids, shifts, signs = [], [], []
    for i in range(len(w)):
        ids = [j for j in _spatial_candidates(native, w[i], t[i], anti[i])
               if np.max(abs(native[j].spin - u[i])) <= _OP_TOL]
        if len(ids) != 1:
            raise ValueError("little-group operations have no unique cross-library identification")
        idx = ids[0]
        native_ids.append(idx)
        shifts.append(np.rint(native[idx].translation - t[i]).astype(int))
        if not anti[i]:
            lifts = [s for s in (1, -1) if np.max(abs(native[idx].lift-s*spins[i])) <= _OP_TOL]
            if len(lifts) != 1:
                raise ValueError("unitary spin lifts disagree beyond a central sign")
            signs.append(lifts[0])
    unitary = np.flatnonzero(~anti)
    ids = [native_ids[i] for i in unitary]
    if (len(set(native_ids)) != len(w) or set(ids) != set(table.columns)
            or {native_ids[i] for i in np.flatnonzero(anti)} != set(table.anti_ids)):
        raise ValueError("the two libraries returned different little groups")
    permutation = [table.columns.index(i) for i in ids]
    shifts = np.array(shifts)
    # Native 'phase' is referred to the input-cell conventional origin used by IRSSG.
    ir_phase = table.phase[permutation]
    ir_t = (t + shifts)[unitary]
    exact_phase = np.exp(-2j*np.pi*(ir_t @ phase_k))
    if np.max(abs(ir_phase-exact_phase)) > _CHAR_TOL:
        raise ValueError("IRSSG Bloch phases do not match the input translation representatives")
    correction = signs * np.exp(-2j*np.pi*(shifts[unitary] @ phase_k))
    labels = list(table.characters)
    ir_rows = np.array([row[permutation]*exact_phase for row in table.characters.values()])
    rows = data["bloch_characters"]
    errors = np.max(abs((rows*correction)[:, None, :] - ir_rows[None, :, :]), axis=2)
    hits = errors <= _CHAR_TOL
    if not (np.all(hits.sum(axis=0) == 1) and np.all(hits.sum(axis=1) == 1)):
        raise ValueError(f"character comparison is not bijective at {table.name} (worst nearest row {errors.min(axis=1).max():.4g})")
    matched = hits.argmax(axis=1)
    # Compute the physical factor directly, including the spin sign of antiunitary products.
    if not (np.array_equal(w[:, None] @ w, w[mul]) and np.array_equal(anti[:, None] ^ anti, anti[mul])):
        raise ValueError("inconsistent spin-space multiplication table")
    delta = t[:, None, :] + np.einsum("aij,bj->abi", w, t) - t[mul]
    lattice_shifts = np.rint(delta).astype(int)
    if np.max(abs(delta-lattice_shifts)) > 1e-7:
        raise ValueError("little group does not close modulo the input magnetic translations")
    factors = np.empty(mul.shape, complex)
    for i, a in enumerate(anti):
        product = spins[i] @ (spins.conj() if a else spins)
        central = np.trace(product @ spins[mul[i]].conj().transpose(0, 2, 1), axis1=1, axis2=2)/2
        signs_product = np.where(central.real > 0, 1, -1)
        if np.max(abs(product-signs_product[:, None, None]*spins[mul[i]])) > 1e-7:
            raise ValueError("spin lifts violate the semilinear multiplication law")
        factors[i] = signs_product * np.exp(-2j*np.pi*(lattice_shifts[i] @ phase_k))
    # Compare against the independently supplied SSGReps projective factor in Bloch gauge.
    f = np.exp(-2j*np.pi*(data["translations"] @ np.linalg.solve(setting.T, phase_k)))
    fprod = f[:, None] * np.where(anti[:, None], f.conj(), f) / f[mul]
    if np.max(abs(fprod * data["projective_factor"] - factors)) > 1e-7:
        raise ValueError("SSGReps factor system disagrees with the spin and translation products")
    dk = np.array([(-1 if a else 1)*np.linalg.solve(r.T, k)-k for r, a in zip(w, anti)])
    if np.max(abs(dk-np.rint(dk))) > 1e-7:
        raise ValueError("a supplied operation leaves the input little group")
    group = LittleGroup(np.arange(len(w)), w, t, k, np.rint(dk).astype(int), mul,
                        lattice_shifts, factors, 1e-8, bloch_phase, anti)
    operations = [dict(ssgreps_id=i+1, irssg_id=idx, antiunitary=bool(anti[i]),
                       rotation=w[i].tolist(), translation=t[i].tolist(), spin_rotation=u[i].tolist(),
                       spin_lift_real=spins[i].real.tolist(), spin_lift_imag=spins[i].imag.tolist(),
                       irssg_translation_shift=shifts[i].tolist()) for i, idx in enumerate(native_ids)]
    for i, sign in zip(unitary, signs):
        operations[i]["irssg_lift_sign"] = sign
    coreps = [dict(ssgreps=f"r{i+1}", irssg=labels[j], dimension=int(data["dimensions"][i]),
                   wigner_type={0: None, 1: "a", 4: "b", 2: "c"}[int(data["torsion"][i])],
                   character_real=row.real.tolist(), character_imag=row.imag.tolist(),
                   irssg_character_real=(ir_rows[j]/correction).real.tolist(),
                   irssg_character_imag=(ir_rows[j]/correction).imag.tolist(),
                   comparison_maxabs=float(errors[i, j])) for i, (row, j) in enumerate(zip(rows, matched))]
    for i, record in enumerate(coreps):
        key = f"corep_{i}"
        if key in data:
            matrices = f[:, None, None] * data[key]
            unitary_error, group_error = representation_errors(matrices, group)
            trace_error = np.max(abs(np.trace(matrices[unitary], axis1=1, axis2=2) - rows[i]))
            if max(unitary_error, group_error, trace_error) > 1e-7:
                raise ValueError("reference matrices disagree with their Bloch characters or group products")
            record.update(matrix_real=matrices.real.tolist(), matrix_imag=matrices.imag.tolist(),
                          group_error=group_error, unitarity_error=unitary_error)
    report = dict(kpoint_fractional=k.tolist(), bloch_phase=bloch_phase, ssgreps_k_pure=data["k_pure"].tolist(),
                  irssg_kname=table.name, unitary_order=len(unitary), antiunitary_order=int(sum(anti)),
                  unitary_operation_ids=(unitary+1).tolist(), operations=operations, corepresentations=coreps)
    if "corep_0" in data:
        report.update(product_operation_ids=(mul+1).tolist(), factor_real=factors.real.tolist(),
                      factor_imag=factors.imag.tolist())
    return SpinSpaceTable(group, spins, rows, report)
