"""Double-valued small representations and Wigner corepresentations at one k."""
from dataclasses import dataclass, replace
from typing import NamedTuple

import numpy as np

from stateid._validation import matrix, positive_tolerance
from .groups import LittleGroup, find_little_group, real_array, representation_errors
from .irreps import IrrepSet, spgrep_irreps
from .representation import SewingMatrix, project_sewing_matrix
from .tables import CharacterMatch, decompose_characters


def symmetry_from_moments(cell, magnetic_moments, *, spinor, symprec=1e-6, mag_symprec=1e-5):
    """Spatial stabilizer of signed scalar moments or magnetic group of axial vectors."""
    try:
        import spglib
    except ImportError as exc:
        raise ImportError("install stateid[symmetry] for magnetic symmetry discovery") from exc
    nat = len(cell.species)
    lattice = real_array(cell.lattice_angstrom, (3, 3), "lattice")
    positions = real_array(cell.fractional_positions, (nat, 3), "fractional_positions")
    if not nat or np.linalg.matrix_rank(lattice) != 3:
        raise ValueError("magnetic symmetry requires atoms and a nonsingular lattice")
    values = np.asarray(magnetic_moments)
    if values.dtype.kind not in "iuf" or any(isinstance(v, (bool, np.bool_))
                                             for v in np.asarray(magnetic_moments, dtype=object).flat):
        raise ValueError("magnetic_moments must be real numbers in atom order")
    moments = real_array(values, (nat, 3) if spinor else (nat,), "magnetic_moments")
    result = spglib.get_magnetic_symmetry(
        (lattice, positions, cell.species_ids, moments),
        symprec=positive_tolerance(symprec), mag_symprec=positive_tolerance(mag_symprec),
        is_axial=spinor, with_time_reversal=spinor)
    if result is None:
        raise ValueError("spglib could not identify the symmetry of the supplied magnetic order")
    return result["rotations"], result["translations"], result["time_reversals"].astype(bool)


@dataclass(frozen=True)
class Corep:
    wigner_type: str | None
    constituents: tuple[str, ...]  # restriction to the unitary subgroup, including repeats
    dimension: int


@dataclass(frozen=True)
class MagneticReference:
    group: LittleGroup
    spin_matrices: np.ndarray  # unitary parts, before complex conjugation
    unitary_indices: np.ndarray
    unitary_reference: IrrepSet
    coreps: dict[str, Corep]

    @property
    def backend(self):
        return self.unitary_reference.backend


def _wigner_coreps(group, unitary, reference):
    """Classify extensions from H by the projective Wigner test and intertwining characters."""
    anti = np.flatnonzero(group.time_reversals)
    chars = reference.characters
    dims = {key: rep.shape[1] for key, rep in zip(chars, reference.matrices)}
    if not len(anti):
        return {key: Corep(None, (key,), dim) for key, dim in dims.items()}

    table, omega = group.multiplication, group.factor_system
    local = {val: i for i, val in enumerate(unitary)}
    squares = [local[s] for s in table[anti, anti]]
    # For s = a h a^-1, s a = a h; compare the two semilinear products.
    a = anti[0]
    sa_order = {val: h for h, val in zip(unitary, table[unitary, a])}
    conjugates = np.array([sa_order[val] for val in table[a, unitary]])
    perm = [local[s] for s in conjugates]
    factor = omega[conjugates, a] / omega[a, unitary]
    coreps, used = {}, set()
    for name, row in chars.items():
        if name in used:
            continue
        indicator = np.sum(omega[anti, anti] * row[squares]) / len(unitary)
        eta = int(np.rint(indicator.real))
        partners = [key for key, candidate in chars.items() if np.allclose(
            candidate[perm], factor * row.conj(), atol=10 * group.atol, rtol=0)]
        if (abs(indicator - eta) > 10 * group.atol or eta not in (-1, 0, 1)
                or len(partners) != 1 or (partners[0] == name) != (eta != 0)):
            raise ValueError("inconsistent Wigner indicator or conjugate irrep")
        pair = (name,) if eta == 1 else (name, partners[0])
        coreps[f"corep_{len(coreps)}"] = Corep(
            {1: "a", -1: "b", 0: "c"}[eta], pair, sum(dims[key] for key in pair))
        used.update(pair)
    return coreps


def magnetic_spinor_reference(lattice, rotations, translations, time_reversals, kpoint,
                              *, bloch_phase=1, atol=1e-8):
    """Build the spin-1/2 factor system on the magnetic little group, in the input cell."""
    try:
        from spgrep.spinor import get_spinor_unitary_rotation
    except ImportError as exc:
        raise ImportError("install stateid[symmetry] for spinor representations") from exc
    lattice = real_array(lattice, (3, 3), "lattice")
    if np.linalg.matrix_rank(lattice) != 3 or time_reversals is None:
        raise ValueError("require a nonsingular lattice and an explicit time_reversals array")
    group = find_little_group(rotations, translations, kpoint, bloch_phase=bloch_phase,
                              time_reversals=time_reversals, atol=atol)
    anti = group.time_reversals
    # Same SU(2) section as the unitary reference tables. Theta = -i sigma_y K.
    spin = np.array([get_spinor_unitary_rotation(lattice, w) for w in group.rotations])
    spin[anti] = spin[anti] @ np.array([[0., -1.], [1., 0.]])
    signs = np.empty_like(group.factor_system)
    for g, left in enumerate(spin):
        products = left @ (spin.conj() if anti[g] else spin)
        target = spin[group.multiplication[g]]
        inner = np.sum(products * target.conj(), axis=(1, 2)) / 2
        signs[g] = np.where(inner.real > 0., 1., -1.)
        if not np.allclose(products, signs[g, :, None, None] * target, atol=atol, rtol=0):
            raise ValueError("spin lifts do not multiply up to the double-cover sign")
    group = replace(group, factor_system=group.factor_system * signs)
    unitary = np.flatnonzero(~anti)
    ref = spgrep_irreps(group.rotations[unitary], group.translations[unitary], kpoint,
                        bloch_phase=bloch_phase, spinor_lattice=lattice, atol=atol)
    if not np.allclose(group.factor_system[np.ix_(unitary, unitary)], ref.group.factor_system,
                       atol=atol, rtol=0):
        raise ValueError("unitary and magnetic spinor factor systems disagree")
    return MagneticReference(group, spin, unitary, ref, _wigner_coreps(group, unitary, ref))


class MagneticSubspace(NamedTuple):
    representations: tuple[SewingMatrix, ...]
    unitary_match: CharacterMatch
    multiplicities: dict[str, int]
    unitarity_error: float
    group_error: float


def project_spinor_subspace(coefficients, operations, group, overlap, *, atol=1e-5):
    """Project semilinear spinor maps and require metric, closure and group-law checks."""
    coefficients = matrix(coefficients, "coefficients")
    overlap = matrix(overlap, "overlap")
    if len(operations) != group.order:
        raise ValueError("supply one spinor AO matrix per magnetic little-group operation")
    reps = []
    for i, (b, anti) in enumerate(zip(operations, group.time_reversals)):
        rep = project_sewing_matrix(
            coefficients.conj() if anti else coefficients, coefficients, b,
            overlap.conj() if anti else overlap, overlap, orthonormalize_basis=False, atol=atol)
        if rep.ao_metric_error > atol:
            raise ValueError(f"operation {i}: spinor AO map does not preserve the overlap metric")
        if rep.closure_error > atol:
            raise ValueError(f"operation {i}: selected spinor subspace is not closed")
        reps.append(rep)
    d = np.stack([r.matrix for r in reps])
    unitarity, law = representation_errors(d, group)
    if max(unitarity, law) > atol:
        raise ValueError("spinor subspace violates the semilinear group law or unitarity")
    return tuple(reps), unitarity, law


def analyze_magnetic_subspace(coefficients, operations, reference, overlap, *, atol=1e-5):
    """Project B_g K^theta in an S-orthonormal space and decompose complete coreps."""
    reps, unitarity, law = project_spinor_subspace(
        coefficients, operations, reference.group, overlap, atol=atol)
    chars = [np.trace(reps[i].matrix) for i in reference.unitary_indices]
    match = decompose_characters(chars, reference.unitary_reference.characters, atol=atol)
    if not match.valid:
        raise ValueError("invalid double-valued unitary character decomposition")
    counts = {}
    for key, corep in reference.coreps.items():
        members = corep.constituents
        count = match.multiplicities.get(members[0], 0)
        if corep.wigner_type == "b":
            if count % 2:
                raise ValueError("incomplete type-b corepresentation")
            count //= 2
        elif corep.wigner_type == "c" and count != match.multiplicities.get(members[1], 0):
            raise ValueError("unpaired conjugate irreps in type-c corepresentation")
        if count:
            counts[key] = count
    return MagneticSubspace(tuple(reps), match, counts, unitarity, law)
