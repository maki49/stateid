"""Space-group symmetry of scalar, spin-conserving TDA roots at fixed momentum."""

from dataclasses import dataclass
from numbers import Integral

import numpy as np

from stateid._validation import matrix, positive_tolerance
from stateid.models import Structure
from .groups import representation_errors
from .irreps import LittleGroupAnalysis
from .representation import Representation, SewingMatrix
from .tables import decompose_characters


@dataclass(frozen=True)
class ParticleHoleBlock:
    """Consecutive amplitude rows for one spin and one zero-based hole k index.

    The complete product has the occupied index outside, the virtual index
    inside. The electron k point has the same row index in the paired list.
    Block order can differ from the k-point list and is explicit.
    """
    k_index: int
    spin: str | int
    noccupied: int
    nvirtual: int


@dataclass(frozen=True)
class ExcitonSymmetryAnalysis:
    symmetry: LittleGroupAnalysis
    scope: str
    reference_characters: np.ndarray | None
    root_orthonormality_error: float
    orbital_closure_error: float
    orbital_metric_error: float
    orbital_unitarity_error: float
    orbital_group_error: float
    kpoint_permutations: np.ndarray  # source-to-target pair-row indices
    # The TDAData workflow also knows the primitive cell and root spectrum.
    cell: Structure | None = None
    roots: tuple[int, ...] = ()
    energies_ev: np.ndarray | None = None
    energy_commutator_maxabs_ev: float | None = None


def _mesh(value, name):
    k = np.asarray(value)
    if (k.ndim != 2 or k.shape[1] != 3 or not len(k) or k.dtype.kind not in "iuf"
            or not np.all(np.isfinite(k))):
        raise ValueError(f"{name} must be a nonempty finite real (nk,3) array")
    return k.astype(float, copy=False)


def kpoint_permutations(kpoints, group, *, atol=1e-8):
    """Return source-to-target k indices for each operation, modulo reciprocal G.

    Require an explicit closed mesh with exactly one representative per k.
    A symmetry-reduced mesh needs an independently verified unfolding adapter.
    """
    atol = positive_tolerance(atol)
    k = _mesh(kpoints, "kpoints")
    result = np.empty((group.order, len(k)), dtype=int)
    for op_index, rotation in enumerate(group.rotations):
        targets = np.linalg.solve(rotation.T, k.T).T
        for source_index, target in enumerate(targets):
            delta = k - target
            matches = np.flatnonzero(np.max(np.abs(delta - np.rint(delta)), axis=1) <= atol)
            if len(matches) != 1:
                raise ValueError(f"operation {op_index}, k {source_index}: expected one mesh target modulo G")
            result[op_index, source_index] = matches[0]
        if len(np.unique(result[op_index])) != len(k):
            raise ValueError(f"operation {op_index}: k mapping is not bijective")
    for left in range(group.order):
        for right in range(group.order):
            if not np.array_equal(result[left, result[right]],
                                  result[group.multiplication[left, right]]):
                raise ValueError("k permutations violate the group multiplication table")
    return result


def _paired_mesh(kpoints, electron_kpoints, group):
    """Validate both quotient actions with the same row index for each pair."""
    holes = _mesh(kpoints, "kpoints")
    q = group.kpoint
    if electron_kpoints is None:
        if not np.allclose(q, np.rint(q), atol=group.atol, rtol=0):
            raise ValueError("finite q requires explicit electron_kpoints paired with the hole kpoints")
        return holes, holes, kpoint_permutations(holes, group, atol=group.atol)

    electrons = _mesh(electron_kpoints, "electron_kpoints")
    if electrons.shape != holes.shape:
        raise ValueError("electron_kpoints must match the hole kpoints row-wise")
    delta = electrons - holes - q
    if not np.allclose(delta, np.rint(delta), atol=group.atol, rtol=0):
        raise ValueError("electron minus hole momentum must equal q modulo reciprocal lattice vectors (G)")
    hole_permutations = kpoint_permutations(holes, group, atol=group.atol)
    if not np.array_equal(holes, electrons):
        electron_permutations = kpoint_permutations(electrons, group, atol=group.atol)
        if not np.array_equal(hole_permutations, electron_permutations):
            raise ValueError("hole and electron k permutations must preserve the paired rows")
    return holes, electrons, hole_permutations


def apply_particle_hole_sewing(amplitudes, occupied, virtual):
    """Apply D_occ* X D_virt^T to X[noccupied, nvirtual, nroots].

    D_occ and D_virt have target rows and source columns. The star on the
    occupied block represents annihilation. No ph-by-ph matrix is formed.
    """
    return np.einsum('ji,iar,ba->jbr', np.asarray(occupied).conj(), amplitudes, virtual, optimize=True)


def _identity_index(group):
    return int(np.flatnonzero(np.all(group.rotations == np.eye(3), axis=(1, 2)))[0])


def _generators(group, identity):
    """Find generators so expensive orbital products need only generator left factors."""
    generators = []
    reachable = {identity}
    for op in range(group.order):
        if op in reachable:
            continue
        generators.append(op)
        frontier = list(reachable)
        while frontier:
            current = frontier.pop()
            for gen in generators:
                product = group.multiplication[gen, current]
                if product not in reachable:
                    reachable.add(product)
                    frontier.append(product)
    return generators


@dataclass(frozen=True)
class _CheckedSewing:
    matrices: list[list[np.ndarray]]
    metric_by_operation: list[float]
    closure_error: float
    unitarity_error: float
    group_error: float


def _checked_sewing(maps, dimensions, target_blocks, k_indices, kpoints, group, atol, name):
    identity = _identity_index(group)
    if len(maps) != group.order or any(len(row) != len(dimensions) for row in maps):
        raise ValueError(f"{name}: supply a sewing matrix for each operation and source block")
    matrices, metric_by_operation = [], []
    closure_error = unitarity_error = group_error = 0.0
    for op_index, row in enumerate(maps):
        checked_row = []
        metric_error = 0.0
        for source, sewing in enumerate(row):
            if not isinstance(sewing, SewingMatrix):
                raise ValueError(f"{name}: expected SewingMatrix with closure and metric diagnostics")
            dim = dimensions[source]
            target = target_blocks[op_index, source]
            d = matrix(sewing.matrix, f'{name} sewing matrix')
            if d.shape != (dimensions[target], dim) or dimensions[target] != dim:
                raise ValueError(f"{name}, operation {op_index}, block {source}: incompatible orbital dimensions")
            for field, value in (('closure', sewing.closure_error), ('AO metric', sewing.ao_metric_error)):
                if not np.isfinite(value) or value < 0 or value > atol:
                    raise ValueError(f"{name}, operation {op_index}, block {source}: {field} error {value:.3g}")
            metric_error = max(metric_error, sewing.ao_metric_error)
            closure_error = max(closure_error, sewing.closure_error)
            if dim:
                error = float(np.linalg.norm(d.conj().T @ d - np.eye(dim)) / np.sqrt(dim))
                if error > atol:
                    raise ValueError(f"{name}, operation {op_index}, block {source}: nonunitary sewing ({error:.3g})")
                unitarity_error = max(unitarity_error, error)
            checked_row.append(d)
        matrices.append(checked_row)
        metric_by_operation.append(metric_error)

    # An identity representative can itself contain an integer translation.
    for source, dim in enumerate(dimensions):
        if dim:
            k = kpoints[k_indices[source]]
            phase = np.exp(-2j * np.pi * group.bloch_phase * (k @ group.translations[identity]))
            error = np.linalg.norm(matrices[identity][source] - phase * np.eye(dim)) / np.sqrt(dim)
            if error > atol:
                raise ValueError(f"{name}, block {source}: invalid identity sewing ({error:.3g})")
            group_error = max(group_error, float(error))
    # Induction on generator words gives all products. Evaluate the Seitz
    # translation cocycle at the final momentum of this one-body endpoint.
    for left in _generators(group, identity):
        for right in range(group.order):
            product = group.multiplication[left, right]
            shift = group.lattice_shifts[left, right]
            for source, dim in enumerate(dimensions):
                if not dim:
                    continue
                middle = target_blocks[right, source]
                target = target_blocks[product, source]
                phase = np.exp(-2j * np.pi * group.bloch_phase * (kpoints[k_indices[target]] @ shift))
                lhs = matrices[left][middle] @ matrices[right][source]
                delta = lhs - phase * matrices[product][source]
                error = float(np.linalg.norm(delta) / np.sqrt(dim))
                if error > atol:
                    raise ValueError(f"{name}, operations {left}*{right}, block {source}: "
                                     f"projective sewing group law fails ({error:.3g})")
                group_error = max(group_error, error)
    return _CheckedSewing(matrices, metric_by_operation, closure_error, unitarity_error, group_error)


def _check_reference_characters(characters, group, atol):
    phases = np.asarray(characters, dtype=complex)
    if phases.shape != (group.order,) or not np.all(np.isfinite(phases)):
        raise ValueError("reference character requires one finite scalar per operation")
    # K0=Gamma, so its multiplication is ordinary even for a finite-q little
    # group. Only the exciton representation uses group.factor_system.
    unitary = np.max(np.abs(np.abs(phases)**2 - 1))
    law = np.max(np.abs(phases[:, None] * phases[None, :] - phases[group.multiplication]))
    if max(unitary, law) > atol:
        raise ValueError("reference characters do not form a unitary Gamma representation")
    return phases


def _block_permutation_sign(targets, dimensions):
    """Determinant of a block permutation with equal dimension along each cycle."""
    visited = set()
    exponent = 0
    for start in range(len(targets)):
        if start in visited:
            continue
        current, count = start, 0
        while current not in visited:
            visited.add(current)
            count += 1
            current = targets[current]
        exponent += (count - 1) * dimensions[start]
    return (-1) ** exponent


def reference_determinant_characters(kpoints, occupied_maps, group, *, atol=1e-5):
    """Return the full Slater-reference phase for an integer-occupied Gamma state.

    occupied_maps is operation × spin × source-k of Sewings from ALL occupied
    spin orbitals. Include both spin channels (duplicate a restricted spatial
    orbital map twice); use an empty (0,0) SewingMatrix for an empty block.
    The caller certifies that these are the full occupied spaces, since LR
    window metadata alone cannot establish reference occupations. A reference
    with non-Gamma total momentum requires a different representation. The
    supplied group can be the finite-q subgroup, with the same Seitz
    representatives as the excitation analysis. The reference phase obeys
    ordinary multiplication on this subgroup because K0 is zero modulo G.
    """
    atol = positive_tolerance(atol)
    permutations = kpoint_permutations(kpoints, group, atol=group.atol)
    k = np.asarray(kpoints, dtype=float)
    if (len(occupied_maps) != group.order or any(len(row) != 2 for row in occupied_maps)
            or any(len(spin) != len(k) for row in occupied_maps for spin in row)):
        raise ValueError("reference requires operations × two spins × full k mesh of occupied sewings")
    flat = [[sewing for spin in row for sewing in spin] for row in occupied_maps]
    if any(not isinstance(s, SewingMatrix) for s in flat[0]):
        raise ValueError("reference occupied maps must be SewingMatrix objects")
    dimensions = [matrix(s.matrix, 'reference occupied sewing').shape[1] for s in flat[0]]
    k_indices = np.tile(np.arange(len(k)), 2)
    targets = np.concatenate([permutations, permutations + len(k)], axis=1)
    occupied = _checked_sewing(flat, dimensions, targets, k_indices,
                               k, group, atol, 'reference occupied')
    momentum = np.array(dimensions) @ k[k_indices]
    if not np.allclose(momentum, np.rint(momentum), atol=group.atol, rtol=0):
        raise ValueError("Slater reference does not have zero total momentum modulo G")
    phases = [_block_permutation_sign(targets[g], dimensions)
              * np.prod([np.linalg.det(d) for d in row]) for g, row in enumerate(occupied.matrices)]
    return _check_reference_characters(phases, group, atol)


def analyze_tda_exciton(amplitudes, blocks, kpoints, occupied_maps, virtual_maps,
                        reference, *, electron_kpoints=None, reference_characters=None,
                        cell=None, atol=1e-5):
    """Analyze fixed-q TDA roots in complete spin-conserving ph products.

    amplitudes is (nph,nroots), Euclidean orthonormal in the ORIGINAL orbital
    gauge of the SewingMatrix inputs. blocks specifies consecutive ph rows.
    kpoints lists the hole momenta. At finite q, give electron_kpoints in
    the same row order, with k_e - k_h = q modulo G for each row. At Gamma,
    omitting electron_kpoints uses the same k points for the two endpoints.
    Maps are operation × source block, for the same Seitz representatives as
    the IrrepSet at q. The two endpoint permutations must preserve the
    pairing. The product of their one-body translation factors yields the
    q little group's projective factor system.
    Supply reference_determinant_characters(...) to include a verified
    zero-momentum Slater reference phase. The default result describes the
    excitation operator. Supply the matching primitive Structure as cell
    to retain its coordinate system for subsequent selection rules.
    """
    atol = positive_tolerance(atol)
    group = reference.group
    holes, electrons, permutations = _paired_mesh(kpoints, electron_kpoints, group)
    x = matrix(amplitudes, 'TDA amplitudes')
    blocks = tuple(blocks)
    if not blocks or not x.shape[0] or not x.shape[1]:
        raise ValueError("select at least one ph block and one TDA root")
    lookup = {}
    for i, block in enumerate(blocks):
        if not isinstance(block, ParticleHoleBlock):
            raise ValueError("expected ParticleHoleBlock entries")
        values = (block.k_index, block.noccupied, block.nvirtual)
        if (any(isinstance(v, (bool, np.bool_)) or not isinstance(v, Integral) for v in values)
                or not 0 <= block.k_index < len(holes) or min(block.noccupied, block.nvirtual) < 1):
            raise ValueError("invalid ph block k index or orbital dimensions")
        key = (block.k_index, block.spin)
        if key in lookup:
            raise ValueError("duplicate ph block for one k and spin")
        lookup[key] = i
    target_blocks = np.empty((group.order, len(blocks)), dtype=int)
    for op_index, permutation in enumerate(permutations):
        for source, block in enumerate(blocks):
            target = lookup.get((permutation[block.k_index], block.spin))
            if target is None:
                raise ValueError(f"operation {op_index}, block {source}: missing target ph block")
            target_blocks[op_index, source] = target
    occupied_sizes = [b.noccupied for b in blocks]
    virtual_sizes = [b.nvirtual for b in blocks]
    starts = np.cumsum([0]+[b.noccupied*b.nvirtual for b in blocks])
    if starts[-1] != len(x):
        raise ValueError("amplitude rows do not match the complete ph block layout")
    root_count = x.shape[1]
    norm_error = float(np.linalg.norm(x.conj().T @ x - np.eye(root_count)))
    if norm_error > atol:
        raise ValueError(f"TDA roots are not orthonormal ({norm_error:.3g})")
    k_indices = [b.k_index for b in blocks]
    occupied = _checked_sewing(occupied_maps, occupied_sizes, target_blocks,
                               k_indices, holes, group, atol, 'occupied')
    virtual = _checked_sewing(virtual_maps, virtual_sizes, target_blocks,
                              k_indices, electrons, group, atol, 'virtual')
    phases = (None if reference_characters is None else
              _check_reference_characters(reference_characters, group, atol))
    slices = [slice(first, last) for first, last in zip(starts[:-1], starts[1:])]
    representations = []
    transformed = np.empty_like(x)
    for op_index in range(group.order):
        for source, block in enumerate(blocks):
            amplitudes_block = x[slices[source]].reshape(block.noccupied, block.nvirtual, root_count)
            mapped = apply_particle_hole_sewing(amplitudes_block, occupied.matrices[op_index][source],
                                                virtual.matrices[op_index][source])
            transformed[slices[target_blocks[op_index, source]]] = mapped.reshape(-1, root_count)
        if phases is not None:
            transformed *= phases[op_index]
        d = x.conj().T @ transformed
        closure = float(np.linalg.norm(transformed - x @ d) / np.sqrt(root_count))
        if closure > atol:
            raise ValueError(f"operation {op_index}: TDA root subspace is not closed ({closure:.3g})")
        metric_error = max(occupied.metric_by_operation[op_index], virtual.metric_by_operation[op_index])
        representations.append(Representation(d, complex(np.trace(d)), closure, metric_error))
    unitary, law = representation_errors([r.matrix for r in representations], group)
    if max(unitary, law) > atol:
        raise ValueError("TDA root representation violates unitarity or the q little-group law")
    chi = np.array([r.character for r in representations])
    match = decompose_characters(chi, reference.characters, atol=atol)
    if not match.valid:
        raise ValueError("TDA root characters do not admit an integer irrep decomposition")
    result = LittleGroupAnalysis(tuple(representations), chi, match, law, unitary, reference)
    return ExcitonSymmetryAnalysis(
        symmetry=result,
        scope='excitation_operator' if phases is None else 'total_state',
        reference_characters=phases,
        root_orthonormality_error=norm_error,
        orbital_closure_error=max(occupied.closure_error, virtual.closure_error),
        orbital_metric_error=max(occupied.metric_by_operation + virtual.metric_by_operation),
        orbital_unitarity_error=max(occupied.unitarity_error, virtual.unitarity_error),
        orbital_group_error=max(occupied.group_error, virtual.group_error),
        kpoint_permutations=permutations,
        cell=cell,
    )
