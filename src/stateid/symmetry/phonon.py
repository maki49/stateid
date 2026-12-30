"""Little-group action on mass-weighted Cartesian phonon modes."""

from dataclasses import dataclass

import numpy as np

from stateid._validation import matrix, positive_tolerance
from stateid.models import PhononModes, Structure
from .ao import match_periodic_sites
from .groups import cartesian_rotations, real_array, symmetry_from_structure
from .irreps import LittleGroupAnalysis, _analyze_projected, spgrep_irreps
from .representation import Representation


@dataclass(frozen=True)
class PhononSymmetryAnalysis:
    cell: Structure
    bands: tuple[int, ...]
    frequencies_thz: np.ndarray | None
    symmetry: LittleGroupAnalysis
    orthonormality_error: float

    @property
    def q_fractional(self):
        return self.symmetry.reference.group.kpoint


def _frequency_blocks(frequencies, count, tolerance):
    if frequencies is None:
        return [np.arange(count)]
    # Bound the full spread within a group, even for a chain of close pairs.
    indices = np.argsort(frequencies, kind="stable")
    blocks = []
    start = 0
    for j in range(1, count):
        if frequencies[indices[j]] - frequencies[indices[start]] > tolerance:
            blocks.append(np.sort(indices[start:j]))
            start = j
    blocks.append(np.sort(indices[start:]))
    return blocks


def _selected_blocks(groups, bands, frequencies, tolerance):
    if groups is None:
        return _frequency_blocks(frequencies, len(bands), tolerance)
    lookup = {int(band): i for i, band in enumerate(bands)}
    blocks = []
    for group in groups:
        selected = np.asarray(group)
        if (selected.ndim != 1 or not len(selected) or selected.dtype.kind not in "iu"
                or len(set(selected)) != len(selected) or any(i not in lookup for i in selected)):
            raise ValueError("each phonon group needs distinct supplied one-based band numbers")
        block = np.array([lookup[i] for i in selected])
        if frequencies is not None and np.ptp(frequencies[block]) > tolerance:
            raise ValueError("selected phonon group contains different frequencies")
        blocks.append(block)
    if not blocks:
        raise ValueError("supply at least one phonon group")
    return blocks


def analyze_phonon_modes(modes: PhononModes, *, groups=None, frequency_atol_thz=1e-5,
                         atol=1e-6, symprec=1e-6, reference=None):
    """Analyze supplied columns only, without solving a dynamical matrix.

    Use explicit groups of one-based band numbers or group by frequency.
    Each group must be closed. Without either, analyze all supplied columns
    as one invariant subspace. A supplied scalar IrrepSet must use the
    same primitive basis, origin and q convention.
    Equivalent sites must have equal masses. With no masses supplied the
    species labels must already distinguish isotopes.
    """
    atol = positive_tolerance(atol)
    symprec = positive_tolerance(symprec, "symprec")
    positive_tolerance(frequency_atol_thz, "frequency_atol_thz")
    cell = modes.cell
    n = len(cell.species)
    lattice = real_array(cell.lattice_angstrom, (3, 3), "lattice")
    positions = real_array(cell.fractional_positions, (n, 3), "positions")
    q = real_array(modes.q_fractional, (3,), "q_fractional")
    vectors = matrix(modes.eigenvectors, "phonon eigenvectors")
    count = vectors.shape[1]
    if vectors.shape[0] != 3*n or not 1 <= count <= 3*n:
        raise ValueError("supply (3*natom, nmodes) mass-weighted eigenvector columns")
    norm_error = float(np.linalg.norm(vectors.conj().T @ vectors - np.eye(count)))
    if norm_error > atol:
        raise ValueError(f"mass-weighted phonon eigenvectors are not orthonormal ({norm_error:.3g})")
    bands = (np.arange(1, count+1) if modes.band_numbers is None
             else np.asarray(modes.band_numbers))
    if (bands.shape != (count,) or bands.dtype.kind not in "iu" or len(set(bands)) != count
            or min(bands) < 1 or max(bands) > 3*n):
        raise ValueError("band_numbers must give distinct one-based labels in 1..3*natom")
    frequencies = modes.frequencies_thz
    if frequencies is not None:
        frequencies = real_array(frequencies, (count,), "frequencies_thz")
    blocks = _selected_blocks(groups, bands, frequencies, frequency_atol_thz)
    masses = modes.masses
    if masses is not None:
        masses = real_array(masses, (n,), "masses")
        if np.any(masses <= 0):
            raise ValueError("masses must be positive")

    # Convert C-type eigenvectors once, at the original (unfolded) q.
    # In cell gauge the return vector L from W tau_i + t = tau_j + L
    # is integral, so replacing W^-T q by q in its phase is exact.
    if modes.phase_convention == "phonopy":
        vectors = vectors * np.exp(2j * np.pi * (positions @ q)).repeat(3)[:, None]
    elif modes.phase_convention != "cell":
        raise ValueError("phase_convention must be 'phonopy' or 'cell'")
    if reference is None:
        w, t = symmetry_from_structure(lattice, positions, cell.species_ids, symprec=symprec)
        reference = spgrep_irreps(w, t, q, atol=1e-7)
    group = reference.group
    if (group.bloch_phase != 1 or group.time_reversals is not None
            or not np.allclose(group.kpoint, q, atol=group.atol, rtol=0)):
        raise ValueError("phonons require a unitary spatial reference at the supplied +q")
    rotations = cartesian_rotations(lattice, group, atol=atol)
    projected = [[] for _ in blocks]
    mapped = np.empty((n, 3, count), dtype=complex)
    for i, (w, t, r) in enumerate(zip(group.rotations, group.translations, rotations)):
        target, shifts, _ = match_periodic_sites(positions, positions @ w.T + t,
                                                 lattice, cell.species, symprec)
        if masses is not None and not np.allclose(masses[target], masses, atol=1e-8, rtol=0):
            raise ValueError("symmetry operation exchanges atoms with different masses")
        phase = np.exp(-2j * np.pi * (shifts @ q))
        mapped[target] = phase[:, None, None] * (r @ vectors.reshape(n, 3, count))
        metric_error = float(np.linalg.norm(r.T @ r - np.eye(3)) / np.sqrt(3))
        for block, reps in zip(blocks, projected):
            u = vectors[:, block]
            transformed = mapped.reshape(3*n, count)[:, block]
            d = u.conj().T @ transformed
            closure = float(np.linalg.norm(transformed - u @ d) / np.sqrt(len(block)))
            if closure > atol:
                raise ValueError(f"operation {i}: phonon bands {bands[block].tolist()} "
                                 f"are not closed ({closure:.3g})")
            reps.append(Representation(d, complex(np.trace(d)), closure, metric_error))

    results = []
    for block, reps in zip(blocks, projected):
        symmetry = _analyze_projected(reps, reference, atol)
        if not symmetry.match.valid:
            raise ValueError("phonon characters do not admit an integer irrep decomposition")
        results.append(PhononSymmetryAnalysis(
            cell, tuple(map(int, bands[block])),
            None if frequencies is None else frequencies[block], symmetry, norm_error))
    return tuple(results)
