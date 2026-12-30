"""Spatial selection rules for electric dipoles and one-phonon processes."""

from dataclasses import dataclass

import numpy as np

from stateid._validation import positive_tolerance
from .ao import match_periodic_sites
from .exciton import ExcitonSymmetryAnalysis, _check_reference_characters, _identity_index
from .groups import LittleGroup, cartesian_rotations, find_little_group
from .irreps import LittleGroupAnalysis, analyze_little_group, spgrep_irreps
from .phonon import PhononSymmetryAnalysis


@dataclass(frozen=True)
class PolarizationChannel:
    """One isotypic component of the Cartesian polar-vector representation."""

    irrep: str  # local to SelectionRule.dipole.reference
    projector: np.ndarray  # Cartesian, possibly complex for circular polarization
    multiplicity: int  # independent invariants including all copies of this irrep


@dataclass(frozen=True)
class SelectionRule:
    """A spatial test for a complete multiplet, independent of coupling strength."""

    multiplicity: int
    momentum_allowed: bool
    common_group: LittleGroup | None  # H with the ordinary (Gamma) product law
    phonon: PhononSymmetryAnalysis | None
    process: str | None  # phonon absorption or emission
    light: str | None = None
    dipole: LittleGroupAnalysis | None = None
    polarizations: tuple[PolarizationChannel, ...] = ()
    product_characters: np.ndarray | None = None  # in H order, mean = multiplicity

    @property
    def allowed(self):
        return self.multiplicity > 0

    @property
    def allowed_projector(self):
        """Project a light polarization onto the symmetry-allowed Cartesian space."""
        if self.light is None:
            raise ValueError("phonon scattering has no light polarization")
        return sum((p.projector for p in self.polarizations if p.multiplicity),
                   start=np.zeros((3, 3), complex))


def dipole_representation(lattice, group, *, atol=1e-5):
    """Decompose the electric dipole on the supplied spatial operations.

    The dipole carries zero momentum even when the supplied little group
    belongs to a zone-boundary phonon. Its Cartesian matrices are A.T W A^-T.
    """
    if group.time_reversals is not None:
        raise NotImplementedError("dipole analysis requires unitary spatial operations")
    rotations = cartesian_rotations(lattice, group, atol=atol)
    reference = spgrep_irreps(group.rotations, group.translations, np.zeros(3), atol=group.atol)
    analysis = analyze_little_group(np.eye(3), rotations, reference, atol=atol)
    if not analysis.match.valid:
        raise ValueError("polar-vector characters do not admit an integer decomposition")
    return analysis


def _check_cells(first, second, symprec):
    if first is None or second is None:
        raise ValueError("selection rules require a primitive cell for each subspace")
    if (not np.allclose(first.lattice_angstrom, second.lattice_angstrom, atol=symprec, rtol=0)
            or sorted(first.species) != sorted(second.species)):
        raise ValueError("subspaces require the same primitive cell, origin and species")
    # After sorting by species, match equivalent sites within each species.
    a, b = np.argsort(first.species), np.argsort(second.species)
    match_periodic_sites(np.asarray(first.fractional_positions)[a],
                         np.asarray(second.fractional_positions)[b],
                         first.lattice_angstrom, sorted(first.species), symprec)


def _process_sign(process):
    if process not in ("absorption", "emission"):
        raise ValueError("phonon process must be 'absorption' or 'emission'")
    return 1 if process == "absorption" else -1


def optical_phonon_qpoints(exciton: ExcitonSymmetryAnalysis):
    """Return +Q and -Q in phonopy's convention, omitting reciprocal duplicates."""
    group = exciton.symmetry.reference.group
    q = group.phase_kpoint
    if np.allclose(2*q, np.rint(2*q), atol=group.atol, rtol=0):
        return (q,)
    return q, -q


def _product(states, signs, atol, symprec):
    """Restrict to H and form one ordinary product character.

    Positive signs denote incoming representations. A negative sign uses
    the dual. Compare actual Seitz cosets and restore each representative
    before taking any complex conjugates.
    """
    positive_tolerance(atol)
    positive_tolerance(symprec, "symprec")
    first = states[0].cell
    groups = [state.symmetry.reference.group for state in states]
    for state, group in zip(states, groups):
        if first is None or state.cell is not first:
            _check_cells(first, state.cell, symprec)
        if group.time_reversals is not None:
            raise NotImplementedError("selection rules require unitary spatial operations")
        if not state.symmetry.match.valid:
            raise ValueError("selection rules require checked subspace representations")
    k_atol = max(g.atol for g in groups)
    delta = sum(sign * g.phase_kpoint for sign, g in zip(signs, groups))
    if not np.allclose(delta, np.rint(delta), atol=k_atol, rtol=0):
        return None, None

    indices = [{tuple(w.flat): i for i, w in enumerate(g.rotations)} for g in groups]
    common = [w for w in indices[0] if all(w in lookup for lookup in indices[1:])]
    rows = [[lookup[w] for w in common] for lookup in indices]
    w, t = groups[0].rotations[rows[0]], groups[0].translations[rows[0]]
    h = find_little_group(w, t, np.zeros(3), atol=k_atol)
    product = np.ones(h.order, dtype=complex)
    reference_phase = None
    for state, g, row, sign in zip(states, groups, rows, signs):
        shift = t - g.translations[row]
        if not np.allclose(shift, np.rint(shift), atol=k_atol, rtol=0):
            raise ValueError("incompatible Seitz representatives, check the primitive-cell origin")
        chi = state.symmetry.characters[row] * np.exp(-2j * np.pi * (np.rint(shift) @ g.phase_kpoint))
        if isinstance(state, ExcitonSymmetryAnalysis):
            if state.scope == "total_state":
                phase = _check_reference_characters(state.reference_characters, g, atol)[row]
                if reference_phase is not None and not np.allclose(phase, reference_phase, atol=atol, rtol=0):
                    raise ValueError("different reference determinants on the common group")
                reference_phase = phase
                chi /= phase
            elif state.scope != "excitation_operator":
                raise ValueError("unknown exciton representation scope")
        product *= chi if sign == 1 else chi.conj()
    return h, product


def _integer(value, atol):
    count = round(float(value.real))
    if count < 0 or abs(value - count) > atol:
        raise ValueError(f"nonintegral invariant multiplicity ({value}), check symmetry inputs")
    return count


def analyze_phonon_scattering(initial: ExcitonSymmetryAnalysis, final: ExcitonSymmetryAnalysis,
                              phonon: PhononSymmetryAnalysis, *, process="absorption",
                              atol=1e-5, symprec=1e-6):
    """Count invariants at Q_final = Q_initial +/- q, modulo reciprocal vectors.

    Absorption uses the supplied mode at +q. Emission uses its conjugate.
    The excitons must share a reference. Spin and energy conservation are
    separate tests.
    """
    if not all(isinstance(x, ExcitonSymmetryAnalysis) for x in (initial, final)):
        raise TypeError("supply two projected exciton subspaces")
    if not isinstance(phonon, PhononSymmetryAnalysis):
        raise TypeError("supply a projected phonon subspace")
    sign = _process_sign(process)
    h, product = _product((initial, final, phonon), (1, -1, sign), atol, symprec)
    count = 0 if h is None else _integer(product.mean(), atol)
    return SelectionRule(count, h is not None, h, phonon, process, product_characters=product)


def analyze_optical_transition(exciton: ExcitonSymmetryAnalysis, *,
                               phonon: PhononSymmetryAnalysis | None = None, process=None,
                               light="emission", atol=1e-5, symprec=1e-6):
    """Test reference <-> exciton in the electric-dipole limit.

    Omit both phonon and process for a direct transition. For luminescence
    Q = q for phonon emission and Q = -q for absorption. The signs reverse
    for light absorption. Projectors act on the physical photon polarization.
    """
    return _optical_rule(exciton, phonon, process, light, atol, symprec, {})


def _optical_rule(exciton, phonon, process, light, atol, symprec, dipoles):
    if not isinstance(exciton, ExcitonSymmetryAnalysis):
        raise TypeError("supply a projected exciton subspace")
    if light not in ("emission", "absorption"):
        raise ValueError("light must be 'emission' or 'absorption'")
    if phonon is None:
        if process is not None:
            raise ValueError("a phonon process requires a phonon subspace")
        states, signs = (exciton,), (1,)
    else:
        if not isinstance(phonon, PhononSymmetryAnalysis):
            raise TypeError("supply a projected phonon subspace")
        # Write the inverse of photon absorption as photon emission. This
        # conjugates the entire invariant, including the phonon factor.
        sign = _process_sign(process) * (1 if light == "emission" else -1)
        states, signs = (exciton, phonon), (1, sign)
    h, product = _product(states, signs, atol, symprec)
    if h is None:
        return SelectionRule(0, False, None, phonon, process, light)

    # All modes in a scan use the same exciton cell and Seitz representatives.
    # Generate the zero-momentum table only once per ordered subgroup.
    key = h.rotations.tobytes()
    if key not in dipoles:
        dipoles[key] = dipole_representation(exciton.cell.lattice_angstrom, h, atol=atol)
    dipole = dipoles[key]
    rotations = np.array([rep.matrix for rep in dipole.representations])
    identity = _identity_index(h)
    table = dipole.reference.characters
    channels = []
    for name, copies in dipole.match.multiplicities.items():
        chi = table[name]
        dim = _integer(chi[identity], atol)
        projector = dim * np.einsum("g,gij->ij", chi.conj(), rotations) / h.order
        count = copies * _integer(np.vdot(chi, product) / h.order, atol)
        channels.append(PolarizationChannel(name, projector, count))
    characters = dipole.characters.conj() * product
    total = _integer(characters.mean(), atol)
    if total != sum(channel.multiplicity for channel in channels):
        raise ValueError("polarization counts disagree with the full dipole product")
    return SelectionRule(total, True, h, phonon, process, light=light, dipole=dipole,
                         polarizations=tuple(channels), product_characters=characters)


def phonon_assisted_transitions(exciton, phonons, *, light="emission", atol=1e-5, symprec=1e-6):
    """Enumerate allowed absorption and emission channels in the supplied mode groups."""
    phonons = tuple(phonons)
    if not phonons:
        raise ValueError("supply at least one projected phonon subspace")
    dipoles = {}
    allowed = []
    for phonon in phonons:
        for process in ("emission", "absorption"):
            rule = _optical_rule(exciton, phonon, process, light, atol, symprec, dipoles)
            if rule.allowed:
                allowed.append(rule)
    return tuple(allowed)
