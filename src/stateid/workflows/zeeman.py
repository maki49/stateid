"""Fixed-kernel Zeeman response of scalar, spin-conserving TDA excitons."""

import numpy as np

from stateid._validation import positive_tolerance
from stateid.magnetism import ExcitonZeeman, band_moments, circular_strengths
from stateid.qgt.overlaps import MomentumMesh
from stateid.symmetry.groups import real_array
from ._tda import prepare_tda, selected_roots, transition_blocks


def _project_moments(frame, x, energies, velocity, band_atol_ha):
    """Accumulate the electron and hole terms at their respective physical k."""
    blocks = transition_blocks(frame, x)
    hole_for_electron = np.argsort(frame.electron_k_indices)
    vertical = np.allclose(frame.q_fractional, np.rint(frame.q_fractional), atol=1e-7, rtol=0)
    optical = vertical and frame.channel != "triplet"
    nroot = x.shape[1]
    moment = np.zeros((3, nroot, nroot), complex)
    electric = np.zeros((3, nroot), complex) if optical else None
    magnetic = np.zeros((3, nroot), complex) if optical else None
    weights = frame.weights / frame.weights.sum()
    spin_factor = np.sqrt(2.) if frame.channel == "singlet" else 1.

    for (spin, k), (occ, _, x_hole) in blocks.items():
        # At finite q the virtual bands at k occur in the block starting at k-q.
        _, virt, x_electron = blocks[spin, hole_for_electron[k]]
        e = energies[spin, k]
        count = frame.occupied_count(spin, k)
        if e[count:].min() - e[:count].max() <= band_atol_ha:
            raise ValueError("occupied and empty KS bands must be separated at each k")
        bands = band_moments(e, velocity[spin, k], bands=[*occ, *virt], band_atol_ha=band_atol_ha)
        static = bands.magnetic_mu_b * bands.same_energy
        nocc = len(occ)
        moment += np.einsum("iar,dab,ibs->drs", x_electron.conj(), static[:, nocc:, nocc:],
                            x_electron, optimize=True)
        # The dual representation on the hole leg gives the transpose m_ji.
        moment -= np.einsum("iar,dji,jas->drs", x_hole.conj(), static[:, :nocc, :nocc],
                            x_hole, optimize=True)
        if optical:
            amplitude = spin_factor * np.sqrt(weights[k]) * x_hole
            electric += np.einsum("dia,iar->dr", bands.electric_ea0[:, :nocc, nocc:], amplitude)
            magnetic += np.einsum("dia,iar->dr", bands.magnetic_mu_b[:, :nocc, nocc:], amplitude)
    return moment, electric, magnetic


def _signed_g(slopes, strengths, atol, brightness_atol):
    if len(slopes) != 2 or strengths is None:
        return None
    total = strengths.sum(axis=1)
    if np.any(total <= brightness_atol):
        return None
    plus = strengths[:, 0] / total
    if plus[0] >= 1 - atol and plus[1] <= atol:
        return float(slopes[0] - slopes[1])
    if plus[1] >= 1 - atol and plus[0] <= atol:
        return float(slopes[1] - slopes[0])
    return None


def analyze_exciton_zeeman(frame, energies_ha, velocity_au, *, roots, direction=(0., 0., 1.),
                           band_atol_ha=1e-8, root_atol_ev=1e-7, atol=1e-5, brightness_atol=1e-10):
    """Orbital Zeeman slopes of one isolated TDA root or complete degenerate multiplet.

    Supply KS energies (spin, k, band) in Hartree and velocities
    (spin, k, xyz, bra band, ket band) in atomic units in the TDAData gauge.
    Roots are one-based. direction is Cartesian. For q=0, g_factor is signed
    by opposite pure E1 helicities, with brightness_atol in (e a0)².
    """
    positive_tolerance(root_atol_ev, "root_atol_ev")
    positive_tolerance(band_atol_ha, "band_atol_ha")
    positive_tolerance(brightness_atol, "brightness_atol")
    axis = real_array(direction, (3,), "direction")
    length = np.linalg.norm(axis)
    if not np.isfinite(length) or length == 0:
        raise ValueError("direction must be nonzero with a finite norm")
    axis /= length
    frame, _ = prepare_tda(frame, atol)
    if atol >= 0.5:
        raise ValueError("atol must be less than 0.5 to distinguish opposite helicities")
    x = selected_roots(frame, roots, atol, root_atol_ev)
    if np.ptp(frame.data.energies_ev[np.asarray(roots, int) - 1]) > root_atol_ev:
        raise ValueError("select one root or one degenerate zero-field multiplet")

    nk = len(frame.weights)
    if nk > 1 and not frame.unreduced:
        raise ValueError("multi-k Zeeman projection requires an unreduced mesh")
    MomentumMesh(frame.kpoints_fractional)
    if not np.allclose(frame.weights, frame.weights[frame.electron_k_indices], atol=1e-10, rtol=0):
        raise ValueError("paired electron and hole weights must agree")
    nb = frame.orbital_coefficients[0][0].shape[1]
    if any(c.shape[1] != nb for row in frame.orbital_coefficients for c in row):
        raise ValueError("require a common KS band count for the velocity matrices")
    shape = (len(frame.windows), nk)
    energies = real_array(energies_ha, (*shape, nb), "energies_ha")
    velocity = np.asarray(velocity_au)
    if velocity.shape != (*shape, 3, nb, nb):
        raise ValueError("velocity_au must have shape (nspin, nk, 3, nband, nband)")

    moment, electric, magnetic = _project_moments(frame, x, energies, velocity, band_atol_ha)
    if not np.allclose(moment, moment.conj().swapaxes(1, 2), atol=atol, rtol=0):
        raise ValueError("projected magnetic moment is not Hermitian")
    moment = (moment + moment.conj().swapaxes(1, 2)) / 2
    zeeman = -np.einsum("d,drs->rs", axis, moment)
    slopes, rotation = np.linalg.eigh(zeeman)
    strengths = None
    if electric is not None and np.all(np.diff(slopes) > atol):
        strengths = circular_strengths(electric @ rotation, axis)
    signed = _signed_g(slopes, strengths, atol, brightness_atol)
    return ExcitonZeeman(moment, slopes, rotation, electric, magnetic, strengths, signed)
