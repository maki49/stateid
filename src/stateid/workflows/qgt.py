"""Exciton QGT workflows on a common scalar KS reference."""

import numpy as np

from stateid.qgt import BandLinks, exciton_overlap, finite_difference_qgt
from stateid.qgt.analytic import response_qgt
from stateid.qgt.overlaps import MomentumMesh, TransitionBlock
from ._tda import prepare_tda, require_converged


def _selected_roots(frame, roots, atol, gap_atol_ev):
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


def _common_reference(center, frame, mesh, atol):
    if (frame.channel != center.channel or frame.step != center.step
            or frame.basis_convention != center.basis_convention
            or len(mesh.points) != len(center.weights)
            or frame.metadata.get("kernel") != center.metadata.get("kernel")):
        raise ValueError("sectors must use the same KS reference and TDA channel")
    if (center.cell is None) != (frame.cell is None):
        raise ValueError("inconsistent cell metadata between sectors")
    if center.cell is not None and (center.cell.species != frame.cell.species
            or not np.allclose(center.cell.lattice_angstrom, frame.cell.lattice_angstrom, atol=atol, rtol=0)
            or not np.allclose(center.cell.fractional_positions, frame.cell.fractional_positions,
                               atol=atol, rtol=0)):
        raise ValueError("sectors use different structures")
    for k, point in enumerate(center.kpoints_fractional):
        j, _ = mesh.locate(point)
        if not np.allclose(center.overlaps[k], frame.overlaps[j], atol=atol, rtol=0):
            raise ValueError("different AO metrics between momentum sectors")
        for a, b in zip(center.orbital_coefficients, frame.orbital_coefficients):
            if a[k].shape != b[j].shape or not np.allclose(a[k], b[j], atol=atol, rtol=0):
                raise ValueError("sector KS coefficients use different band gauges")


def _sector_blocks(frame, q, relative, eta, mesh, amplitudes):
    # prepare_tda puts the transition rows in spin, hole k, occupied, virtual order.
    chunks = {}
    offset = 0
    for spin in frame.windows:
        for k in range(len(frame.weights)):
            occ, virt = frame.transition_window(spin, k)
            end = offset + len(occ) * len(virt)
            chunks[spin, k] = (occ, virt, amplitudes[offset:end].reshape(len(occ), len(virt), -1))
            offset = end
    blocks, weights = [], []
    for point in relative:
        hole = point - (1 - eta) * q
        electron = point + eta * q
        k, _ = mesh.locate(hole)
        paired, _ = mesh.locate(electron)
        if paired != frame.electron_k_indices[k]:
            raise ValueError("unfolded edge disagrees with the electron/hole pairing")
        weights.append(frame.weights[k])
        for spin in frame.windows:
            occ, virt, x = chunks[spin, k]
            blocks.append(TransitionBlock(spin, hole, electron, occ, virt, x))
    return blocks, weights


def analyze_exciton_qgt(center, neighbors, *, steps_fractional, band_links, roots=(1,),
                        eta=1., coordinates="fractional", atol=1e-5, gap_atol_ev=1e-7):
    """Finite-difference QGT of selected TDAData roots at center.

    neighbors[i] = (minus_frame, plus_frame) at center ± steps_fractional[i]
    modulo G. band_links is a read_mmn result or one per spin in alpha/beta order.
    Directions are the normalized step vectors in the selected coordinates;
    Cartesian derivatives use inverse Angstrom and give a tensor in Angstrom².
    Each frame and its .mmn must share the same KS gauge and band labels.
    """
    steps = np.asarray(steps_fractional)
    if (steps.shape != (len(neighbors), 3) or not 1 <= len(steps) <= 3
            or steps.dtype.kind not in "fiu" or not np.isfinite(steps).all()
            or np.linalg.matrix_rank(steps) != len(steps)):
        raise ValueError("supply one independent fractional 3-vector for each minus/plus pair")
    if not np.isfinite(eta) or not 0 <= eta <= 1 or not np.isfinite(gap_atol_ev) or gap_atol_ev < 0:
        raise ValueError("eta must be in [0,1] and gap_atol_ev finite and nonnegative")
    center, _ = prepare_tda(center, atol)
    q0 = center.q_fractional
    relative = center.kpoints_fractional + (1 - eta) * q0
    links = (band_links,) if isinstance(band_links, BandLinks) else tuple(band_links)
    if len(links) != len(center.windows) or not all(isinstance(link, BandLinks) for link in links):
        raise ValueError("supply one BandLinks per scalar spin channel")
    if coordinates == "cartesian" and center.cell is not None:
        physical_steps = steps @ (2 * np.pi * np.linalg.inv(center.cell.lattice_angstrom).T)
    elif coordinates == "fractional":
        physical_steps = steps
    else:
        raise ValueError("coordinates must be fractional, or cartesian with a cell in Angstrom")
    mesh = MomentumMesh(center.kpoints_fractional)
    selected = _selected_roots(center, roots, atol, gap_atol_ev)
    central, weights = _sector_blocks(center, q0, relative, eta, mesh, selected)
    sectors = {0: central}
    for i, (step, pair) in enumerate(zip(steps, neighbors), 1):
        if len(pair) != 2:
            raise ValueError("each axis needs a minus and a plus TDAData sector")
        for sign, frame in zip((-1, 1), pair):
            frame, _ = prepare_tda(frame, atol)
            unfolded = q0 + sign * step
            delta = unfolded - frame.q_fractional
            if not np.allclose(delta, np.rint(delta), atol=1e-7, rtol=0):
                raise ValueError("neighbor q does not match the specified central-difference step")
            mesh = MomentumMesh(frame.kpoints_fractional)
            _common_reference(center, frame, mesh, atol)
            selected = _selected_roots(frame, roots, atol, gap_atol_ev)
            blocks, block_weights = _sector_blocks(frame, unfolded, relative, eta, mesh, selected)
            if not np.allclose(block_weights, weights, rtol=0, atol=1e-10):
                raise ValueError("relative k weights differ between sectors")
            sectors[sign*i] = blocks

    def overlap(a, b):
        return exciton_overlap(sectors[a], sectors[b], links)

    return finite_difference_qgt(overlap, np.linalg.norm(physical_steps, axis=1), atol=atol)


def analyze_analytic_exciton_qgt(hamiltonian, derivative, blocks, *, roots=(1,), eta=1.,
                                 eigenpairs=None, solver="sum", covariant=False, atol=1e-7,
                                 gap_atol=1e-8):
    """Single-sector QGT from A, its derivative, and the matching product windows.

    Derivative directions/units must agree with the band responses. Supply
    ordinary ∂A by default, or explicitly mark D A as covariant. The
    eigensystem may be supplied in the solver's original gauge; roots are
    one-based positions in it. Otherwise diagonalize the supplied Hermitian A.
    """
    indices = np.asarray(roots)
    if indices.dtype.kind not in "iu" or indices.ndim != 1 or np.any(indices < 1):
        raise ValueError("roots must be positive one-based indices")
    if eigenpairs is None:
        a = np.asarray(hamiltonian)
        if a.ndim != 2 or a.shape[0] != a.shape[1] or not np.isfinite(a).all():
            raise ValueError("expected a finite square TDA Hamiltonian")
        eigenpairs = np.linalg.eigh(a)
    return response_qgt(hamiltonian, derivative, blocks, *eigenpairs, indices.astype(int) - 1,
                        eta=eta, solver=solver, covariant=covariant, atol=atol, gap_atol=gap_atol)
