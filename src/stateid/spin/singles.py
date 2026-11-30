"""Spin expectation values for collinear determinant singles (TDA)."""

from dataclasses import dataclass

import numpy as np

from stateid._validation import matrix, metric, positive_tolerance


@dataclass(frozen=True)
class TdaSpinAnalysis:
    """One root's spin expectation value and decomposition, in units of hbar².

    alpha_weight and beta_weight are probabilities after dividing by norm,
    the squared input norm. interference is the signed contribution to s2
    from the coherent alpha/beta exchange term, on the same normalization.
    """

    s2: float
    reference_s2: float
    ms: float
    norm: float
    alpha_weight: float
    beta_weight: float
    interference: float


def _norm_squared(array):
    return float(np.vdot(array, array).real)


def _spin_contributions(cross_overlap, x_alpha, x_beta, *, atol, validate_overlap):
    """Return exchange contractions and unnormalized sector norms at one k."""
    x_alpha = matrix(x_alpha, "alpha singles amplitudes")
    x_beta = matrix(x_beta, "beta singles amplitudes")
    overlap = matrix(cross_overlap, "cross-spin overlap")
    nalpha, nvirt_alpha = x_alpha.shape
    nbeta, nvirt_beta = x_beta.shape
    if overlap.shape != (nalpha + nvirt_alpha, nbeta + nvirt_beta):
        raise ValueError("cross-spin overlap dimensions must match occupied+virtual amplitudes")
    if validate_overlap and overlap.size and np.linalg.svd(overlap, compute_uv=False)[0] > 1 + atol:
        raise ValueError("cross-spin overlap is not a contraction between orthonormal orbital sets")

    occupied_occupied = overlap[:nalpha, :nbeta]
    occupied_virtual = overlap[:nalpha, nbeta:]
    virtual_occupied = overlap[nalpha:, :nbeta]
    virtual_virtual = overlap[nalpha:, nbeta:]
    reference_exchange = _norm_squared(occupied_occupied)
    alpha_norm, beta_norm = _norm_squared(x_alpha), _norm_squared(x_beta)
    occupied_loss = virtual_gain = cross = 0.0
    if alpha_norm:
        occupied_loss += _norm_squared(x_alpha.T @ occupied_occupied)
        virtual_gain += _norm_squared(x_alpha.conj() @ virtual_occupied)
    if beta_norm:
        occupied_loss += _norm_squared(x_beta.T @ occupied_occupied.conj().T)
        virtual_gain += _norm_squared(x_beta.conj() @ occupied_virtual.conj().T)
    if alpha_norm and beta_norm:
        cross = float(2 * np.vdot(occupied_occupied, x_alpha.conj() @ virtual_virtual @ x_beta.T).real)
    return nalpha, nbeta, reference_exchange, alpha_norm, beta_norm, occupied_loss, virtual_gain, cross


def _analyze(blocks, *, atol, validate_overlap):
    nalpha = nbeta = 0
    reference_exchange = alpha_norm = beta_norm = occupied_loss = virtual_gain = cross = 0.0
    for overlap, x_alpha, x_beta in blocks:
        na, nb, ref, an, bn, loss, gain, coherence = _spin_contributions(
            overlap, x_alpha, x_beta, atol=atol, validate_overlap=validate_overlap,
        )
        nalpha += na
        nbeta += nb
        reference_exchange += ref
        alpha_norm += an
        beta_norm += bn
        occupied_loss += loss
        virtual_gain += gain
        cross += coherence
    norm = alpha_norm + beta_norm
    if not np.isfinite(norm) or norm <= 0:
        raise ValueError("TDA singles root must have finite positive squared norm")
    ms = (nalpha - nbeta) / 2
    reference_s2 = ms**2 + (nalpha + nbeta) / 2 - reference_exchange
    interference = -cross / norm
    s2 = reference_s2 + (occupied_loss - virtual_gain) / norm + interference
    return TdaSpinAnalysis(s2, reference_s2, ms, norm,
                           alpha_norm / norm, beta_norm / norm, interference)


def tda_singles_s2_from_overlap(cross_overlap, amplitudes_alpha, amplitudes_beta, *, atol=1e-8):
    """Evaluate spin of one coherent spin-conserving α/β singles root.

    Rows and columns of cross_overlap are respectively (all α occupied,
    selected α virtual) and (all β occupied, selected β virtual), from
    individually orthonormal scalar orbitals. It contains the complex
    inner products Cα† S Cβ. Each amplitude matrix has occupied rows and
    virtual columns, with coefficient X[i,a] multiplying a_a† a_i |Φ>.
    Embed truncated occupied windows by adding zero rows. Virtual spaces
    may differ in size and need only contain the excited orbitals.
    """
    atol = positive_tolerance(atol)
    return _analyze([(cross_overlap, amplitudes_alpha, amplitudes_beta)],
                    atol=atol, validate_overlap=True)


def tda_singles_s2_multik(cross_overlaps, amplitudes_alpha, amplitudes_beta, *, atol=1e-8):
    """Stream the same-k blocks of a q=0 singles root over a complete mesh.

    Supply sequences of overlap and amplitude matrices as for
    tda_singles_s2_from_overlap, in the same k order. Distinct k orbital sets
    are orthogonal; orbitals carry one electron each when occupied. The
    arrays describe a Born-von Karman determinant and an ordinary Euclidean
    TDA vector in its singles basis, without integration weights. Reduced
    meshes, fractional occupations and ensemble interpretations require an
    independent mapping and are outside this contract. Zero-norm local
    amplitude blocks are allowed and their occupied orbitals still enter
    the common reference. No dense global pair or orbital matrix is formed.
    """
    atol = positive_tolerance(atol)
    if len(cross_overlaps) == 0 or len(cross_overlaps) != len(amplitudes_alpha) or len(cross_overlaps) != len(amplitudes_beta):
        raise ValueError("supply one overlap and one amplitude block per spin for every k point")
    return _analyze(zip(cross_overlaps, amplitudes_alpha, amplitudes_beta),
                    atol=atol, validate_overlap=True)


def tda_singles_s2(occupied_alpha, occupied_beta, virtual_alpha, virtual_beta,
                   amplitudes_alpha, amplitudes_beta, overlap=None, *, atol=1e-8):
    """Compute one TDA singles spin expectation from spatial AO coefficients.

    Include ALL occupied columns of both spin channels and the virtual
    columns used by the excitation. All columns within one spin channel
    must be S-orthonormal. See tda_singles_s2_from_overlap for the amplitude
    ordering and determinant phase convention. This diagnoses a specified
    singles pseudo-wavefunction, with no construction of the dense S²_ph.
    """
    atol = positive_tolerance(atol)
    ca_occ = matrix(occupied_alpha, "occupied_alpha")
    cb_occ = matrix(occupied_beta, "occupied_beta")
    ca_virt = matrix(virtual_alpha, "virtual_alpha")
    cb_virt = matrix(virtual_beta, "virtual_beta")
    if len({c.shape[0] for c in (ca_occ, cb_occ, ca_virt, cb_virt)}) != 1:
        raise ValueError("all spin orbitals must use the same AO basis")
    x_alpha = matrix(amplitudes_alpha, "alpha singles amplitudes")
    x_beta = matrix(amplitudes_beta, "beta singles amplitudes")
    if x_alpha.shape != (ca_occ.shape[1], ca_virt.shape[1]) or x_beta.shape != (cb_occ.shape[1], cb_virt.shape[1]):
        raise ValueError("amplitude dimensions must match occupied and virtual orbital counts")
    s = metric(overlap, ca_occ.shape[0])
    ca = np.column_stack((ca_occ, ca_virt))
    cb = np.column_stack((cb_occ, cb_virt))
    for c in (ca, cb):
        if not np.allclose(c.conj().T @ s @ c, np.eye(c.shape[1]), atol=atol, rtol=0):
            raise ValueError("occupied and virtual orbitals must be S-orthonormal within each spin")
    return _analyze([(ca.conj().T @ s @ cb, x_alpha, x_beta)], atol=atol, validate_overlap=False)
