"""Compare the matrix-free singles formula to explicit Fock-space S+/S- action."""

from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import block_diag

from stateid.spin import (
    determinant_s2, tda_singles_s2, tda_singles_s2_from_overlap, tda_singles_s2_multik,
)


def fermion(state, index, create):
    """Exact bit-string creation/annihilation with Jordan-Wigner signs."""
    mask = 1 << index
    result = np.zeros_like(state)
    for bits, coefficient in enumerate(state):
        if bool(bits & mask) == create:
            continue
        sign = (-1) ** ((bits & (mask - 1)).bit_count())
        result[bits ^ mask] = sign * coefficient
    return result


def orbital_operator(state, orbital, spin, create):
    coefficients = orbital if create else orbital.conj()
    return sum(value * fermion(state, spin * len(orbital) + p, create)
               for p, value in enumerate(coefficients))


def explicit_s2(c_occ, c_virt, singles):
    nspatial = c_occ[0].shape[0]
    reference = np.zeros(2**(2 * nspatial), dtype=complex)
    reference[0] = 1
    for spin in (1, 0):
        for orbital in reversed(c_occ[spin].T):
            reference = orbital_operator(reference, orbital, spin, True)
    root = np.zeros_like(reference)
    for spin, x in enumerate(singles):
        for (i, a), amplitude in np.ndenumerate(x):
            hole = orbital_operator(reference, c_occ[spin][:, i], spin, False)
            root += amplitude * orbital_operator(hole, c_virt[spin][:, a], spin, True)
    ms = (c_occ[0].shape[1] - c_occ[1].shape[1]) / 2
    raise_spin = sum(fermion(fermion(root, i + nspatial, False), i, True) for i in range(nspatial))
    lower_spin = sum(fermion(fermion(root, i, False), i + nspatial, True) for i in range(nspatial))
    norm = np.vdot(root, root).real
    return ms**2 + (np.vdot(raise_spin, raise_spin) + np.vdot(lower_spin, lower_spin)).real / (2 * norm)


def complex_random(rng, shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def complex_unitary(rng, size):
    return np.linalg.qr(complex_random(rng, (size, size)))[0]


class TDASpinTests(TestCase):
    def test_closed_shell_fermionic_phase_in_singlet_and_triplet(self):
        for relative_sign, expected, interference in ((1, 0., -1.), (-1, 2., 1.)):
            with self.subTest(relative_sign=relative_sign):
                result = tda_singles_s2_from_overlap(np.eye(2), [[1]], [[relative_sign]])
                self.assertAlmostEqual(result.s2, expected)
                self.assertAlmostEqual(result.interference, interference)
                self.assertAlmostEqual(result.reference_s2, 0.)
                self.assertAlmostEqual(result.alpha_weight, 0.5)
                self.assertAlmostEqual(result.beta_weight, 0.5)
                self.assertAlmostEqual(result.norm, 2.)
        self.assertAlmostEqual(tda_singles_s2_from_overlap(np.eye(2), [[1]], [[0]]).s2, 1.)

    def test_complex_open_shell_against_explicit_fock_space(self):
        rng = np.random.default_rng(238)
        alpha = complex_unitary(rng, 4)
        beta = complex_unitary(rng, 4)
        c_occ = [alpha[:, :2], beta[:, :1]]
        c_virt = [alpha[:, 2:3], beta[:, 1:3]]
        x = [complex_random(rng, (2, 1)), complex_random(rng, (1, 2))]
        # Express the same physical vectors in a nonorthogonal shared AO basis.
        ao = np.eye(4) + .15 * complex_random(rng, (4, 4))
        s = ao.conj().T @ ao
        occ = [np.linalg.solve(ao, c) for c in c_occ]
        virt = [np.linalg.solve(ao, c) for c in c_virt]
        result = tda_singles_s2(*occ, *virt, *x, s)
        assert_allclose(result.s2, explicit_s2(c_occ, c_virt, x), atol=1e-13)
        assert_allclose(result.reference_s2, determinant_s2(*occ, s), atol=1e-13)
        self.assertEqual(result.ms, .5)

        occ_gauge = [complex_unitary(rng, c.shape[1]) for c in occ]
        virt_gauge = [complex_unitary(rng, c.shape[1]) for c in virt]
        mixed = tda_singles_s2(
            *(c @ u for c, u in zip(occ, occ_gauge)),
            *(c @ u for c, u in zip(virt, virt_gauge)),
            *(uo.T @ singles @ uv.conj() for uo, uv, singles in zip(occ_gauge, virt_gauge, x)), s,
        )
        assert_allclose([mixed.s2, mixed.interference], [result.s2, result.interference], atol=1e-13)

    def test_multik_matches_explicit_direct_sum_including_unexcited_block(self):
        rng = np.random.default_rng(843)
        overlaps = [complex_unitary(rng, 3) for _ in range(3)]
        x_alpha = [complex_random(rng, (2, 1)), np.zeros((2, 1)), complex_random(rng, (2, 1))]
        x_beta = [complex_random(rng, (1, 2)), np.zeros((1, 2)), complex_random(rng, (1, 2))]
        multi = tda_singles_s2_multik(overlaps, x_alpha, x_beta)
        # Reorder the direct sum to group full occupied before selected virtual.
        alpha_order = [0, 1, 3, 4, 6, 7, 2, 5, 8]
        beta_order = [0, 3, 6, 1, 2, 4, 5, 7, 8]
        direct_overlap = block_diag(*overlaps)[np.ix_(alpha_order, beta_order)]
        direct = tda_singles_s2_from_overlap(direct_overlap, block_diag(*x_alpha), block_diag(*x_beta))
        assert_allclose(list(vars(multi).values()), list(vars(direct).values()), atol=1e-13)
        self.assertEqual(multi.ms, 1.5)

    def test_reject_zero_root_invalid_overlap_and_bad_ao_orbital_gauge(self):
        with self.assertRaisesRegex(ValueError, 'positive squared norm'):
            tda_singles_s2_from_overlap(np.eye(2), [[0]], [[0]])
        with self.assertRaisesRegex(ValueError, 'not a contraction'):
            tda_singles_s2_from_overlap(1.01*np.eye(2), [[1]], [[0]])
        with self.assertRaisesRegex(ValueError, 'dimensions'):
            tda_singles_s2_from_overlap(np.eye(1), [[1]], [[0]])
        with self.assertRaisesRegex(ValueError, 'S-orthonormal'):
            tda_singles_s2([[1], [0]], [[1], [0]], [[1], [0]], [[0], [1]], [[1]], [[0]])
