"""Checks against Cartesian p orbitals and explicit Bloch sums."""

import importlib.util
import unittest

import numpy as np
from numpy.testing import assert_allclose

from stateid.models import (
    AOLabel,
    BasisConvention,
    LRData,
    OrbitalData,
    Structure,
    TDAData,
)
from stateid.realspace import RealSpaceMatrix
from stateid.symmetry import (
    analyze_little_group,
    build_bloch_ao_operation,
    build_gamma_ao_operation,
    complex_to_real_basis,
    labels_from_character_table,
    project_representation,
    spgrep_irreps,
)
from stateid.workflows import analyze_exciton, analyze_orbitals

HAS_SYMMETRY = all(importlib.util.find_spec(p) for p in ("spgrep", "spglib"))


class BasisConventionTests(unittest.TestCase):
    def test_invalid_conventions(self):
        for key, value in (("bloch_phase", 0), ("bloch_phase", True), ("bloch_ratom", 2),
                           ("bloch_ratom", .5), ("coeff_m_negative", "1_1"), ("coeff_m_positive", None)):
            with self.subTest(key=key, value=value), self.assertRaisesRegex(ValueError, key):
                BasisConvention(**{key: value})

    def test_mirror_in_different_real_p_bases(self):
        # For m = -1, 0, 1 the reference polynomials are -y, z, -x.
        # The mirror x <-> y leaves x+y invariant in every convention.
        labels = [AOLabel(0, "X", 1, 1, m) for m in (-1, 0, 1)]
        mirror = np.eye(3)[[1, 0, 2]]
        for neg, y in (("M_1", -1), ("1_M", 1)):
            for pos, x in (("1_M", -1), ("M_1", 1)):
                basis = BasisConvention(coeff_m_negative=neg, coeff_m_positive=pos)
                op = build_gamma_ao_operation([[0, 0, 0]], np.eye(3), ["X"], labels,
                                              mirror, basis_convention=basis)
                cart = np.eye(3)[:, [1, 2, 0]] * [y, 1, x]
                assert_allclose(op.matrix, cart.T @ mirror @ cart, atol=1e-14)
                c = np.array([[y], [0], [x]]) / np.sqrt(2)
                rep = project_representation(c, op.matrix, operator_kind="coefficient")
                self.assertAlmostEqual(rep.character, 1)
                # Only odd m change sign. Internal order is 0, +1, -1, +2, -2.
                assert_allclose(complex_to_real_basis(2, basis_convention=basis),
                                complex_to_real_basis(2) * [1, -x, -y, 1, 1])

    def test_fourier_sum_with_distinct_ao_centers(self):
        centers = np.array([[.1, 0, 0], [.4, 0, 0]])
        matrix = RealSpaceMatrix(np.array([[1, 0, 0], [-1, 0, 0]]),
                                 [[0, 2, 0, 0], [0, 0, 2, 0]], 2)
        k = np.array([[.23, 0, 0], [1.23, 0, 0]])
        for sign in (-1, 1):
            for a in (-1, 0, 1):
                basis = BasisConvention(sign, a)
                result = matrix.to_k(k, basis_convention=basis, ao_centers=centers)
                expected = 2 * np.exp(2j * np.pi * sign * k[:, 0] * (1 + a * .3))
                assert_allclose(result[:, 0, 1], expected, atol=1e-14)
                assert_allclose(result[:, 1, 0], expected.conj(), atol=1e-14)
        with self.assertRaisesRegex(ValueError, "ao_centers"):
            matrix.to_k(k[0], basis_convention=BasisConvention(bloch_ratom=1))

    @unittest.skipUnless(HAS_SYMMETRY, "optional symmetry dependencies")
    def test_glide_negative_exponent_and_table_phases(self):
        # Glide squared is a translation along x, with character +i at kx=1/4.
        w = np.array([np.eye(3), np.diag([1, -1, 1])], int)
        t = np.array([[0, 0, 0], [.5, 0, 0]])
        k = np.array([.25, 0, 0])
        ref = spgrep_irreps(w, t, k, bloch_phase=-1)
        self.assertAlmostEqual(ref.group.factor_system[1, 1], 1j)
        labels = [AOLabel(i, "X", 0, 1, 0) for i in range(2)]
        basis = BasisConvention(-1, 1)
        ops = [build_bloch_ao_operation([[0, .2, 0], [.5, -.2, 0]], np.eye(3),
               ["X", "X"], labels, r, k, translation_fractional=v, basis_convention=basis)
               for r, v in zip(w, t)]
        phase = np.exp(.25j * np.pi)
        assert_allclose(ops[1].matrix, phase * np.eye(2)[::-1], atol=1e-14)
        result = analyze_little_group(np.ones((2, 1)), ops, ref)
        assert_allclose(result.characters, [1, phase], atol=1e-13)
        names = labels_from_character_table(
            ref, rotations=w, translations=t + [1, 0, 0], kpoint=-k,
            characters={"even": [1j, 1j * phase], "odd": [1j, -1j * phase]}, source="glide")
        self.assertEqual(names.labels[result.match.irrep], "even")
        with self.assertRaisesRegex(ValueError, "modulo G"):
            ops[1].matrix_at([0, 0, 0])

    @unittest.skipUnless(HAS_SYMMETRY, "optional symmetry dependencies")
    def test_zone_boundary_orbitals_and_exciton(self):
        # Inversion exchanges the two sites and returns both by -a.
        # In cell gauge the coefficient map at kx=1/2 is minus the swap.
        cell = Structure(np.array([[3., 0, 0], [.4, 4., 0], [.3, .7, 5.]]),
                         np.array([[.125, 0, 0], [.875, 0, 0]]), ("X", "X"))
        labels = tuple(AOLabel(i, "X", 0, 1, 0) for i in range(2))
        k = np.array([.5, 0, 0])
        lr = LRData(np.ones((1, 1)), None, np.ones(1), np.array([[0, 0, 0, 0, 1]]), "TDA")
        for sign, a in ((1, 0), (1, 1), (-1, 1), (1, -1)):
            basis = BasisConvention(sign, a)
            d = np.exp(-2j * np.pi * sign * a * (cell.fractional_positions @ k))
            c = d[:, None] * np.array([[1, 1], [-1, 1]]) / np.sqrt(2)
            h = (c * [-1, 1]) @ c.conj().T
            orbitals = OrbitalData(c, np.array([-1., 1.]), None, np.array([1, 2]),
                                   basis_convention=basis)
            report = analyze_orbitals(orbitals, cell=cell, ao_labels=labels, kpoint_fractional=k,
                                      overlap=np.eye(2), hamiltonian_ry=h, bands=[[1], [2]])
            for space, parity in zip(report["subspaces"], (1, -1)):
                index, = space["inversion_operation_indices"]
                self.assertAlmostEqual(space["operations"][index]["character_real"], parity)
            tda = TDAData(lr, "singlet", k[None], np.ones(1), ((c,),), np.eye(2)[None],
                          (1,), {0: (range(1), range(1, 2))}, cell, labels, basis_convention=basis)
            root, = analyze_exciton(tda, roots=[[1]], scope="total_state")["subspaces"]
            inversion = next(op for op in root["operations"]
                             if np.array_equal(op["rotation_fractional"], -np.eye(3)))
            assert_allclose(inversion["character"], [-1, 0], atol=1e-13)
