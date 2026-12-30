"""Spatial transition rules, complex phonons and primitive LiF."""

from dataclasses import replace
import importlib.util
import unittest

import numpy as np
from numpy.testing import assert_allclose

from stateid.io import solve_phonopy_modes
from stateid.models import PhononModes, Structure
from stateid.symmetry import (
    ParticleHoleBlock, SewingMatrix, analyze_optical_transition, analyze_phonon_modes,
    analyze_phonon_scattering, analyze_tda_exciton, c3v_labels, dipole_representation,
    optical_phonon_qpoints, phonon_assisted_transitions, spgrep_irreps,
)
from stateid.workflows import project_excitons
from test_bloch import c3v_fractional

HAS_SPGREP = importlib.util.find_spec("spgrep") is not None
HAS_PHONOPY = importlib.util.find_spec("phonopy") is not None


def exciton(cell, reference, characters, phase=None):
    """One Gamma hole, one electron carrying the given scalar representation."""
    def sewing(value):
        return [SewingMatrix(np.array([[value]]), 0., 0.)]

    return analyze_tda_exciton(
        [[1]], [ParticleHoleBlock(0, "alpha", 1, 1)], [[0, 0, 0]],
        [sewing(1) for _ in characters], [sewing(x) for x in characters], reference,
        electron_kpoints=[reference.group.kpoint], reference_characters=phase, cell=cell)


@unittest.skipUnless(HAS_SPGREP, "requires stateid[symmetry]")
class SelectionTests(unittest.TestCase):
    def setUp(self):
        self.cell = Structure(np.array([[1, 0, 0], [-.5, np.sqrt(3)/2, 0], [0, 0, 2]]),
                              np.zeros((1, 3)), ("C",))

    def test_c3v_dipole_and_nontrivial_reference(self):
        w = c3v_fractional()[[2, 4, 5, 3, 0, 1]]
        ref = spgrep_irreps(w, np.zeros((6, 3)), [0, 0, 0])
        dipole = dipole_representation(self.cell.lattice_angstrom, ref.group)
        labels = c3v_labels(dipole.reference).labels
        self.assertEqual({labels[k]: n for k, n in dipole.match.multiplicities.items()},
                         {"A1": 1, "E": 1})
        # Relative A1 with an A2 reference gives total A2. The dipole
        # couples A2 to A2 via z. Ignoring the reference would forbid it.
        phase = np.linalg.det(w)
        total = exciton(self.cell, ref, np.ones(6), phase=phase)
        assert_allclose(total.symmetry.characters, phase)
        light = analyze_optical_transition(total)
        self.assertEqual(light.multiplicity, 1)
        assert_allclose(light.allowed_projector, np.diag([0, 0, 1]), atol=1e-12)
        self.assertFalse(analyze_optical_transition(exciton(self.cell, ref, phase)).allowed)
        with self.assertRaisesRegex(ValueError, "Cartesian metric"):
            dipole_representation(np.eye(3), ref.group)

    def test_complex_c3_distinguishes_phonon_and_photon_duals(self):
        ref = spgrep_irreps(c3v_fractional()[:3], np.zeros((3, 3)), [0, 0, 0])
        circular = np.array([1, 1j, 0])/np.sqrt(2)
        chi = np.exp(-2j*np.pi*np.arange(3)/3)
        scalar = exciton(self.cell, ref, [1, 1, 1])
        chiral = exciton(self.cell, ref, chi)
        mode, = analyze_phonon_modes(
            PhononModes(self.cell, np.zeros(3), circular[:, None], "phonopy"), reference=ref)
        assert_allclose(mode.symmetry.characters, chi, atol=1e-14)
        for process, allowed in (("absorption", True), ("emission", False)):
            self.assertEqual(analyze_phonon_scattering(scalar, chiral, mode,
                                                       process=process).allowed, allowed)
            self.assertEqual(analyze_phonon_scattering(chiral, scalar, mode,
                                                       process=process).allowed, not allowed)
        plus = np.outer(circular, circular.conj())
        assert_allclose(analyze_optical_transition(chiral).allowed_projector, plus, atol=1e-13)
        for light, process, expected in (("emission", "emission", plus.conj()),
                                         ("emission", "absorption", plus),
                                         ("absorption", "absorption", plus.conj()),
                                         ("absorption", "emission", plus)):
            rule = analyze_optical_transition(scalar, phonon=mode, process=process, light=light)
            assert_allclose(rule.allowed_projector, expected, atol=1e-13)

    def test_mirror_selection_and_repeated_vector_irrep(self):
        w = [np.eye(3), np.diag([1, 1, -1])]
        ref = spgrep_irreps(w, np.zeros((2, 3)), [0, 0, 0])
        even = exciton(self.cell, ref, [1, 1])
        modes = PhononModes(self.cell, np.zeros(3), np.eye(3), "cell")
        plane, normal = analyze_phonon_modes(modes, groups=[[1, 2], [3]], reference=ref)
        self.assertEqual(analyze_phonon_scattering(even, even, plane).multiplicity, 2)
        self.assertFalse(analyze_phonon_scattering(even, even, normal).allowed)
        direct = analyze_optical_transition(even)
        self.assertEqual(direct.multiplicity, 2)
        assert_allclose(direct.allowed_projector, np.diag([1, 1, 0]))
        assisted = analyze_optical_transition(even, phonon=normal, process="emission")
        assert_allclose(assisted.allowed_projector, np.diag([0, 0, 1]))

    def test_glide_rephasing_momentum_and_bloch_sign(self):
        cell = Structure(np.eye(3), np.array([[0, .17, 0], [.5, -.17, 0]]), ("C", "C"))
        q = np.array([.25, 0, 0])
        w = np.array([np.eye(3), np.diag([1, -1, 1])])
        t = np.array([[0, 0, 0], [.5, 0, 0]])
        gamma = exciton(cell, spgrep_irreps(w, t, np.zeros(3)), [1, 1])
        # The phonon list is reversed and the glide has one more translation.
        phonon_ref = spgrep_irreps(w[::-1], [[1.5, 0, 0], [0, 0, 0]], q)
        modes = PhononModes(cell, q, np.array([[1, 0, 0, 1, 0, 0]]).T/np.sqrt(2), "phonopy")
        ph, = analyze_phonon_modes(modes, reference=phonon_ref)
        assert_allclose(ph.symmetry.characters, [np.exp(-3j*np.pi/4), 1])
        for sign in (1, -1):
            ref = spgrep_irreps(w, t, sign*q, bloch_phase=sign)
            state = exciton(cell, ref, [1, np.exp(-1j*np.pi/4)])
            assert_allclose(optical_phonon_qpoints(state), [q, -q])
            self.assertFalse(analyze_optical_transition(state).momentum_allowed)
            self.assertTrue(analyze_phonon_scattering(gamma, state, ph).allowed)
            self.assertTrue(analyze_phonon_scattering(state, gamma, ph, process="emission").allowed)
            wrong = analyze_phonon_scattering(state, gamma, ph, process="absorption")
            self.assertFalse(wrong.momentum_allowed)
            self.assertEqual(wrong.multiplicity, 0)
            for light in ("emission", "absorption"):
                rule, = phonon_assisted_transitions(state, [ph], light=light)
                self.assertEqual(rule.process, light)
                self.assertEqual(rule.multiplicity, 2)
                assert_allclose(rule.allowed_projector, np.diag([1, 0, 1]), atol=1e-12)

    def test_invalid_process_reference_and_cell(self):
        ref = spgrep_irreps([np.eye(3), -np.eye(3)], np.zeros((2, 3)), [0, 0, 0])
        state = exciton(self.cell, ref, [1, -1])
        mode, = analyze_phonon_modes(
            PhononModes(self.cell, np.zeros(3), np.eye(3)[:, :1], "cell"), reference=ref)
        for kwargs in (dict(phonon=mode), dict(process="emission"), dict(light="unknown")):
            with self.assertRaises(ValueError):
                analyze_optical_transition(state, **kwargs)
        with self.assertRaisesRegex(ValueError, "at least one"):
            phonon_assisted_transitions(state, [])
        with self.assertRaisesRegex(ValueError, "primitive cell"):
            analyze_phonon_scattering(state, state, replace(mode, cell=replace(
                self.cell, lattice_angstrom=np.eye(3))))
        with self.assertRaisesRegex(ValueError, "reference"):
            analyze_optical_transition(replace(state, scope="total_state"))
        with self.assertRaisesRegex(ValueError, "different reference"):
            analyze_phonon_scattering(exciton(self.cell, ref, [1, 1], phase=[1, -1]),
                                      exciton(self.cell, ref, [1, 1], phase=[1, 1]), mode)


@unittest.skipUnless(HAS_SPGREP and HAS_PHONOPY, "requires stateid[phonons]")
class LiFSelectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from examples.lif_phonon_selection import lif_frame, lif_phonon
        cls.bright, cls.dark = project_excitons(lif_frame("GM"), roots=[[1, 2, 3], [4, 5, 6]],
                                                scope="total_state")
        cls.doublet, cls.one_dimensional = project_excitons(lif_frame("L"), roots=[[1, 2], [5]])
        cls.x, = project_excitons(lif_frame("X"), roots=[[1, 2]])
        cls.phonon = lif_phonon()

    def modes(self, q):
        return analyze_phonon_modes(solve_phonopy_modes(self.phonon, q))

    def test_lif_direct_and_assisted(self):
        direct = analyze_optical_transition(self.bright)
        self.assertEqual(direct.multiplicity, 1)
        assert_allclose(direct.allowed_projector, np.eye(3), atol=1e-12)
        self.assertFalse(analyze_optical_transition(self.dark).allowed)
        # Opposite reciprocal representatives of L. The two inequivalent
        # polarizations are parallel and perpendicular to [111].
        q, = optical_phonon_qpoints(self.doublet)
        modes = self.modes(-q)
        self.assertEqual([m.bands for m in modes], [(1, 2), (3, 4), (5,), (6,)])
        parallel = np.ones((3, 3))/3
        transverse = np.eye(3) - parallel
        for ex, counts, projections in (
                (self.doublet, [0, 2, 0, 1], [np.eye(3), transverse]),
                (self.one_dimensional, [0, 1, 0, 1], [transverse, parallel])):
            rules = phonon_assisted_transitions(ex, modes)
            self.assertEqual([(r.phonon.bands, r.process) for r in rules],
                             [(b, p) for b in ((3, 4), (6,)) for p in ("emission", "absorption")])
            for r, projector in zip(rules[::2], projections):
                assert_allclose(r.allowed_projector, projector, atol=1e-12)
            for mode, expected in zip(modes, counts):
                scattering = analyze_phonon_scattering(ex, self.bright, mode, process="emission")
                assisted = analyze_optical_transition(ex, phonon=mode, process="emission")
                self.assertEqual(scattering.common_group.order, 12)
                self.assertEqual(scattering.multiplicity, expected)
                self.assertEqual(assisted.multiplicity, expected)
                assert_allclose(assisted.product_characters, scattering.product_characters, atol=1e-6)
        self.assertFalse(phonon_assisted_transitions(self.x, self.modes([.5, 0, .5])))

    def test_strict_three_group_intersection(self):
        modes = self.modes([0, .5, 0])
        self.assertEqual([s.symmetry.reference.group.order for s in (self.doublet, self.x, modes[0])],
                         [12, 16, 12])
        for mode, count in zip(modes, [0, 4, 0, 2]):
            forward = analyze_phonon_scattering(self.doublet, self.x, mode)
            inverse = analyze_phonon_scattering(self.x, self.doublet, mode, process="emission")
            self.assertEqual(forward.common_group.order, 4)
            self.assertEqual(forward.multiplicity, count)
            self.assertEqual(inverse.multiplicity, count)
