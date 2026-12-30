"""Independent displacement conventions and real phonopy reference calculations."""

from dataclasses import replace
import importlib.util
import unittest

import numpy as np
from numpy.testing import assert_allclose

from stateid.io import solve_phonopy_modes
from stateid.models import PhononModes, Structure
from stateid.symmetry import IrrepSet, analyze_phonon_modes, find_little_group

HAS_PHONOPY = (importlib.util.find_spec("phonopy") is not None
               and importlib.util.find_spec("spgrep") is not None)


class PhononTests(unittest.TestCase):
    def setUp(self):
        # Glide sends atom 0 to 1, then 1 to atom 0 in the next x cell.
        self.cell = Structure(np.eye(3), np.array([[0, .17, 0], [.5, -.17, 0]]), ("C", "C"))
        self.w = [np.eye(3), np.diag([1, -1, 1])]
        self.t = [[0, 0, 0], [.5, 0, 0]]
        self.q = np.array([.25, 0, 0])
        self.u = np.array([[1, 0, 0, 1, 0, 0]]).T / np.sqrt(2)
        self.modes = PhononModes(self.cell, self.q, self.u, "phonopy", band_numbers=[4])

    def analyze(self, modes):
        g = find_little_group(self.w, self.t, modes.q_fractional)
        phase = np.exp(-1j * np.pi * modes.q_fractional[0])
        irreps = tuple(np.array([1, sign*phase])[:, None, None] for sign in (1, -1))
        return analyze_phonon_modes(modes, reference=IrrepSet(g, irreps, "analytic"))

    def test_glide_in_three_equivalent_gauges(self):
        # In cell gauge the x block is [[0,-i],[1,0]]. The + eigenvector
        # is [1,exp(i*pi/4)]/sqrt(2). In phonopy gauge both entries are equal.
        cell_vectors = self.u.astype(complex)
        cell_vectors[3] *= np.exp(1j * np.pi/4)
        folded = self.u.copy()
        folded[3] *= -1
        for modes in (self.modes,
                      replace(self.modes, eigenvectors=cell_vectors, phase_convention="cell"),
                      replace(self.modes, eigenvectors=folded, q_fractional=self.q+[1, 0, 0])):
            group, = self.analyze(modes)
            self.assertEqual(group.bands, (4,))
            assert_allclose(group.symmetry.characters, [1, np.exp(-1j*np.pi/4)], atol=1e-14)
            self.assertLess(group.symmetry.group_error, 1e-14)
        with self.assertRaisesRegex(ValueError, "not closed"):
            self.analyze(replace(self.modes, phase_convention="cell"))

    def test_bad_inputs(self):
        cases = [
            (dict(eigenvectors=self.u.T), "columns"),
            (dict(eigenvectors=self.u * 2), "orthonormal"),
            (dict(eigenvectors=self.u * np.nan), "finite"),
            (dict(phase_convention="auto"), "phase_convention"),
            (dict(band_numbers=[0]), "band_numbers"),
            (dict(frequencies_thz=[1, 2]), "frequencies"),
            (dict(masses=[12, 13]), "different masses"),
            (dict(masses=[-1, 12]), "positive"),
        ]
        for change, message in cases:
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, message):
                self.analyze(replace(self.modes, **change))


@unittest.skipUnless(HAS_PHONOPY, "requires stateid[phonons]")
class PhonopyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from examples.lif_phonon_selection import lif_phonon
        cls.phonon = lif_phonon()

    def test_lif_matches_independent_phonopy_matrices(self):
        from phonopy.structure.symmetry import Symmetry

        # Both codes take their own operation lists. Match by W on this
        # symmorphic primitive cell, checking the representatives explicitly.
        dataset = Symmetry(self.phonon.primitive).dataset
        for q in ([0., 0, 0], [.5, .5, .5], [.5, 0, .5], [.25, 0, .25]):
            with self.subTest(q=q):
                modes = solve_phonopy_modes(self.phonon, q)
                groups = analyze_phonon_modes(modes)
                ref = self.phonon.run_irreps(q, is_little_cogroup=False)
                order = {}
                for w, t in zip(dataset.rotations, dataset.translations):
                    delta = np.asarray(q) @ w - q
                    if np.allclose(delta, np.rint(delta)):
                        assert_allclose(t, 0, atol=1e-12)
                        order[tuple(w.flat)] = len(order)
                self.assertEqual([list(np.array(g.bands)-1) for g in groups], ref.band_indices)
                indices = [order[tuple(w.flat)] for w in groups[0].symmetry.reference.group.rotations]
                assert_allclose([g.symmetry.characters for g in groups],
                                ref.characters[:, indices], atol=1e-10)
                for g in groups:
                    u = modes.eigenvectors[:, np.array(g.bands)-1]
                    expected = u.conj().T @ ref.ground_matrices[indices] @ u
                    assert_allclose([rep.matrix for rep in g.symmetry.representations],
                                    expected, atol=1e-10)

    def test_partial_permuted_mixed_doublet_without_solving_again(self):
        modes = solve_phonopy_modes(self.phonon, [.5, .5, .5])
        full, = analyze_phonon_modes(modes, groups=[[3, 4]])
        mixed = modes.eigenvectors[:, [3, 2]] @ np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
        subset = PhononModes(modes.cell, modes.q_fractional, mixed, "phonopy", band_numbers=[4, 3])
        partial, = analyze_phonon_modes(subset)
        assert_allclose(partial.symmetry.characters, full.symmetry.characters, atol=1e-12)
        self.assertEqual(partial.bands, (4, 3))
        with self.assertRaisesRegex(ValueError, "not closed"):
            analyze_phonon_modes(modes, groups=[[3]])
        with self.assertRaisesRegex(ValueError, "different frequencies"):
            analyze_phonon_modes(modes, groups=[[3, 5]])
        for group in ([1], [3, 3], [3.5]):
            with self.assertRaisesRegex(ValueError, "one-based"):
                analyze_phonon_modes(subset, groups=[group])

    def test_native_abacus_length_and_custom_frequency_units(self):
        from phonopy import Phonopy
        from phonopy.interface.calculator import get_calculator_physical_units
        from phonopy.structure.atoms import PhonopyAtoms

        p = Phonopy(PhonopyAtoms(symbols=["Li"], cell=5*np.eye(3), scaled_positions=[[0]*3]),
                    [1, 1, 1], calculator="abacus")
        units = get_calculator_physical_units("abacus")
        p.unit_conversion_factor = 3 * units.factor
        p.force_constants = np.eye(3).reshape(1, 1, 3, 3)
        modes = solve_phonopy_modes(p, [0, 0, 0])
        assert_allclose(modes.cell.lattice_angstrom, np.eye(3)*5*0.5291772, atol=1e-6)
        assert_allclose(modes.frequencies_thz, units.factor / np.sqrt(p.primitive.masses[0]))
