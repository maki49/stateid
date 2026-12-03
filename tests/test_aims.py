"""Gamma-point H2 band output from FHI-aims 261112."""

import importlib.util
from pathlib import Path
import shutil
import tempfile
import unittest

import numpy as np
from numpy.testing import assert_allclose

from stateid.io.aims import AimsReader
from stateid.io.errors import UnsupportedFormatError
from stateid.models import BasisConvention, OrbitalData, Structure
from stateid.symmetry import AOLabel
from stateid.workflows import analyze_orbitals

FIXTURE = Path(__file__).parent / "fixtures" / "aims_h2"
HAS_SYMMETRY = all(importlib.util.find_spec(p) for p in ("spgrep", "spglib"))


class AimsTests(unittest.TestCase):
    def test_gamma_orbitals(self):
        inputs = AimsReader().read_orbital_inputs(FIXTURE)
        orbitals = inputs["orbitals"]
        self.assertIsInstance(orbitals, OrbitalData)
        self.assertEqual(orbitals.basis_convention, BasisConvention(1, 0, "1_M", "1_M"))
        self.assertIsInstance(inputs["cell"], Structure)
        self.assertEqual(inputs["ao_labels"], (AOLabel(0, "H", 0, 1, 0), AOLabel(1, "H", 0, 1, 0)))
        assert_allclose(inputs["cell"].fractional_positions, [[.463, .5, .5], [-.463, .5, .5]])
        assert_allclose(orbitals.occupations, [2, 0])
        assert_allclose(orbitals.energies_ry, np.array([-7.72891302, 7.72891302]) / 13.60569225, rtol=1e-12)
        assert_allclose(inputs["overlap"], [[.99998405, .77824632], [.77824632, .99998405]])
        c = orbitals.coefficients
        assert_allclose(c.conj().T @ inputs["overlap"] @ c, np.eye(2), atol=3e-8, rtol=0)
        # Inversion exchanges the two 1s orbitals, independent of each state's phase.
        assert_allclose(c[::-1], c * [1, -1])

    @unittest.skipUnless(HAS_SYMMETRY, "optional symmetry dependencies")
    def test_bonding_and_antibonding_parity(self):
        report = analyze_orbitals(**AimsReader().read_orbital_inputs(FIXTURE))
        self.assertEqual(report["little_group_order"], 8)
        self.assertEqual([s["band_numbers"] for s in report["subspaces"]], [[1], [2]])
        for space, parity in zip(report["subspaces"], (1, -1)):
            index, = space["inversion_operation_indices"]
            self.assertAlmostEqual(space["operations"][index]["character_real"], parity)
            self.assertLess(space["group_error"], 1e-7)

    def test_rejects_mixed_or_unsupported_outputs(self):
        cases = [
            ("geometry.in_plot_band", "7B060816", "7B060817", ValueError),
            ("aims.out", "Self-consistency cycle converged.", "", ValueError),
            ("KS_overlap_matrix.band_1.kpt_1.out", "0.00000000", "0.50000000", UnsupportedFormatError),
            ("KS_eigenvectors.band_1.kpt_1.out", "1 s", "2 p", UnsupportedFormatError),
            ("KS_eigenvectors.band_1.kpt_1.out", "1.50163782", "nan", ValueError),
        ]
        for filename, old, new, error in cases:
            with self.subTest(filename=filename, old=old), tempfile.TemporaryDirectory() as temp:
                run = shutil.copytree(FIXTURE, Path(temp) / "run")
                path = run / filename
                path.write_text(path.read_text().replace(old, new, 1))
                with self.assertRaises(error):
                    AimsReader().read_orbital_inputs(run)
