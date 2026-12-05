"""H2 band output and Si ELSI matrices from FHI-aims 261112."""

from dataclasses import replace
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
from stateid.symmetry import AOLabel, build_bloch_ao_operation
from stateid.workflows import analyze_orbitals

FIXTURE = Path(__file__).parent / "fixtures" / "aims_h2"
SI = Path(__file__).parent / "fixtures" / "aims_si_k333"
HAS_SYMMETRY = all(importlib.util.find_spec(p) for p in ("spgrep", "spglib"))


class AimsTests(unittest.TestCase):
    def test_geometry_in_center_cell(self):
        geometry = """# Non-orthogonal lattice in angstrom
lattice_vector 2 0 0
lattice_vector 1 2 0
lattice_vector 0 0 4
atom 2.75 -1.5 2 H  # fractional (1.75, -.75, .5)
atom_frac -.5 .500000005 .50000002 He
"""
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "geometry.in"
            path.write_text(geometry)
            cell = AimsReader().read_structure(path)
            self.assertEqual(cell.source, str(path))
            self.assertEqual(cell.species, ("H", "He"))
            self.assertEqual(cell.coordinate_mode, "mixed")
            assert_allclose(cell.fractional_positions, [[-.25, .25, .5], [.5, .500000005, -.49999998]],
                            atol=1e-15, rtol=0)

    def test_orbitals_without_band_geometry(self):
        for fixture in (FIXTURE / "spd", SI):
            with self.subTest(fixture=fixture), tempfile.TemporaryDirectory() as temp:
                run = shutil.copytree(fixture, Path(temp) / "run",
                                      ignore=shutil.ignore_patterns("geometry.in_plot_band"))
                inputs = AimsReader().read_orbital_inputs(run)
                self.assertEqual(inputs["cell"].source, str(run.resolve() / "geometry.in"))
                self.assertIn(inputs["cell"].source, inputs["sha256"])
                self.assertIn(str(run.resolve() / "basis-indices.out"), inputs["sha256"])
                self.assertEqual(len(inputs["sha256"]), 5)

    def test_band_output_without_basis_indices(self):
        with tempfile.TemporaryDirectory() as temp:
            run = shutil.copytree(FIXTURE / "spd", Path(temp) / "run",
                                  ignore=shutil.ignore_patterns("basis-indices.out"))
            reader = AimsReader()
            inputs = reader.read_orbital_inputs(run)
            self.assertEqual(inputs["ao_labels"], reader.read_orbital_inputs(FIXTURE / "spd")["ao_labels"])
            self.assertEqual(len(inputs["sha256"]), 4)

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

    def test_spd_orbitals(self):
        inputs = AimsReader().read_orbital_inputs(FIXTURE / "spd")
        order = [(0, 0), (1, -1), (1, 0), (1, 1), (2, -2), (2, -1), (2, 0), (2, 1), (2, 2)]
        expected = tuple(AOLabel(atom, "H", ell, 1, m) for atom in (0, 1) for ell, m in order)
        self.assertEqual(inputs["ao_labels"], expected)
        c = inputs["orbitals"].coefficients
        self.assertEqual(c.shape, (18, 9))
        assert_allclose(c.conj().T @ inputs["overlap"] @ c, np.eye(9), atol=3e-8, rtol=0)
        # Inversion exchanges the atoms and changes the sign of each p orbital.
        signs = np.array([1, -1, -1, -1, 1, 1, 1, 1, 1])
        assert_allclose(c[9:, :2], signs[:, None] * c[:9, :2] * [1, -1], atol=1e-8)
        for shell in (c[1:4, :2], c[4:9, :2]):
            self.assertTrue(np.all(np.max(np.abs(shell), axis=0) > 1e-3))

    @unittest.skipUnless(HAS_SYMMETRY, "optional symmetry dependencies")
    def test_bonding_and_antibonding_parity(self):
        for run in (FIXTURE, FIXTURE / "spd"):
            with self.subTest(run=run):
                report = analyze_orbitals(**AimsReader().read_orbital_inputs(run))
                self.assertEqual(report["little_group_order"], 8)
                self.assertEqual([s["band_numbers"] for s in report["subspaces"]], [[1], [2]])
                for space, parity in zip(report["subspaces"], (1, -1)):
                    index, = space["inversion_operation_indices"]
                    self.assertAlmostEqual(space["operations"][index]["character_real"], parity)
                    self.assertLess(space["group_error"], 1e-7)

    def test_invalid_spd_shells(self):
        for old, new in (("2 p  -1", "2 p   0"), ("3 d   1", "4 d   1"), ("3 d   2", "3 d   3")):
            with self.subTest(old=old), tempfile.TemporaryDirectory() as temp:
                run = shutil.copytree(FIXTURE / "spd", Path(temp) / "run")
                path = run / "KS_eigenvectors.band_1.kpt_1.out"
                path.write_text(path.read_text().replace(old, new, 1))
                with self.assertRaises(ValueError):
                    AimsReader().read_orbital_inputs(run)

    def test_rejects_mixed_or_unsupported_outputs(self):
        cases = [
            ("aims.out", "aims_uuid : ", "aims_uuid : other-", ValueError),
            ("basis-indices.out", "atomic     1   1", "atomic     1   2", ValueError),
            ("geometry.in", "atom_frac", "empty", UnsupportedFormatError),
            ("geometry.in", "10.0", "0.0", ValueError),
            ("geometry.in", "0.537", "nan", ValueError),
            ("aims.out", "Self-consistency cycle converged.", "", ValueError),
            ("KS_overlap_matrix.band_1.kpt_1.out", "0.00000000", "0.50000000", ValueError),
            ("KS_eigenvectors.band_1.kpt_1.out", "band number        1", "band number        2", ValueError),
            ("KS_overlap_matrix.band_1.kpt_1.out", "k-point number        1", "k-point number        2", ValueError),
            ("KS_eigenvectors.band_1.kpt_1.out", "1 s", "4 f", UnsupportedFormatError),
            ("KS_eigenvectors.band_1.kpt_1.out", "1.50163782", "nan", ValueError),
        ]
        for filename, old, new, error in cases:
            with self.subTest(filename=filename, old=old), tempfile.TemporaryDirectory() as temp:
                run = shutil.copytree(FIXTURE, Path(temp) / "run")
                path = run / filename
                path.write_text(path.read_text().replace(old, new, 1))
                with self.assertRaises(error):
                    AimsReader().read_orbital_inputs(run)

    def test_si_bloch_phase(self):
        inputs = AimsReader().read_orbital_inputs(SI, k_index=9)
        cell = inputs["cell"]
        k = inputs["kpoint_fractional"]
        assert_allclose(k, [1/3, 1/3, 0], atol=1e-15, rtol=0)
        self.assertEqual(inputs["k_weight_raw"], .07407407)
        self.assertEqual(inputs["metadata"]["energy_reference"], "internal_zero")
        orbitals = inputs["orbitals"]
        self.assertEqual(orbitals.k_index, 9)
        self.assertEqual(Path(orbitals.source).name, "C_spin_01_kpt_000009.csc")
        assert_allclose(orbitals.energies_ry[12:15], 2*np.array([-.303909, -.303909, -.184934]))
        assert_allclose(orbitals.occupations, [2]*14 + [0]*6)
        assert_allclose(orbitals.band_numbers, np.arange(1, 21))
        s = inputs["overlap"]
        c = orbitals.coefficients
        self.assertEqual(c.shape, (28, 20))
        assert_allclose(c.conj().T @ s @ c, np.eye(20), atol=1e-13, rtol=0)
        # This operation takes atom 2 to the image of atom 1 in cell (1, 0, 0).
        w = [[1, 1, 1], [0, 0, -1], [-1, 0, 0]]
        basis = orbitals.basis_convention
        for sign in (1, -1):
            op = build_bloch_ao_operation(
                cell.fractional_positions, cell.lattice_angstrom, cell.species, inputs["ao_labels"],
                w, k, translation_fractional=[.25, .25, .25], basis_convention=replace(basis, bloch_phase=sign))
            t = op.matrix_at(k)
            error = np.max(np.abs(t.conj().T @ s @ t - s))
            if sign == basis.bloch_phase:
                self.assertLess(error, 1e-13)
            else:
                self.assertGreater(error, 1)

    def test_invalid_elsi_inputs(self):
        cases = [
            ("aims.out", "k_grid 3 3 3", "k_grid 2 2 2", UnsupportedFormatError),
            ("aims.out", "K-point:       9 at", "K-point:      99 at", ValueError),
            ("aims.out", "Writing Kohn-Sham eigenvalues.", "", ValueError),
            ("aims.out", "(occupied + empty):       20", "(occupied + empty):       21", ValueError),
            ("basis-indices.out", "fn.   type", "fn.   unknown", UnsupportedFormatError),
            ("basis-indices.out", "hydro      1   3   2  -2", "hydro      1   3   2  -1", ValueError),
        ]
        for filename, old, new, error in cases:
            with self.subTest(old=old), tempfile.TemporaryDirectory() as temp:
                run = shutil.copytree(SI, Path(temp) / "run")
                path = run / filename
                path.write_text(path.read_text().replace(old, new, 1))
                with self.assertRaises(error):
                    AimsReader().read_orbital_inputs(run, k_index=9)

    @unittest.skipUnless(HAS_SYMMETRY, "optional symmetry dependencies")
    def test_si_k333(self):
        points = [
            (1, [0, 0, 0], 48, [12, 13, 14], [15, 16, 17]),
            (6, [1, 0, 0], 6, [13, 14], [15]),
            (9, [1, 1, 0], 8, [13, 14], [15]),
            (13, [2, 1, 0], 4, [14], [15]),
        ]
        for index, address, order, valence, conduction in points:
            with self.subTest(index=index):
                inputs = AimsReader().read_orbital_inputs(SI, k_index=index)
                report = analyze_orbitals(**inputs)
                assert_allclose(report["kpoint_fractional"], np.array(address)/3, atol=5e-9, rtol=0)
                self.assertEqual(report["little_group_order"], order)
                self.assertEqual([s["band_numbers"] for s in report["subspaces"]], [valence, conduction])
                self.assertLess(report["checks"]["raw_normalization_maxabs"], 1e-13)
                for space in report["subspaces"]:
                    self.assertEqual(sum(space["irreps"].values()), 1)
                    self.assertLess(space["group_error"], 1e-7)
