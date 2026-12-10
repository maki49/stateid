"""Synchronized KS/TDA loader regression with two distinct evaluated frames."""

import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from numpy.testing import assert_allclose

from stateid.cli import load_config, run_workflow
from stateid.exciton_workflow import analyze_abacus_exciton
from stateid.io import AbacusReader
from stateid.io.abacus_calculation import read_abacus_magnetic_structure, read_abacus_tda_calculation
from stateid.models import BasisConvention, LRData, Structure, TDAData
from stateid.spin_workflow import analyze_abacus_tda_spin
from stateid.workflows import analyze_exciton, analyze_tda_spin


def _structure(x):
    return f"""ATOMIC_SPECIES
H 1.0 H.upf
NUMERICAL_ORBITAL
H.orb
LATTICE_CONSTANT
2
LATTICE_VECTORS
1 0 0
0 1 0
0 0 1
ATOMIC_POSITIONS
Direct
H
0
1
{x} 0 0 1 1 1
"""


def _overlap(step, x):
    return f"""--- Ionic Step {step} ---
# print S matrix in real space S(R)
1 # number of spin directions
1 # spin index
2 # number of localized basis
1 # number of Bravais lattice vector R
user_defined_lattice
1.058354
1 0 0
0 1 0
0 0 1
H
1
Direct
{x} 0 0
# CSR Format
0 0 0 2
1 1
0 1
0 1 2
"""


def _wfc(step):
    return f"""# ABACUS version: v3.11.0
# IONIC STEP {step}, spin channel: 1
2 (number of bands)
2 (number of orbitals)
1 (band)
-1 (Ry)
2 (Occupations)
1 0
2 (band)
1 (Ry)
0 (Occupations)
0 1
"""


class MagneticStructureTests(unittest.TestCase):
    def test_structure_only_reads_final_signed_moment_without_wavefunctions(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            out = run / "OUT.stateid"
            out.mkdir()
            (run / "STRU").write_text(_structure(0))
            (out / "STRU_FINAL").write_text(_structure(0))
            (out / "INPUT.info").write_text("INPUT_PARAMETERS\ncalculation scf\nnspin 2\n")
            (out / "running_scf.log").write_text(
                "ABACUS v3.11.0\nCommit: fixture\n#ION MOVE# 1 #ELEC ITER# 5\n"
                "#SCF IS CONVERGED#\n!FINAL_ETOT_IS -4 eV\n"
                "Total Magnetism (uB)\n----------\n H1 -1.25\n----------\n")
            cell, moments, source, files = read_abacus_magnetic_structure(run)
            self.assertEqual(cell.species, ("H",))
            assert_allclose(moments, [[0., 0., -1.25]])
            self.assertIn("final", source)
            self.assertEqual({p.name for p in files}, {"STRU", "STRU_FINAL", "INPUT.info", "running_scf.log"})


@unittest.skipUnless(importlib.util.find_spec("spgrep"), "optional spinor symmetry backend")
class SpinorReaderTests(unittest.TestCase):
    def test_static_soc_cli_uses_final_moments_and_interleaved_complex_wfc(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            out = run / "OUT.stateid"
            (out / "WFC").mkdir(parents=True)
            (run / "STRU").write_text(_structure(0))
            (out / "STRU_FINAL").write_text(_structure(0))
            (out / "INPUT.info").write_text(
                "INPUT_PARAMETERS\ncalculation scf\nbasis_type lcao\nnspin 4\nlspinorb 1\ngamma_only 0\n")
            (out / "KPT.info").write_text(
                "nkstot now = 1\nK-POINTS DIRECT COORDINATES\n"
                "KPOINTS DIRECT_X DIRECT_Y DIRECT_Z WEIGHT\n1 0 0 0 1\n")
            scf = ("ABACUS v3.11.0\nCommit: fixture\n#ION MOVE# 1 #ELEC ITER# 5\n"
                   "#SCF IS CONVERGED#\n!FINAL_ETOT_IS -4 eV\n")
            moments = "Total Magnetism (uB) x y z\n----------\n H1 0 0 1\n----------\n"
            log = out / "running_scf.log"
            log.write_text(scf + moments)
            (out / "Orbital").write_text("0 H 0 0 1 s\n")
            (out / "srg1_nao.csr").write_text(_overlap(1, 0))
            (out / "hrs1g1_nao.csr").write_text(_overlap(1, 0).replace(
                "# spin index", "# spin index, E_Fermi = -1.2 eV").replace("\n1 1\n", "\n(-1,0) (1,0)\n"))
            (out / "WFC/wfk1s4g1_nao.txt").write_text(
                "1 (index of k points)\n0 0 0\n2 (number of bands)\n2 (number of orbitals)\n"
                "1 (band)\n-1 (Ry)\n1 (Occupations)\n0 1 0 0\n"
                "2 (band)\n1 (Ry)\n0 (Occupations)\n0 0 1 0\n")
            cfg = run / "soc.json"
            raw = dict(schema_version=1, task="little_group", reader="abacus",
                       run_directory=".", kpoint={"index": 1}, verify_hamiltonian=True)
            cfg.write_text(json.dumps(raw))
            result = run_workflow(load_config(cfg))
            self.assertEqual(result["spin"], "spinor")
            self.assertEqual((result["spatial_nao"], result["nao"]), (1, 2))
            self.assertEqual((result["unitary_order"], result["antiunitary_order"]), (8, 8))
            self.assertEqual(result["magnetic_moments_ub"], [[0., 0., 1.]])
            self.assertEqual(result["band_edges"]["full_occupation_raw"], 1.)
            self.assertIn(str(log), result["sha256"])
            log.write_text(scf)
            with self.assertRaisesRegex(ValueError, "magnetic_moments"):
                run_workflow(load_config(cfg))
            cfg.write_text(json.dumps(raw | {"magnetic_moments": [[0, 0, 1]]}))
            self.assertEqual(run_workflow(load_config(cfg))["metadata"]["magnetic_moments_source"], "input JSON")
            log.write_text(scf + moments.replace("H1", "He1"))
            with self.assertRaisesRegex(ValueError, "atom order"):
                AbacusReader().read_orbital_inputs(run, k_index=1)


class CalculationLoaderTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.run = Path(directory.name).resolve()
        self.out = self.run / "OUT.stateid"
        self.wfc = self.out / "WFC"
        self.wfc.mkdir(parents=True)
        (self.run / "STRU").write_text(_structure(.1))
        (self.out / "KPT.info").write_text(
            "nkstot now = 1\nK-POINTS DIRECT COORDINATES\n"
            "KPOINTS DIRECT_X DIRECT_Y DIRECT_Z WEIGHT\n1 0 0 0 1\n")
        self._inputs("relax")
        (self.out / "running_relax.log").write_text(
            "ABACUS v3.11.0\nCommit: fixture\n"
            "#ION MOVE# 1 #ELEC ITER# 5\n"
            "#SCF IS CONVERGED#\n#TOTAL ENERGY# -3 eV\n"
            "#ION MOVE# 2 #ELEC ITER# 3\n"
            "#SCF IS CONVERGED#\n#TOTAL ENERGY# -4 eV\n")
        self._frame(1, .1, .2)
        self._frame(2, .2, .3)

    def _inputs(self, calculation):
        (self.out / "INPUT.info").write_text(
            "INPUT_PARAMETERS\nesolver_type ks-lr\nbasis_type lcao\n"
            f"calculation {calculation}\n"
            "nspin 1\ngamma_only 1\nnocc 0\nnvirt 0\nsymmetry -1\nkpar 1\n")

    def _frame(self, ionic_step, x, energy):
        (self.out / f"STRU{ionic_step}").write_text(
            f"# RELAX STEP {ionic_step}, Energy: 0 eV\n" + _structure(x))
        (self.out / f"srg{ionic_step}_nao.csr").write_text(_overlap(ionic_step, x))
        (self.wfc / f"wfg{ionic_step}_nao.txt").write_text(_wfc(ionic_step))
        label = f"singlet_step{ionic_step-1}"
        (self.out / f"Excitation_Energy_{label}.dat").write_text(f"{energy}\n")
        (self.out / f"Excitation_Amplitude_{label}_1.dat").write_text("1\n\n")

    def test_uses_only_selected_frame_and_full_occupied_count(self):
        result = read_abacus_tda_calculation(self.run, channel="singlet", step=1)
        assert_allclose(result.cell.fractional_positions, [[.2, 0, 0]])
        assert_allclose(result.orbital_coefficients[0][0], np.eye(2))
        assert_allclose(result.orbitals[0][0].energies_ry, [-1, 1])
        assert_allclose(result.overlaps[0], np.eye(2))
        assert_allclose(result.data.energies_ev, [.3 * 13.605698])
        self.assertEqual(result.to_tda_data().basis_convention, BasisConvention(1, 0, "M_1", "1_M"))
        self.assertEqual(result.occupied_counts, (1,))
        self.assertEqual(result.windows, {0: (range(0, 1), range(1, 2))})
        self.assertEqual(result.metadata["ionic_step"], 2)
        self.assertEqual(result.metadata["energy_ev"], -4)
        self.assertEqual(result.parameters["symmetry"], "-1")
        self.assertIsNone(result.ao_labels)
        selected = self.wfc / "wfg2_nao.txt"
        self.assertEqual(result.sha256[str(selected)], hashlib.sha256(selected.read_bytes()).hexdigest())
        self.assertNotIn(str(self.wfc / "wfg1_nao.txt"), result.sha256)

    def test_rejects_mislabeled_structure_wfc_and_overlap(self):
        paths_and_mismatches = [
            (self.out / "STRU2", "# RELAX STEP 1, Energy: 0 eV\n" + _structure(.2), "RELAX STEP 2"),
            (self.wfc / "wfg2_nao.txt", _wfc(1), "WFC header does not match"),
            (self.out / "srg2_nao.csr", _overlap(1, .2), "overlap header does not match"),
            (self.out / "srg2_nao.csr", _overlap(2, .1), "fractional positions differ"),
        ]
        for path, wrong_content, error in paths_and_mismatches:
            with self.subTest(path=path.name, error=error):
                original = path.read_text()
                path.write_text(wrong_content)
                with self.assertRaisesRegex(ValueError, error):
                    read_abacus_tda_calculation(self.run, channel="singlet", step=1)
                path.write_text(original)

    def test_requires_selected_step_convergence(self):
        log = self.out / "running_relax.log"
        first, second = log.read_text().split("#ION MOVE# 2")
        log.write_text(first + "#ION MOVE# 2" + second.replace("#SCF IS CONVERGED#", ""))
        with self.assertRaisesRegex(ValueError, "did not converge for the selected frame"):
            read_abacus_tda_calculation(self.run, channel="singlet", step=1)
        self.assertTrue(read_abacus_tda_calculation(self.run, channel="singlet",
                                                    step=0).metadata["converged"])

    def test_static_still_reads_unnumbered_roots(self):
        self._inputs("scf")
        (self.out / "STRU_FINAL").write_text(_structure(.1))
        (self.out / "running_scf.log").write_text(
            "ABACUS v3.11.0\n#ION MOVE# 1 #ELEC ITER# 1\n"
            "#SCF IS CONVERGED#\n!FINAL_ETOT_IS -3 eV\n")
        (self.out / "Excitation_Energy_singlet.dat").write_text(".4\n")
        (self.out / "Excitation_Amplitude_singlet_1.dat").write_text("1\n")
        result = read_abacus_tda_calculation(self.run, channel="singlet")
        self.assertIsNone(result.step)
        assert_allclose(result.cell.fractional_positions, [[.1, 0, 0]])
        assert_allclose(result.data.energies_ev, [.4 * 13.605698])

    @unittest.skipUnless(importlib.util.find_spec("spgrep"), "optional symmetry dependencies")
    def test_one_frame_supplies_exciton_and_spin_without_more_io(self):
        (self.out / "Orbital").write_text("0 H 0 0 1 s\n0 H 0 0 2 s\n")
        expected = analyze_abacus_exciton(self.run, channel="singlet", step=1, roots=[[1]])
        frame = AbacusReader().read_tda(self.run, channel="singlet", step=1)
        self.assertIsInstance(frame, TDAData)
        self.assertIsInstance(frame.cell, Structure)
        self.assertIsInstance(frame.data, LRData)
        self.out.rename(self.run / "moved")
        report = analyze_exciton(frame, roots=[[1]])
        self.assertEqual(expected["tolerances"].pop("occupation_tol"), 1e-4)
        self.assertEqual(report, expected)
        self.assertEqual(report["metadata"]["ionic_step"], 2)
        self.assertAlmostEqual(analyze_tda_spin(frame)["roots"][0]["s2"], 0)

    def test_spin_adaptation_of_native_channels_at_selected_frame(self):
        (self.out / "Excitation_Energy_triplet_step1.dat").write_text(".25\n")
        (self.out / "Excitation_Amplitude_triplet_step1_1.dat").write_text("1\n")
        for channel, expected_s2 in (("singlet", 0), ("triplet", 2)):
            with self.subTest(channel=channel):
                report = analyze_abacus_tda_spin(self.run, channel=channel, roots=[1], step=1)
                self.assertEqual(report["metadata"]["ionic_step"], 2)
                self.assertAlmostEqual(report["reference_s2"], 0)
                self.assertAlmostEqual(report["roots"][0]["s2"], expected_s2)
                self.assertAlmostEqual(report["roots"][0]["alpha_weight"], .5)
                self.assertAlmostEqual(report["roots"][0]["target_s2_excess"], 0)
