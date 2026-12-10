"""Spin-space gauges, antiunitary restrictions and two independent native catalogs."""
from dataclasses import replace
from importlib.util import find_spec
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from stateid.cli import run_workflow
from stateid.cli_config import load_config
from stateid.io.irssg_tables import IRSSGTable, SpinOperation
from stateid.models import AOLabel, OrbitalData, Structure
from stateid.symmetry.spin_space import compare_spin_tables
from stateid.symmetry.tables import decompose_characters
from stateid.workflows import analyze_orbitals, spin_space_references

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "mn3sn-spin-space.json"
ROOT = os.environ.get("STATEID_SSGREPS_ROOT")
NATIVE = find_spec("irssg") is not None and ROOT and (Path(ROOT) / "VERSION").is_file()


class SpinSpaceGaugeTests(unittest.TestCase):
    def test_screw_changed_seitz_representative_spin_lift_and_column_order(self):
        # g=(C2 spin || C2z | z/2), k_z=1/4, so D_g^2=-exp(-i*pi/2).
        k = np.array([0, 0, .25])
        w = np.diag([-1, -1, 1])
        t = np.array([0, 0, .5])
        v = np.diag([-1j, 1j])
        f = np.exp(-.25j*np.pi)
        raw = np.array([[1, -1j], [1, 1j]])
        data = dict(rotations=[np.eye(3), w], translations=np.array([0*t, t]), spin=[np.eye(3), w],
                    lifts=[np.eye(2), v], anti=np.zeros(2, bool), multiplication=np.array([[0,1],[1,0]]),
                    projective_factor=np.array([[1,1],[1,-1]]), bloch_characters=raw*[1, f],
                    dimensions=[1, 1], torsion=[0, 0], k_pure=k, corep_0=raw[0,:,None,None])
        data["rotations"] = np.array(data["rotations"])
        ops = {7: SpinOperation(np.eye(3), 0*t, np.eye(3), np.eye(2), False),
               3: SpinOperation(w, -t, w, -v, False)}
        ir = IRSSGTable(k, "Z", (3, 7), (), {"Z2": np.array([-1j, 1]), "Z1": np.array([1j, 1])},
                        np.array([.71+.71j, 1]))
        result = compare_spin_tables(data, ops, ir, np.eye(3), np.zeros(3), np.eye(3), k)
        self.assertEqual([r["irssg"] for r in result.report["corepresentations"]], ["Z1", "Z2"])
        self.assertEqual(result.report["operations"][1]["irssg_lift_sign"], -1)
        self.assertEqual(result.report["operations"][1]["irssg_translation_shift"], [0, 0, -1])
        self.assertAlmostEqual(result.group.factor_system[1, 1], 1j)
        self.assertLess(result.report["corepresentations"][0]["group_error"], 1e-12)
        for corrupted in ({"Z1": ir.characters["Z2"], "Z2": ir.characters["Z2"]},
                          {"Z1": np.array([1, 1])}):
            with self.assertRaisesRegex(ValueError, "bijective"):
                compare_spin_tables(data, ops, replace(ir, characters=corrupted),
                                    np.eye(3), np.zeros(3), np.eye(3), k)
        with self.assertRaisesRegex(ValueError, "factor system"):
            compare_spin_tables(data | {"projective_factor": np.ones((2, 2))}, ops, ir,
                                np.eye(3), np.zeros(3), np.eye(3), k)

    def test_restricted_corep_character_norms(self):
        # A type-b restriction is two copies of the same unitary irrep.
        rows = {"pair": [2, 2], "other": [1, -1]}
        result = decompose_characters([5, 3], rows, squared_norms=[4, 1])
        self.assertEqual(result.multiplicities, {"pair": 2, "other": 1})
        self.assertFalse(decompose_characters([1, 1], rows, squared_norms=[4, 1]).valid)

    def test_rejects_incomplete_structure_inputs_before_calling_optional_libraries(self):
        s = Structure(np.eye(3), [[0, 0, 0]], ["H"])
        for moments in (None, [1], [[True, True, False]], [[0, True, 1]], [[0, 0, np.nan]]):
            with self.subTest(moments=moments), self.assertRaisesRegex(ValueError, "magnetic_moments"):
                spin_space_references(s, moments)
        with self.assertRaisesRegex(ValueError, "kpoints"):
            spin_space_references(s, [[0, 0, 1]], include_matrices=True)
        with TemporaryDirectory() as directory:
            cfg = Path(directory) / "ssg.json"
            cfg.write_text(json.dumps({"schema_version": 1, "task": "spin_space_group",
                                       "structure": {}, "stru": "STRU"}))
            with self.assertRaisesRegex(ValueError, "exactly one"):
                load_config(cfg)


@unittest.skipUnless(NATIVE, "set STATEID_SSGREPS_ROOT and install the spin-space extra")
class NativeSpinSpaceTests(unittest.TestCase):
    def test_mn3sn_two_catalogs_and_published_four_band_block(self):
        result = run_workflow(load_config(EXAMPLE))
        info = result["spin_space_group"]
        self.assertEqual(info["ssg_number"], "194.1.6.1.P")
        self.assertEqual(info["magnetic_space_group"]["bns_number"], "63.463")
        self.assertEqual(len(info["magnetic_space_group"]["operations"]), 8)
        self.assertEqual(len(info["representatives_modulo_spin_only"]), 24)
        gm, k, a = result["little_groups"]
        for table, order, labels in [
                (gm, 24, ["GM6","GM5","GM2","GM1","GM7","GM8","GM3","GM4","GM12","GM10","GM11","GM9"]),
                (k, 12, ["K2","K1","K3","K4","K6","K5"]), (a, 24, ["A2","A1","A3"])]:
            self.assertEqual((table["unitary_order"], table["antiunitary_order"]), (order, order))
            self.assertEqual([x["irssg"] for x in table["corepresentations"]], labels)
            self.assertLess(max(x["comparison_maxabs"] for x in table["corepresentations"]), 1e-8)
        self.assertEqual([x["dimension"] for x in a["corepresentations"]], [2, 2, 4])
        cache = Path(ROOT) / "examples/wavecar_mn3sn/results/analysis_probe/k004_matrices.npz"
        rows = {r["ssgreps"]: np.array(r["character_real"])+1j*np.array(r["character_imag"])
                for r in a["corepresentations"]}
        with np.load(cache) as measured:
            np.testing.assert_allclose(measured["k"], a["kpoint_fractional"])
            np.testing.assert_array_equal(measured["unitary_local_ids"], a["unitary_operation_ids"])
            np.testing.assert_allclose(list(rows.values()), measured["unitary_references"], atol=1e-10)
            key, = [n for n in measured if n.endswith("_bands") and list(measured[n]) == [53,54,55,56]]
            matrices = measured[key.replace("_bands","_unitary_matrices")]
            chi = np.trace(matrices, axis1=1, axis2=2)
            match = decompose_characters(chi, rows, atol=1e-5)
            self.assertEqual(match.multiplicities, {"r3": 1})
            self.assertLess(match.residual, 1e-8)
            partial = np.trace(matrices[:, :2, :2], axis1=1, axis2=2)
            self.assertFalse(decompose_characters(partial, rows, atol=1e-5).valid)

    def test_mn3sn_rotated_moments_shifted_origin_and_nontrivial_fractional_k(self):
        cfg = json.loads(EXAMPLE.read_text())
        cell = Structure(**cfg["structure"])
        cell = replace(cell, fractional_positions=np.array(cell.fractional_positions) + [.1224,.183,.031])
        rotation = Rotation.from_rotvec([.4,.15,-.22]).as_matrix()
        moments = np.array(cfg["magnetic_moments"]) @ rotation.T
        info, (table,) = spin_space_references(cell, moments, [[0,0,.23]], include_matrices=True)
        self.assertEqual(info["ssg_number"], "194.1.6.1.P")
        self.assertEqual(info["magnetic_space_group"]["bns_number"], "2.4")
        self.assertEqual(table.report["irssg_kname"], "DT")
        self.assertLess(max(r["group_error"] for r in table.report["corepresentations"]), 1e-8)

    def test_collinear_antiferromagnet_general_k_has_type_c_full_spinor_pair(self):
        cell = Structure([[2.,.1,0],[.5,2.3,.2],[.3,.33,3.1]], [[.13,.26,.18],[-.13,-.26,-.18]], ("X","X"))
        # Two s orbitals of opposite spin have the same exchange energy.
        def project(columns):
            orbitals = OrbitalData(np.eye(4)[:, columns], np.zeros(len(columns)), None,
                                   np.arange(1, len(columns)+1), spin="spinor")
            return analyze_orbitals(orbitals, cell=cell, ao_labels=[AOLabel(i,"X",0,1,0) for i in range(2)],
                kpoint_fractional=[.123,.15,.16], overlap=np.eye(4), magnetic_moments=[[0,0,1],[0,0,-1]],
                hamiltonian_ry=np.diag([0,1,1,0]), bands=[list(orbitals.band_numbers)],
                spin_space={"include_matrices": True})
        result = project([0, 3])
        self.assertEqual(result["spin_space_group"]["ssg_number"], "2.1.2.1.L")
        corep, = result["spin_space_table"]["corepresentations"]
        self.assertEqual((corep["irssg"],corep["wigner_type"]), ("GP1GP2", "c"))
        space, = result["subspaces"]
        self.assertEqual(space["irssg_multiplicities"], {"GP1GP2": 1})
        for op in space["operations"]:
            self.assertEqual(len(op["matrix_real"]), 2)
            self.assertEqual("character_real" in op, not op["antiunitary"])
        with self.assertRaisesRegex(ValueError, "not closed"):
            project([0])

    def test_noncoplanar_triclinic_structure_has_one_unitary_irrep(self):
        cell = Structure([[3.,0,0],[.6,4,.2],[.3,.33,3.1]],
                         [[.13,.26,.18],[.34,.26,.61],[.53,.78,.19]], ("X","Y","Z"))
        info, (ref,) = spin_space_references(cell, np.eye(3), [[.123,.246,.32]])
        self.assertEqual(info["ssg_number"], "1.1.1.1")
        self.assertEqual(ref.report["antiunitary_order"], 0)
        self.assertEqual(ref.report["corepresentations"][0]["irssg"], "GP1")
