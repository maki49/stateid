"""Optional integration test against actual restricted PySCF TDA roots."""
from importlib.util import find_spec
import unittest
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose

from stateid.io.pyscf import read_pyscf_tda
from stateid.models import TDAData
from stateid.pyscf_exciton import analyze_pyscf_tda
from stateid.workflows import analyze_exciton


@unittest.skipUnless(find_spec("pyscf") and find_spec("spgrep"), "requires PySCF and spgrep")
class PySCFExcitonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pyscf import lib
        from pyscf.pbc import gto, scf
        from pyscf.pbc.tdscf.krhf import TDA

        # Offset the atom from the origin. A fourfold operation about y
        # now has both a fractional translation and a p_x/p_z rotation.
        with lib.with_omp_threads(1):
            cell = gto.Cell(atom="He 0.32 0.27 0.51", a=np.diag([5., 4., 5.]),
                            unit="Angstrom", basis={"He": [[0, [1.6, 1]], [1, [0.7, 1]]]},
                            precision=1e-9, verbose=0).build()
            kpts = cell.make_kpts([1, 3, 1], wrap_around=True)
            mf = scf.KRHF(cell, kpts, exxdiv=None).density_fit().run(conv_tol=1e-11)
            cls.td = TDA(mf, kshift_lst=[2]).run(nstates=9, conv_tol=1e-10)

    def test_paired_orbital_gauge_and_total_state(self):
        from pyscf import lib

        td, mf = self.td, self.td._scf
        rng = np.random.default_rng(12)
        phases = np.exp(2j * np.pi * rng.random(np.shape(mf.mo_occ)))
        coeff = [c * v for c, v in zip(mf.mo_coeff, phases)]
        # kshift 2 at k_y=(0,1/3,-1/3) links electron rows (1,2,0).
        partner = [1, 2, 0]
        rotated_roots = []
        for x, y in td.xy[0]:
            rotated_roots.append(([a * phases[k, 0] * phases[e, 1:].conj()
                                   for k, (a, e) in enumerate(zip(x, partner))], y))
        with lib.with_omp_threads(1), patch.object(mf, "mo_coeff", coeff), patch.object(td, "xy", [rotated_roots]):
            report = analyze_pyscf_tda(td, kshift=2, roots=[[1, 2], [3]], scope="total_state")
        assert_allclose(report["q_fractional"], [0, 1/3, 0])
        self.assertEqual(report["electron_k_indices"], partner)
        assert_allclose(report["reference_characters"], [[1, 0]] * 8, atol=1e-8)
        for subspace, doublet in zip(report["subspaces"], [True, False]):
            for op in subspace["operations"]:
                rot = np.asarray(op["rotation_fractional"])
                expected = rot[0, 0] + rot[2, 2] if doublet else 1.
                assert_allclose(op["character"], [expected, 0], atol=1e-8)

    def test_incomplete_doublet_and_missing_sector(self):
        from pyscf import lib

        with lib.with_omp_threads(1), self.assertRaisesRegex(ValueError, "subspace is not closed"):
            analyze_pyscf_tda(self.td, kshift=2, roots=[[1]])
        with self.assertRaisesRegex(ValueError, "kshift"):
            analyze_pyscf_tda(self.td, kshift=1, roots=[[1, 2]])

    def test_reader_preserves_root_numbers_and_partial_convergence(self):
        from pyscf import lib

        flags = np.ones(9, dtype=bool)
        flags[2] = False
        with lib.with_omp_threads(1), patch.object(self.td, "converged", [flags]):
            frame = read_pyscf_tda(self.td, kshift=2)
            self.assertIsInstance(frame, TDAData)
            expected = np.sqrt(2.) * np.concatenate([a.ravel() for a in self.td.xy[0][0][0]])
            assert_allclose(frame.data.x[:, 0], expected)
            self.assertEqual(frame.electron_k_indices.tolist(), [1, 2, 0])
            report = analyze_exciton(frame, roots=[[1, 2]])
            self.assertEqual(report["subspaces"][0]["roots"], [1, 2])
            with self.assertRaisesRegex(ValueError, "did not converge"):
                analyze_exciton(frame, roots=[[3]])
