from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from numpy.testing import assert_allclose

from stateid.io import read_mmn
from stateid.models import LRData, Structure, TDAData
from stateid.qgt import BandLinks, exciton_overlap, finite_difference_qgt
from stateid.qgt.overlaps import TransitionBlock
from stateid.workflows import analyze_exciton_qgt


FIXTURE = Path(__file__).parent / "fixtures/qgt_h2"


def hydrogen():
    with np.load(FIXTURE / "sectors.npz", allow_pickle=False) as z:
        frames = []
        cell = Structure(np.eye(3) * (8 * .529177210903),
                         np.array([[3.239579014303, 4, 4], [4.760420985697, 4, 4]]) / 8,
                         ("H", "H"))
        for i, q in enumerate(z["q"]):
            data = LRData(z["x"][i], None, z["energies_ev"][i], z["transitions"], "TDA")
            frames.append(TDAData(data, "singlet", z["kpoints"], z["weights"],
                                  (tuple(z["coefficients"]),), z["overlaps"], (1,),
                                  {0: (range(1), range(1, 2))}, cell=cell, unreduced=True,
                                  q_fractional=q, electron_k_indices=z["electrons"][i]))
        return frames, read_mmn(FIXTURE / "h2.mmn", kpoints_fractional=z["kpoints"],
                                band_indices=range(2))


class FiniteQGTTests(unittest.TestCase):
    def test_native_mmn_order_images_and_excluded_bands(self):
        frames, links = hydrogen()
        left, right = frames[0].kpoints_fractional[:2]
        m = links.between(left, right, range(2), range(2))
        self.assertAlmostEqual(m[1, 0], .210651261634 + .118576371091j)
        self.assertAlmostEqual(m[0, 1], -.218198927898 - .122540798338j)
        wrapped = links.between(right, 2 * right, [1], [0])
        self.assertAlmostEqual(wrapped.item(), .244597779994 + .148753199484j)
        with self.assertRaisesRegex(ValueError, "missing band link"):
            links.between(right, -right, [1], [0])
        reverse = BandLinks([left, right], [3, 7], {(0, 1, 0, 0, 0): m})
        assert_allclose(reverse.between(right, left, [7], [3]), m[:1, 1:].conj().T)
        assert_allclose(reverse.between(left, left, [0, 1], [1]), [[0], [1]])
        with self.assertRaisesRegex(ValueError, "absent"):
            reverse.between(right, left, [2], [7])

    def test_bad_mmn(self):
        text = (FIXTURE / "h2.mmn").read_text()
        (frame, *_), _ = hydrogen()
        with TemporaryDirectory() as directory:
            path = Path(directory) / "bad.mmn"
            for broken in (text[:-55], text + "0 0\n", text.replace("    1    3", "    1    2", 1),
                           text.replace("-0.471795700967", "nan", 1)):
                path.write_text(broken)
                with self.assertRaises(ValueError):
                    read_mmn(path, kpoints_fractional=frame.kpoints_fractional, band_indices=[0, 1])

    def test_real_abacus_rpa_and_reordered_transitions(self):
        (center, plus, minus), links = hydrogen()
        def analyze(c, p, m, **options):
            return analyze_exciton_qgt(c, [(m, p)], steps_fractional=[[1/3, 0, 0]],
                                       band_links=links, **options)
        value = analyze(center, plus, minus)
        self.assertAlmostEqual(value.metric.item().real, 6.67671049, places=7)
        # Independent real-space quadrature of the same NSCF wavefunctions.
        self.assertAlmostEqual(value.metric.item().real, 6.67377611605, delta=.01)
        self.assertEqual(value.curvature.item(), 0.)
        data = replace(plus.data, x=plus.data.x[::-1] * np.exp(.3j),
                       transitions=plus.data.transitions[::-1])
        assert_allclose(analyze(center, replace(plus, data=data), minus).tensor, value.tensor)
        cart = analyze(center, plus, minus, coordinates="cartesian")
        assert_allclose(cart.tensor, value.tensor * (center.cell.lattice_angstrom[0, 0]/(2*np.pi))**2)
        with self.assertRaisesRegex(ValueError, "different band gauges"):
            cs = tuple(-c for c in plus.orbital_coefficients[0])
            analyze(center, replace(plus, orbital_coefficients=(cs,)), minus)
        with self.assertRaisesRegex(ValueError, "central-difference step"):
            analyze(center, minus, plus)
        with self.assertRaisesRegex(ValueError, "degeneracy"):
            analyze(center, plus, minus, gap_atol_ev=1.)

    def test_both_legs_and_distinct_root_gauges(self):
        rng = np.random.default_rng(4)
        def unitary(n):
            return np.linalg.qr(rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n)))[0]
        point = np.zeros(3)
        target = np.array([.25, 0, 0])
        v, c, a, b = (unitary(2) for _ in range(4))
        from scipy.linalg import block_diag
        links = BandLinks([point, target], range(4), {(0, 1, 0, 0, 0): block_diag(v, c)})
        x = unitary(4)[:, :2]
        def block(hole, electron, amplitudes):
            return [TransitionBlock(0, hole, electron, range(2), range(2,4),
                                    amplitudes.reshape(2,2,2))]
        got = exciton_overlap(block(target, point, x@a), block(point, target, x@b), [links])
        want = a.conj().T @ x.conj().T @ np.kron(v.T, c) @ x @ b
        assert_allclose(got, want, atol=1e-14)

    def test_nonabelian_projectors_and_curvature_sign(self):
        # First column is a two-level Bloch sphere, second is constant.
        def frames(h):
            result = {}
            for node, (x, y) in enumerate(((0,0), (h,0), (0,h))):
                for sign in (-1, 1):
                    angle = np.pi/4 + sign*x
                    a = [np.cos(angle), np.sin(angle)*np.exp(2j*sign*y), 0]
                    result[sign*node] = np.column_stack((a, [0,0,1]))
            return result
        errors = []
        for h in (.04, .02, .01):
            u = frames(h)
            calc = lambda: finite_difference_qgt(lambda a,b: u[a].conj().T @ u[b], [h,h])
            original = calc()
            errors.append(abs(original.curvature[0,1,0,0] + 2.))
            assert_allclose(original.metric[0,0], np.diag([1,0]), atol=.001)
            rng = np.random.default_rng(9)
            gauges = {n: np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
                      for n in u}
            u = {n: v @ gauges[n] for n,v in u.items()}
            assert_allclose(calc().tensor, gauges[0].conj().T @ original.tensor @ gauges[0], atol=2e-11)
        assert_allclose(np.array(errors[:-1])/errors[1:], 4, rtol=.02)
