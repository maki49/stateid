from pathlib import Path
import runpy
import unittest

import numpy as np
from numpy.testing import assert_allclose

from stateid.qgt import (AOGeometry, BandWindow, TransitionWindow, ao_geometry_from_moments,
                         assemble_tda_response, bloch_gradient, differentiate_bands, project_kernel)
from stateid.realspace import RealSpaceMatrix
from stateid.workflows import analyze_analytic_exciton_qgt


example = runpy.run_path(str(Path(__file__).resolve().parents[1] / "examples/exciton_qgt.py"))
Model = example["Model"]


class AnalyticQGTTests(unittest.TestCase):
    def test_real_space_moments_vs_explicit_bloch_derivatives(self):
        rng = np.random.default_rng(91)
        lattice = np.array([[2., .1, .2], [0, 2.4, .2], [.3, .1, 2.]])
        r = rng.random((5,3)) @ lattice
        translations = np.array([[0,0,0], [1,0,0], [-1,1,0]])
        images = rng.normal(size=(3,5,2)) + 1j*rng.normal(size=(3,5,2))
        blocks = {}
        for l, left in enumerate(translations):
            local = r - left @ lattice
            for n, right in enumerate(translations):
                key = tuple(right-left)
                op = blocks.setdefault(key, np.zeros((13,2,2), complex))
                weights = np.column_stack((np.ones(len(r)), local,
                                           (local[:,:,None]*local[:,None,:]).reshape(len(r),9)))
                op += np.einsum("pa,pi,pb->iab", images[l].conj(), weights, images[n])
        operators = [RealSpaceMatrix(np.array(list(blocks)), np.asarray(list(blocks.values()))[:,i].reshape(-1,4), 2)
                     for i in range(13)]
        k = np.array([.27, .04, -.13])
        axes = np.array([[1., 0, 0], [0, .6, .8]])
        ao = ao_geometry_from_moments(operators[0], operators[1:4],
                                      np.array(operators[4:],object).reshape(3,3), k, lattice, axes)
        shift = (translations @ lattice)[:,None,:] - r
        phase = np.exp(1j*shift @ (k @ (2*np.pi*np.linalg.inv(lattice).T)))
        u = np.einsum("rp,rpa->pa", phase, images)
        du = 1j*np.einsum("rp,rpi,rpa->ipa", phase, shift @ axes.T, images)
        b = u.conj().T @ du
        assert_allclose(ao.overlap, u.conj().T @ u, atol=3e-13)
        assert_allclose(ao.connection, b, atol=3e-13)
        assert_allclose(ao.overlap_gradient, b + b.conj().transpose(0,2,1), atol=3e-13)
        assert_allclose(ao.derivative_gram, du.conj().transpose(0,2,1)[:,None] @ du[None], atol=5e-13)
        folded = RealSpaceMatrix([[0,0,0]], [[1]], 1, representation="gamma_folded")
        with self.assertRaisesRegex(ValueError, "resolved R"):
            bloch_gradient(folded, np.zeros(3), lattice)

    def test_dC_in_nonorthogonal_AOs_in_physical_parallel_gauge(self):
        model = Model()
        k = model.center.copy()
        e, c, dh, ao = model.orbital(k, True)
        band = differentiate_bands(e, c, dh, ao, [1])
        u0 = model.orbital(k)[2][:,1]
        for i in (0,1):
            step = 1e-5*np.eye(3)[i]
            def aligned(q):
                e, c, wave = model.orbital(q)
                phase = np.vdot(u0, wave[:,1])
                return c[:,1]*phase.conj()/abs(phase), e[1]
            cp, ep = aligned(k+step)
            cm, em = aligned(k-step)
            assert_allclose((cp-cm)/(2e-5), band.derivative.coefficients[i,:,0], atol=1e-8)
            assert_allclose((ep-em)/(2e-5), band.derivative.energy[i,0,0], atol=1e-8)
        assert_allclose(band.derivative.connection, 0., atol=1e-14)
        n = 2
        s = np.eye(n)
        geo = AOGeometry(s, np.zeros((1,n,n)), np.zeros((1,n,n)), np.zeros((1,1,n,n)))
        splitting = np.array([[[.1, .2j], [-.2j, -.7]]])
        d = differentiate_bands([1.,1.], s, splitting, geo, [1,0])
        assert_allclose(d.derivative.energy, splitting[:,::-1,::-1])
        with self.assertRaisesRegex(ValueError, "degeneracy"):
            differentiate_bands([1.,1.], s, splitting, geo, [0])
        with self.assertRaisesRegex(ValueError, "complete"):
            differentiate_bands([1.], s[:,:1], splitting, geo, [0])

    def test_outside_ao_variance_and_inconsistent_metric(self):
        ao = AOGeometry([[1]], np.zeros((1,1,1)), np.array([[[-2j]]]), np.array([[[[7.]]]]))
        c = differentiate_bands([2.], [[1]], [[[0]]], ao, [0])
        assert_allclose(c.derivative.coefficients, 2j)
        assert_allclose(c.derivative.external_gram, 3.)
        block = TransitionWindow(BandWindow(np.array([0.]), np.ones((1,1))), c)
        for solver in ("sum","sternheimer"):
            t = analyze_analytic_exciton_qgt([[2.]], [[[0.]]], [block], solver=solver)
            assert_allclose(t.tensor, 3.)
        bad = AOGeometry([[1]], np.ones((1,1,1)), ao.connection, ao.derivative_gram)
        with self.assertRaisesRegex(ValueError, r"B\+B"):
            differentiate_bands([2.], [[1]], [[[0]]], bad, [0])

    def test_both_legs_match_independent_finite_difference_to_second_order(self):
        model = Model()
        for eta in (0., .5, 1.):
            expected = model.analytic(eta).tensor
            self.assertGreater(abs(expected[0,1,0,0].imag), .01)
            errors = [np.max(abs(model.finite(h, eta).tensor - expected)) for h in (.01,.005,.0025)]
            assert_allclose(np.array(errors[:-1])/errors[1:], 4., rtol=.025)
            assert_allclose(model.analytic(eta, solver="sternheimer").tensor, expected, atol=2e-13)

    def test_partial_spectrum_and_covariant_derivative(self):
        model = Model()
        blocks = []
        for k in model.relative:
            v = differentiate_bands(*model.orbital(k, True), [0])
            c = differentiate_bands(*model.orbital(k+model.center, True), [1,2])
            blocks.append(TransitionWindow(v, c))
        a, da = assemble_tda_response(blocks, *model.kernel(model.center))
        e, x = np.linalg.eigh(a)
        kwargs = dict(roots=[1,2], eigenpairs=(e,x))
        full = analyze_analytic_exciton_qgt(a, da, blocks, **kwargs)
        partial = dict(roots=[1,2], eigenpairs=(e[:2],x[:,:2]))
        direct = analyze_analytic_exciton_qgt(a, da, blocks, solver="sternheimer", **partial)
        assert_allclose(direct.tensor, full.tensor, atol=4e-13)
        from scipy.linalg import block_diag
        g = np.array([block_diag(*(b.conduction.derivative.connection[i] for b in blocks))
                      for i in range(2)])
        cov = analyze_analytic_exciton_qgt(a, da+g@a-a@g, blocks, covariant=True, **kwargs)
        assert_allclose(cov.tensor, full.tensor, atol=5e-13)
        with self.assertRaisesRegex(ValueError, "complete spectrum"):
            analyze_analytic_exciton_qgt(a, da, blocks, **partial)
        with self.assertRaisesRegex(ValueError, "degeneracy"):
            analyze_analytic_exciton_qgt(a, da, blocks, gap_atol=100., solver="sternheimer", **partial)
        f = np.eye(4)[:, :2]
        df = np.ones((2,4,2))*.1
        w = np.arange(4)
        dw = np.ones((2,4))
        ref = project_kernel(f,df,np.diag(w),np.array([np.diag(row) for row in dw]))
        for got, expected in zip(project_kernel(f,df,w,dw), ref):
            assert_allclose(got, expected)

    def test_abacus_rpa_against_native_mmn_and_direct_density_kernel(self):
        case = example["AbacusH2"](Path(__file__).parent / "fixtures/qgt_h2/response")
        analytic = case.analytic().tensor.item().real
        self.assertAlmostEqual(analytic, 9.13294332, places=7)
        for n in range(len(case.data["q"])):
            energies, blocks = case.sector(n)
            assert_allclose(energies, case.data["energies"][n], atol=1e-12, rtol=0)
            x = np.asarray([block.x.item() for block in blocks])
            self.assertAlmostEqual(abs(np.vdot(x, case.data["x"][n,:,0])), 1., places=12)
        errors = [abs(case.finite(i).tensor.item()-analytic) for i in range(4)]
        assert_allclose(np.array(errors[:-1])/errors[1:], 4., rtol=.13)
        self.assertLess(errors[-1], .0013)

    def test_exactly_degenerate_exciton_group_rotates_covariantly(self):
        energies = np.array([1., 1., 3.])
        zeros = np.zeros((2, 3, 3))
        ao = AOGeometry(np.eye(3), zeros, zeros, np.zeros((2,2,3,3)))
        c = differentiate_bands(energies, np.eye(3), zeros, ao, [0,1,2])
        block = TransitionWindow(BandWindow([0.], [[1.]]), c)
        da = np.array([[[0,0,1j],[0,0,2],[-1j,2,0]], [[0,0,2],[0,0,1j],[2,-1j,0]]])
        a = np.diag(energies)
        qgt = analyze_analytic_exciton_qgt(a, da, [block], roots=[1,2])
        u = np.array([[1,1j],[1j,1]]) / np.sqrt(2)
        rotated = np.eye(3, dtype=complex)
        rotated[:2,:2] = u
        for solver in ("sum", "sternheimer"):
            result = analyze_analytic_exciton_qgt(a, da, [block], roots=[1,2], solver=solver,
                                                  eigenpairs=(energies, rotated))
            assert_allclose(result.tensor, u.conj().T @ qgt.tensor @ u, atol=1e-13)
        with self.assertRaisesRegex(ValueError, "degeneracy"):
            analyze_analytic_exciton_qgt(a, da, [block], roots=[1])
