from dataclasses import replace
from pathlib import Path
from shutil import copytree
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import block_diag

from stateid.io import AbacusReader, read_abacus_velocity, read_pyabacus_velocity
from stateid.magnetism import band_moments
from stateid.models import LRData, TDAData
from stateid.workflows import analyze_exciton_zeeman


H3 = Path(__file__).parent / "fixtures/zeeman_h3"


def gamma_frame(x, virtual, nbands):
    rows = np.array([(0, 0, 0, 0, a) for a in virtual])
    data = LRData(x, None, np.ones(x.shape[1]), rows, "TDA")
    return TDAData(data, "singlet", np.zeros((1, 3)), np.ones(1), ((np.eye(nbands),),),
                   np.eye(nbands)[None], (1,), {0: (range(1), virtual)})


def complex_unitary(rng, n):
    return np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]


class OrbitalMomentTests(unittest.TestCase):
    def test_three_levels_nonzero_transition_and_energy_shift(self):
        # Only band 1 mediates the optical 0 -> 2 magnetic dipole.
        e = np.array([0., 2., 5.])
        v = np.zeros((3, 3, 3), complex)
        v[:, 0, 1] = [1, -1j, 0]
        v[:, 1, 2] = [0, 3, 0]
        v[:, 0, 2] = [0, 0, 2j]
        v += v.conj().swapaxes(-1, -2)
        m = band_moments(e, v)
        assert_allclose(m.magnetic_mu_b[2].diagonal(), [1, 1, 0])
        self.assertAlmostEqual(m.magnetic_mu_b[2, 0, 2], -0.25j)
        self.assertAlmostEqual(m.electric_ea0[2, 0, 2], 0.4)
        subset = band_moments(e + 42, v, bands=[2, 0])
        assert_allclose(subset.magnetic_mu_b, m.magnetic_mu_b[:, [2, 0]][:, :, [2, 0]])

        phase = np.exp(0.73j)
        frame = gamma_frame(np.array([[phase]]), range(2, 3), 3)
        result = analyze_exciton_zeeman(frame, e[None, None], v[None, None], roots=[1])
        assert_allclose(result.slopes, [1])
        self.assertIsNone(result.g_magnitude)
        self.assertIsNone(result.g_factor)
        self.assertAlmostEqual(result.magnetic_transition_mu_b[2, 0], -0.25j * phase * np.sqrt(2))
        self.assertAlmostEqual(result.electric_transition_ea0[2, 0], 0.4 * phase * np.sqrt(2))

    def test_negative_g_root_and_degenerate_band_gauges(self):
        # E1 couples x and y to two degenerate empty bands. A remote band
        # reverses their orbital response, giving Z_xy = +3i.
        e = np.array([[[-1., 0., 0., 1.]]])
        v = np.zeros((3, 4, 4), complex)
        v[0, 0, 1] = v[1, 0, 2] = 1
        v[0, 1, 3] = v[1, 2, 3] = 2
        v += v.conj().swapaxes(-1, -2)
        frame = gamma_frame(np.eye(2), range(1, 3), 4)
        result = analyze_exciton_zeeman(frame, e, v[None, None], roots=[1, 2])
        assert_allclose(result.slopes, [-3, 3])
        assert_allclose(result.circular_strengths, 2*np.eye(2), atol=1e-14)
        self.assertAlmostEqual(result.g_factor, -6.)
        self.assertAlmostEqual(result.g_magnitude, 6.)

        rng = np.random.default_rng(811)
        occ = np.exp(.45j)
        virt, roots = complex_unitary(rng, 2), complex_unitary(rng, 2)
        rotation = block_diag(occ, virt, np.exp(.27j))
        x = occ * virt.conj().T @ roots
        rotated = replace(frame, orbital_coefficients=((rotation,),), data=replace(frame.data, x=x))
        changed = analyze_exciton_zeeman(rotated, e, (rotation.conj().T @ v @ rotation)[None, None],
                                         roots=[1, 2])
        assert_allclose(changed.moment_mu_b, roots.conj().T @ result.moment_mu_b @ roots, atol=1e-14)
        assert_allclose(changed.electric_transition_ea0, result.electric_transition_ea0 @ roots)
        assert_allclose(changed.circular_strengths, result.circular_strengths, atol=1e-14)
        self.assertAlmostEqual(changed.g_factor, -6.)

        v[0, 0, 1] = v[0, 1, 0] = 0.5
        mixed = analyze_exciton_zeeman(frame, e, v[None, None], roots=[1, 2])
        self.assertIsNone(mixed.g_factor)
        self.assertAlmostEqual(mixed.g_magnitude, 7.)

    def test_time_reversed_finite_q_and_diagonal_weighting(self):
        points = np.array([[0, 0, 0], [1/3, 0, 0], [-1/3, 0, 0]])
        e = np.tile([-1., 1.], (1, 3, 1))
        v = np.zeros((1, 3, 3, 2, 2), complex)
        v[0, 1, :, 0, 1] = [1, -1j, 0]
        v[0, 1, :, 1, 0] = [1, 1j, 0]
        v[0, 2] = -v[0, 1].conj()
        # At the three k points both bands have m_z = 0, +1, -1 respectively.
        x = np.array([[.5j], [np.sqrt(.75)], [0.]])
        rows = np.array([(k, 0, 0, 0, 1) for k in range(3)])
        data = LRData(x, None, np.ones(1), rows, "TDA")
        frame = TDAData(data, "singlet", points, np.ones(3)/3, ((np.eye(2),)*3,),
                        np.tile(np.eye(2), (3, 1, 1)), (1,), {0: (range(1), range(1, 2))},
                        unreduced=True, q_fractional=points[1], electron_k_indices=[1, 2, 0])
        reverse = replace(frame, q_fractional=points[2], electron_k_indices=[2, 0, 1],
                          data=replace(data, x=x[[0, 2, 1]].conj()))
        forward = analyze_exciton_zeeman(frame, e, v, roots=[1])
        backward = analyze_exciton_zeeman(reverse, e, v, roots=[1])
        assert_allclose(forward.slopes, [-.25 + 2*.75])
        assert_allclose(backward.slopes, -forward.slopes)
        self.assertIsNone(forward.g_factor)

    def test_finite_q_open_shell_against_explicit_product_matrix(self):
        rng = np.random.default_rng(370)
        points = np.array([[0, 0, 0], [1/3, 0, 0], [-1/3, 0, 0]])
        partner = np.array([1, 2, 0])
        e = np.tile([-1., -1., 1., 1., 3.], (2, 3, 1))
        v = rng.normal(size=(2, 3, 3, 5, 5)) + 1j * rng.normal(size=(2, 3, 3, 5, 5))
        v += v.conj().swapaxes(-1, -2)
        rows = np.array([(k, s, i, s, a) for s in range(2) for k in range(3)
                         for i in range(2) for a in range(2, 4)])
        x = complex_unitary(rng, len(rows))[:, :2]
        permutation = rng.permutation(len(rows))
        data = LRData(x[permutation], None, np.ones(2), rows[permutation], "TDA")
        frame = TDAData(data, "openshell", points, np.ones(3)/3, ((np.eye(5),)*3,)*2,
                        np.tile(np.eye(5), (3, 1, 1)), (2, 2), {s: (range(2), range(2, 4)) for s in range(2)},
                        unreduced=True, q_fractional=points[1], electron_k_indices=partner)
        axis = np.array([1., -2., 3.])
        result = analyze_exciton_zeeman(frame, e, v, roots=[1, 2], direction=axis)
        self.assertIsNone(result.electric_transition_ea0)
        self.assertIsNone(result.magnetic_transition_mu_b)
        self.assertIsNone(result.g_factor)

        def projected(spin, k, bands):
            matrix = np.zeros((2, 2), complex)
            for i, n in enumerate(bands):
                for j, m in enumerate(bands):
                    for p in set(range(5)) - set(bands):
                        vector = np.cross(v[spin, k, :, n, p], v[spin, k, :, p, m])
                        matrix[i, j] += vector @ axis / (1j * (e[spin, k, p] - e[spin, k, n]))
            return matrix / np.linalg.norm(axis)

        matrices = []
        for spin in range(2):
            for k, electron in enumerate(partner):
                hole = projected(spin, k, [0, 1])
                particle = projected(spin, electron, [2, 3])
                matrices.append(np.kron(hole.T, np.eye(2)) - np.kron(np.eye(2), particle))
        explicit = x.conj().T @ block_diag(*matrices) @ x
        assert_allclose(result.slopes, np.linalg.eigvalsh(explicit))
        assert_allclose(result.eigenvectors.conj().T @ explicit @ result.eigenvectors,
                        np.diag(result.slopes), atol=1e-13)
        with self.assertRaisesRegex(ValueError, "pair|weights"):
            analyze_exciton_zeeman(replace(frame, weights=[.2, .3, .5]), e, v, roots=[1, 2])

    def test_invalid_bands_or_roots(self):
        e = np.array([0., 1., 1.])
        v = np.zeros((3, 3, 3))
        with self.assertRaisesRegex(ValueError, "cuts"):
            band_moments(e, v, bands=[0, 1])
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            band_moments([0., .9e-8, 1.8e-8], v)
        with self.assertRaisesRegex(ValueError, "Hermitian"):
            band_moments(e, np.triu(np.ones_like(v)))
        with self.assertRaisesRegex(ValueError, "finite"):
            band_moments([0, np.nan, 1], v)

        frame = gamma_frame(np.eye(2), range(1, 3), 3)
        def run(calculation=frame, roots=(1, 2), **kwargs):
            return analyze_exciton_zeeman(calculation, e[None, None], v[None, None], roots=roots, **kwargs)

        with self.assertRaisesRegex(ValueError, "degeneracy"):
            run(roots=[1])
        with self.assertRaisesRegex(ValueError, "multiplet"):
            run(replace(frame, data=replace(frame.data, energies_ev=[1, 1.001])))
        with self.assertRaisesRegex(ValueError, "orthonormal"):
            run(replace(frame, data=replace(frame.data, x=np.array([[1, 1], [0, 0]]))))
        with self.assertRaisesRegex(ValueError, "converge"):
            run(replace(frame, data=replace(frame.data, converged=[True, False])))
        with self.assertRaisesRegex(ValueError, "nonzero"):
            run(direction=[0, 0, 0])
        with self.assertRaisesRegex(NotImplementedError, "TDA"):
            run(replace(frame, data=replace(frame.data, y=np.zeros((2, 2)))))
        self.assertIsNone(run(replace(frame, channel="triplet")).electric_transition_ea0)


class AbacusVelocityTests(unittest.TestCase):
    def setUp(self):
        self.frame = AbacusReader().read_tda(H3, channel="singlet")
        self.directory = H3 / "librpa.d"

    def test_native_fortran_order_units_and_optical_sign(self):
        e, v = read_abacus_velocity(self.directory, self.frame)
        scale = 27.211396 * 0.5291770
        self.assertAlmostEqual(v[0, 0, 0, 1, 0], 4.391584550304824j / scale)
        result = analyze_exciton_zeeman(self.frame, e, v, roots=[1, 2])
        # Each orthogonal empty-band velocity has this squared magnitude.
        strength = (4.391584550304824**2 + 3.562693325266793**2) / scale**2
        slope = strength / (0.708760287160984 - 0.088465263317777)
        assert_allclose(result.slopes, [-slope, slope])
        self.assertAlmostEqual(result.g_factor, 2*slope)
        # ABACUS trans_dipole prints <0|r|S>, with the opposite charge convention.
        assert_allclose(result.electric_transition_ea0[:2], [[.784811, .430969], [.430969, -.784811]],
                        atol=5e-7)
        assert_allclose(result.magnetic_transition_mu_b, 0.)

    def test_wrong_gauge_and_corrupted_export(self):
        rotated = replace(self.frame, orbital_coefficients=((-self.frame.orbital_coefficients[0][0],),))
        with self.assertRaisesRegex(ValueError, "gauge"):
            read_abacus_velocity(self.directory, rotated)
        with self.assertRaisesRegex(ValueError, "k order"):
            read_abacus_velocity(self.directory, replace(self.frame, kpoints_fractional=np.full((1, 3), .5)))
        with TemporaryDirectory() as tmp:
            copytree(self.directory, tmp, dirs_exist_ok=True)
            path = Path(tmp) / "velocity_matrix.txt"
            text = path.read_text()
            for broken in (text[:-80], text+"0 0\n", text.replace("  2  1  1", "  1  1  1"),
                           text.replace("4.3915845503048239", "nan", 1)):
                path.write_text(broken)
                with self.assertRaises(ValueError):
                    read_abacus_velocity(tmp, self.frame)


class PyabacusVelocityTests(unittest.TestCase):
    def setUp(self):
        reader = AbacusReader()
        self.frame = reader.read_tda(H3, channel="singlet")
        wfc = reader.read_wavefunctions(H3 / "OUT.stateid/wfk1_nao.txt")
        cell = self.frame.cell
        lattice = cell.lattice_angstrom / cell.bohr_to_angstrom
        self.ground = SimpleNamespace(
            lattice=lattice, sites=cell.fractional_positions @ lattice, symbols=cell.species,
            k=np.zeros((1, 3)), weights=np.ones(1), c=wfc.coefficients[None],
            e=wfc.energies_ry[None], occupations=wfc.occupations[None],
        )

    def test_ks_velocity_against_native_export(self):
        # Independent upper triangles from pyabacus-call f26e93b on the H3+ run.
        v = np.zeros((1, 3, 3, 3), complex)
        v[0, 0][np.triu_indices(3, 1)] = 1j * np.array([-.304978641131, .247415337807, 1.52481e-9])
        v[0, 1][np.triu_indices(3, 1)] = 1j * np.array([-.247415336550, -.304978642959, 8.01931e-10])
        v += v.conj().swapaxes(-1, -2)
        backend = SimpleNamespace(ks_velocity=Mock(return_value=v))
        with patch.dict("sys.modules", {"lr.velocity": backend}):
            e, velocity = read_pyabacus_velocity(self.ground, self.frame, method="semilocal", libxc="xc.so")
        backend.ks_velocity.assert_called_once_with(self.ground, method="semilocal", libxc="xc.so")
        native_e, native_v = read_abacus_velocity(H3 / "librpa.d", self.frame)
        assert_allclose(e, native_e, rtol=0, atol=3e-9)
        assert_allclose(velocity, native_v, rtol=0, atol=3e-8)
        result = analyze_exciton_zeeman(self.frame, e, velocity, roots=[1, 2])
        self.assertAlmostEqual(result.g_factor, .497267641458, places=10)

    def test_reuse_at_finite_q_preserves_k_order_and_intermediate_bands(self):
        g = self.ground
        g.k = np.array([[0., 0., 0.], [.5, 0., 0.]])
        g.weights = np.array([.5, .5])
        g.c = np.repeat(g.c, 2, axis=0)
        g.occupations = np.repeat(g.occupations, 2, axis=0)
        g.e = np.array([[-2., 0., 2.], [-2., 1., 5.]])
        data = LRData(np.array([[1.], [0.]]), None, np.ones(1),
                      np.array([[0, 0, 0, 0, 1], [1, 0, 0, 0, 1]]), "TDA")
        frame = replace(self.frame, data=data, weights=np.ones(2), kpoints_fractional=-g.k,
                        q_fractional=g.k[1], electron_k_indices=[1, 0], orbital_coefficients=(tuple(g.c),),
                        overlaps=np.repeat(self.frame.overlaps, 2, axis=0), windows={0: (range(1), range(1, 2))})
        # Only the electron at k=1 couples to band 2 outside the TDA window.
        v = np.zeros((2, 3, 3, 3), complex)
        v[1, :, 1, 2] = [1, -1j, 0]
        v[1, :, 2, 1] = v[1, :, 1, 2].conj()
        e, velocity = read_pyabacus_velocity(g, frame, velocity_au=v)
        self.assertTrue(np.shares_memory(velocity, v))
        result = analyze_exciton_zeeman(frame, e, velocity, roots=[1])
        assert_allclose(result.slopes, [-1.])
        with self.assertRaisesRegex(ValueError, "k order"):
            read_pyabacus_velocity(g, replace(frame, kpoints_fractional=g.k[::-1]), velocity_au=v)

    def test_mismatched_reference_or_velocity(self):
        v = np.zeros((1, 3, 3, 3), complex)
        for field, value, error in (
            ("c", -self.ground.c, "gauge"), ("sites", self.ground.sites + 1, "structure"),
            ("weights", [.5], "weights"), ("occupations", [[1., 1., 0.]], "occupations"),
            ("e", [[np.nan, 0., 1.]], "finite"),
        ):
            with self.subTest(field=field), patch.object(self.ground, field, value):
                with self.assertRaisesRegex(ValueError, error):
                    read_pyabacus_velocity(self.ground, self.frame, velocity_au=v)
        with self.assertRaisesRegex(NotImplementedError, "closed-shell"):
            read_pyabacus_velocity(self.ground, replace(self.frame, channel="openshell"), velocity_au=v)
        with self.assertRaisesRegex(ValueError, "method"):
            read_pyabacus_velocity(self.ground, self.frame, velocity_au=v, method="full")
        with self.assertRaisesRegex(ValueError, "shape"):
            read_pyabacus_velocity(self.ground, self.frame, velocity_au=v[None])
        v[0, 0, 0, 1] = 1j
        with self.assertRaisesRegex(ValueError, "Hermitian"):
            read_pyabacus_velocity(self.ground, self.frame, velocity_au=v)
