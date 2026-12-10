"""Magnetic little groups checked against analytic spin and translation algebra."""
from dataclasses import replace
import importlib.util
import unittest

import numpy as np
from numpy.testing import assert_allclose

from stateid.models import AOLabel, BasisConvention, OrbitalData, Structure
from stateid.symmetry.magnetic import analyze_magnetic_subspace, magnetic_spinor_reference
from stateid.workflows import analyze_orbitals

HAS_SYMMETRY = all(importlib.util.find_spec(m) for m in ("spglib", "spgrep"))
I3 = np.eye(3, dtype=int)
J = np.array([[0., -1.], [1., 0.]])
TRICLINIC = np.array([[3., 0., 0.], [.27, 4., 0.], [.32, .61, 5.]])


def s_inputs(cell, c, energies, moments, *, k=(0., 0., 0.), spin="spinor", basis=BasisConvention()):
    orbitals = OrbitalData(c, np.array(energies), None, np.arange(1, len(energies) + 1),
                           spin=spin, basis_convention=basis)
    return dict(cell=cell, orbitals=orbitals, ao_labels=[
        AOLabel(i, element, 0, 1, 0) for i, element in enumerate(cell.species)],
        overlap=np.eye(c.shape[0]), kpoint_fractional=k, magnetic_moments=moments)


@unittest.skipUnless(HAS_SYMMETRY, "optional spinor symmetry backend")
class MagneticTests(unittest.TestCase):
    def test_kramers_pair_complex_metric_and_independent_band_gauge(self):
        ref = magnetic_spinor_reference(I3, [I3, I3], np.zeros((2, 3)), [0, 1], np.zeros(3))
        # Start in an orthonormal frame. F changes the AO basis, U mixes bands independently.
        f = np.array([[1.5, .2j], [.1 + .2j, 1.]])
        u = np.array([[1., 1j], [1j, 1.]]) / np.sqrt(2)
        s, c = f.conj().T @ f, np.linalg.solve(f, u)
        ops = [np.eye(2), np.linalg.solve(f, J @ f.conj())]
        reps, match, counts, _, _ = analyze_magnetic_subspace(c, ops, ref, s)
        self.assertEqual(list(match.multiplicities.values()), [2])
        self.assertEqual(list(counts.values()), [1])
        self.assertEqual(ref.coreps[next(iter(counts))].wigner_type, "b")
        d = reps[1].matrix
        assert_allclose(d, u.conj().T @ J @ u.conj(), atol=1e-12)
        assert_allclose(d @ d.conj(), -np.eye(2), atol=1e-12)
        with self.assertRaisesRegex(ValueError, "not closed"):
            analyze_magnetic_subspace(c[:, :1], ops, ref, s)
        with self.assertRaisesRegex(ValueError, "metric"):
            analyze_magnetic_subspace(c, [ops[0], J], ref, s)

    def test_quarter_turn_wigner_pair_and_unitary_only_off_trim(self):
        c4 = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        powers = np.array([np.linalg.matrix_power(c4, n) for n in range(4)])
        rotations = np.concatenate([powers, powers])
        for k, n_anti, expected in [([0, 0, 0], 4, "c"), ([0, 0, .23], 0, None)]:
            ref = magnetic_spinor_reference(I3, rotations, np.zeros((8, 3)),
                                           [0] * 4 + [1] * 4, k)
            reps, _, counts, _, law = analyze_magnetic_subspace(
                np.eye(2), ref.spin_matrices, ref, np.eye(2))
            self.assertEqual(sum(ref.group.time_reversals), n_anti)
            self.assertEqual({ref.coreps[key].wigner_type for key in counts}, {expected})
            self.assertEqual(len(counts), 1 if n_anti else 2)
            assert_allclose(np.sort(np.angle(np.linalg.eigvals(reps[1].matrix))),
                            [-np.pi / 4, np.pi / 4])
            assert_allclose(np.linalg.matrix_power(reps[1].matrix, 4), -np.eye(2), atol=1e-12)
            self.assertLess(law, 1e-12)

    def test_atomic_p_spin_orbit_splitting_and_double_group_parity(self):
        # L_i = i (e_i cross) on Cartesian p orbitals. Native order is z, -x, -y.
        axes = np.eye(3)
        orbitals = np.column_stack([axes[2], -axes[0], -axes[1]])
        pauli = (np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]))
        h = sum(np.kron(orbitals.T @ (1j * np.cross(axis, axes).T) @ orbitals, sigma / 2)
                for axis, sigma in zip(axes, pauli))
        energies, c = np.linalg.eigh(h)
        assert_allclose(energies, [-1., -1., .5, .5, .5, .5])
        inputs = s_inputs(Structure(I3, np.zeros((1, 3)), ("X",)), c, energies, [[0, 0, 0]])
        inputs["ao_labels"] = [AOLabel(0, "X", 1, 1, m) for m in (0, 1, -1)]
        r = analyze_orbitals(**inputs, bands=[[1, 2], [3, 4, 5, 6]], hamiltonian_ry=h)
        for dim, sub in zip([2, 4], r["subspaces"]):
            self.assertEqual(len(sub["irreps"]), 1)
            corep = r["representation_catalog"][next(iter(sub["irreps"]))]
            self.assertEqual((corep["dimension"], corep["wigner_type"]), (dim, "a"))
            parity = sub["operations"][sub["inversion_operation_indices"][0]]
            assert_allclose(parity["eigenvalues_real"], -np.ones(dim), atol=1e-12)
        spin_major = [0, 2, 4, 1, 3, 5]
        wrong = replace(inputs["orbitals"], coefficients=c[spin_major])
        with self.assertRaisesRegex(ValueError, "Hamiltonian covariance"):
            analyze_orbitals(**(inputs | {"orbitals": wrong}), bands=[[1, 2]],
                             hamiltonian_ry=h[np.ix_(spin_major, spin_major)])

    def test_glide_conjugate_partners_at_generic_k(self):
        # g = {m_y|x/2} and a = P Theta. g^2 = -exp(-2 pi i k_x) in a spinor.
        mirror = np.diag([1, -1, 1])
        kx = .23
        ref = magnetic_spinor_reference(I3, [I3, mirror, -I3, -mirror],
            [[0, 0, 0], [.5, 0, 0], [0, 0, 0], [-.5, 0, 0]], [0, 0, 1, 1], [kx, 0, .13])
        phase = np.exp(-1j * np.pi * kx)
        # Seitz representatives as stated, independently including the two half translations.
        ops = [s * v for s, v in zip([1, phase, 1, phase.conj()], ref.spin_matrices)]
        reps, _, counts, _, _ = analyze_magnetic_subspace(np.eye(2), ops, ref, np.eye(2))
        self.assertEqual(ref.coreps[next(iter(counts))].wigner_type, "c")
        assert_allclose(reps[1].matrix @ reps[1].matrix, -phase**2 * np.eye(2), atol=1e-12)
        assert_allclose(reps[2].matrix @ reps[2].matrix.conj(), -np.eye(2), atol=1e-12)

    def test_antiferromagnetic_translation_and_pt(self):
        cell = Structure(TRICLINIC, np.array([[0., 0., 0.], [.5, 0., 0.]]), ("Fe", "Fe"))
        moments = [[0, 0, 1], [0, 0, -1]]
        # Independent exchange Hamiltonian: A-up and B-down span the lower level.
        h = np.diag([-1., 1., 1., -1.])
        for k, expected_square in [([0, 0, 0], -1), ([.5, 0, 0], 1), ([.19, .16, .23], None)]:
            for basis in (BasisConvention(), BasisConvention(bloch_phase=-1, bloch_ratom=1)):
                inputs = s_inputs(cell, np.eye(4), np.diag(h), moments, k=k, basis=basis)
                r = analyze_orbitals(**inputs, hamiltonian_ry=h, bands=[[1, 4]])
                sub = r["subspaces"][0]
                anti = [op for op in sub["operations"] if op["antiunitary"]]
                for op in anti:
                    self.assertNotIn("character_real", op)
                    self.assertNotIn("eigenvalues_real", op)
                half = [op for op in anti if np.array_equal(op["rotation_fractional"], I3)]
                pt = [op for op in anti if np.array_equal(op["rotation_fractional"], -I3)]
                self.assertEqual(len(pt), 1)
                assert_allclose(pt[0]["square_eigenvalues_real"], [-1, -1], atol=1e-10)
                if expected_square is None:
                    self.assertFalse(half)
                    self.assertFalse(sub["inversion_operation_indices"])
                    self.assertEqual((r["unitary_order"], r["antiunitary_order"]), (1, 1))
                else:
                    self.assertEqual(len(half), 1)
                    assert_allclose(half[0]["translation_fractional"], [.5, 0., 0.])
                    assert_allclose(half[0]["square_eigenvalues_real"], [expected_square] * 2)
                self.assertLess(sub["group_error"], 1e-10)

    def test_collinear_antiferromagnet_uses_signed_scalar_stabilizer(self):
        cell = Structure(TRICLINIC, np.array([[0., 0., 0.], [.5, 0., 0.]]), ("Fe", "Fe"))
        r = analyze_orbitals(**s_inputs(cell, np.eye(2), [-1., 1.], [1., -1.], spin="alpha"),
                             bands=[[1]], hamiltonian_ry=np.diag([-1., 1.]))
        sub = r["subspaces"][0]
        self.assertEqual(r["little_group_order"], 2)
        self.assertTrue(all(np.allclose(op["translation_fractional"], 0) for op in sub["operations"]))

    def test_ferromagnet_no_pure_time_reversal_and_non_degenerate_bands(self):
        cell = Structure(np.eye(3), np.zeros((1, 3)), ("Fe",))
        inputs = s_inputs(cell, np.eye(2), [-1., 1.], [[0., 0., 2.]])
        r = analyze_orbitals(**inputs, bands=[[1], [2]], hamiltonian_ry=np.diag([-1., 1.]))
        self.assertEqual((r["unitary_order"], r["antiunitary_order"]), (8, 8))
        for sub in r["subspaces"]:
            corep = r["representation_catalog"][next(iter(sub["irreps"]))]
            self.assertEqual((corep["dimension"], corep["wigner_type"]), (1, "a"))
            for op in sub["operations"]:
                if op["antiunitary"]:
                    self.assertFalse(np.array_equal(op["rotation_fractional"], I3))
                    assert_allclose(op["square_eigenvalues_real"], [1.], atol=1e-10)
        with self.assertRaisesRegex(ValueError, "covariance"):
            analyze_orbitals(**(inputs | {"magnetic_moments": [[0, 0, 0]]}),
                             bands=[[1, 2]], hamiltonian_ry=np.diag([-1., 1.]))
        with self.assertRaisesRegex(ValueError, "different energies"):
            analyze_orbitals(**(inputs | {"magnetic_moments": [[0, 0, 0]]}), bands=[[1, 2]])

    def test_moments_layout_and_double_group_labels(self):
        cell = Structure(TRICLINIC, np.zeros((1, 3)), ("X",))
        inputs = s_inputs(cell, np.eye(2), [0., 0.], [[0., 0., 0.]])
        for moments in (None, [0.], [[0, 0, np.nan]], [[0, True, 0]]):
            with self.subTest(moments=moments), self.assertRaisesRegex(ValueError, "magnetic_moments"):
                analyze_orbitals(**(inputs | {"magnetic_moments": moments}), bands=[[1, 2]])
        with self.assertRaisesRegex(ValueError, "local"):
            analyze_orbitals(**inputs, bands=[[1, 2]], labels="c3v")
        with self.assertRaisesRegex(ValueError, "AO labels"):
            analyze_orbitals(**(inputs | {"orbitals": replace(inputs["orbitals"], coefficients=np.eye(4))}),
                             bands=[[1, 2]])


if __name__ == "__main__":
    unittest.main()
