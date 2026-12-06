"""Independent checks on the TDA band and momentum transformations."""

from unittest import TestCase

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from stateid.symmetry import (
    IrrepSet, ParticleHoleBlock, SewingMatrix, analyze_tda_exciton,
    apply_particle_hole_sewing, find_little_group, kpoint_permutations,
    reference_determinant_characters,
)


def two_element_group(rotation, translation):
    group = find_little_group([np.eye(3), rotation], [np.zeros(3), translation], [0, 0, 0])
    return IrrepSet(group, (np.array([[[1]], [[1]]]), np.array([[[1]], [[-1]]])), 'analytic')


def sewing(value):
    return SewingMatrix(np.atleast_2d(value), 0., 0.)


class ExcitonTests(TestCase):
    def setUp(self):
        # Glide squares to an x lattice translation. At k_x=1/2 each one-body
        # map squares to -1. The electron and hole lattice phases cancel.
        self.reference = two_element_group(np.diag([1,-1,1]), [.5,0,0])
        self.k = np.array([[.5,.25,0], [.5,-.25,0]])
        # Deliberately reverse block order relative to the list of k points.
        self.blocks = [ParticleHoleBlock(1,'alpha',1,1), ParticleHoleBlock(0,'alpha',1,1)]
        self.occupied = [[sewing(1), sewing(1)], [sewing(-1), sewing(1)]]
        self.virtual = [[sewing(1), sewing(1)], [sewing(1j), sewing(1j)]]
        # In reversed block order G = [[0,i],[-i,0]], with even first column.
        self.roots = np.array([[1,1], [-1j,1j]]) / np.sqrt(2)

    def analyze(self, **changes):
        values = dict(amplitudes=self.roots, blocks=self.blocks, kpoints=self.k,
                      occupied_maps=self.occupied, virtual_maps=self.virtual, reference=self.reference)
        return analyze_tda_exciton(**(values | changes))

    def test_projective_one_body_glide_and_ordinary_exciton_representation(self):
        result = self.analyze()
        self.assertEqual(result.scope, 'excitation_operator')
        self.assertIsNone(result.reference_characters)
        assert_array_equal(result.kpoint_permutations, [[0,1], [1,0]])
        assert_allclose(result.symmetry.characters,[2,0],atol=1e-14)
        assert_allclose(result.symmetry.representations[1].matrix,np.diag([1,-1]),atol=1e-14)
        self.assertEqual(result.symmetry.match.multiplicities, {'irrep_0':1,'irrep_1':1})

    def test_complex_bloch_and_root_gauge(self):
        occ_gauge = np.exp(1j*np.array([.6,1.1]))
        vir_gauge = np.exp(1j*np.array([-.2,.4]))
        occ = [self.occupied[0], [sewing(occ_gauge[1-j].conj()*self.occupied[1][j].matrix*occ_gauge[j])
                                 for j in range(2)]]
        vir = [self.virtual[0], [sewing(vir_gauge[1-j].conj()*self.virtual[1][j].matrix*vir_gauge[j])
                                for j in range(2)]]
        amplitude_gauge = vir_gauge.conj() * occ_gauge
        root_mix = np.array([[1,1j],[1j,1]]) / np.sqrt(2)
        mixed = self.analyze(amplitudes=amplitude_gauge[:,None]*self.roots@root_mix,
                             occupied_maps=occ, virtual_maps=vir)
        assert_allclose(mixed.symmetry.representations[1].matrix,
                        root_mix.conj().T@np.diag([1,-1])@root_mix,atol=1e-14)
        with self.assertRaisesRegex(ValueError,'root subspace is not closed'):
            self.analyze(amplitudes=(self.roots@root_mix)[:,:1])

    def test_contraction_agrees_with_dense_complex_product(self):
        rng = np.random.default_rng(23)
        def random(shape):
            return rng.normal(size=shape)+1j*rng.normal(size=shape)
        occ, vir, x = random((2,2)), random((3,3)), random((2,3,4))
        inferred = apply_particle_hole_sewing(x,occ,vir).reshape(6,4)
        assert_allclose(inferred,np.kron(occ.conj(),vir)@x.reshape(6,4),atol=1e-13)

    def test_interleaved_spin_blocks_do_not_mix_on_k_permutation(self):
        blocks = [ParticleHoleBlock(k, spin, 1, 1) for k in (1, 0) for spin in ('alpha', 'beta')]
        occupied = [[sewing(1)]*4, [sewing(-1), sewing(1), sewing(1), sewing(-1)]]
        virtual = [[sewing(1)]*4, [sewing(1j)]*4]
        expected = np.zeros((4, 4), dtype=complex)
        expected[2, 0], expected[3, 1] = -1j, 1j
        expected[0, 2], expected[1, 3] = 1j, -1j
        result = self.analyze(amplitudes=np.eye(4), blocks=blocks,
                              occupied_maps=occupied, virtual_maps=virtual)
        assert_allclose(result.symmetry.representations[1].matrix, expected, atol=1e-14)

    def test_complete_reference_includes_k_permutation_fermionic_phase(self):
        reference = two_element_group(-np.eye(3), [0,0,0])
        k = [[.25,0,0],[-.25,0,0]]
        one = [sewing(1)]*2
        empty = [sewing(np.empty((0,0)))]*2
        phases = reference_determinant_characters(k, [[one,empty]]*2, reference.group)
        # Permuting one occupied orbital at each k gives det([[0,1],[1,0]])=-1.
        assert_allclose(phases,[1,-1],atol=1e-14)
        assert_allclose(reference_determinant_characters(k,[[one,one]]*2,reference.group),[1,1])
        blocks = [ParticleHoleBlock(j,'alpha',1,1) for j in range(2)]
        x = np.ones((2,1)) / np.sqrt(2)
        result = analyze_tda_exciton(x,blocks,k,[one,one],[one,one],reference,
                                     reference_characters=phases)
        self.assertEqual(result.scope,'total_state')
        self.assertEqual(result.symmetry.match.irrep,'irrep_1')
        with self.assertRaisesRegex(ValueError,'zero total momentum'):
            reference_determinant_characters([[.5,0,0]], [[[sewing(1)],[empty[0]]]]*2,reference.group)

    def test_seitz_product_phase_uses_final_k(self):
        for sign in (1, -1):
            group = find_little_group([np.eye(3), -np.eye(3)], [[1,0,0],[0,0,0]], [0,0,0],
                                      bloch_phase=sign)
            reference = IrrepSet(group, (np.ones((2,1,1)), np.array([[[1]], [[-1]]])), 'analytic')
            sewing_maps = [[sewing(-1j*sign), sewing(1j*sign)], [sewing(1), sewing(1)]]
            blocks = [ParticleHoleBlock(k, 'alpha', 1, 1) for k in range(2)]
            result = analyze_tda_exciton(np.ones((2,1))/np.sqrt(2), blocks, [[.25,0,0],[-.25,0,0]],
                                         sewing_maps, sewing_maps, reference)
            assert_allclose(result.symmetry.characters, [1,1], atol=1e-14)

    def test_reject_reduced_mesh_malformed_orbital_sewing_and_bad_root_norms(self):
        with self.assertRaisesRegex(ValueError,'mesh target'):
            kpoint_permutations(self.k[:1],self.reference.group)
        with self.assertRaisesRegex(ValueError,'mesh target'):
            kpoint_permutations(np.vstack([self.k,self.k[0]+1]),self.reference.group)
        wrong_phase = [self.virtual[0],[sewing(1),sewing(1)]]
        with self.assertRaisesRegex(ValueError,'projective sewing group law'):
            self.analyze(virtual_maps=wrong_phase)
        leaky = [self.virtual[0],[SewingMatrix([[1j]],.01,0),sewing(1j)]]
        with self.assertRaisesRegex(ValueError,'closure error'):
            self.analyze(virtual_maps=leaky)
        with self.assertRaisesRegex(ValueError,'not orthonormal'):
            self.analyze(amplitudes=2*self.roots)
        with self.assertRaisesRegex(ValueError,'reference characters'):
            self.analyze(reference_characters=[1,1j])


class FiniteQExcitonTests(TestCase):
    def test_zone_boundary_anticommuting_glides(self):
        # g=(m_y|a/2) and h=(m_x|b/2) commute modulo a-b. At q=a*/2
        # their commutator contributes -1, requiring a two-dimensional irrep.
        g, h = np.diag([1, -1, 1]), np.diag([-1, 1, 1])
        q = [.5, 0, 0]
        group = find_little_group([np.eye(3), g, h, g @ h],
                                  [[0, 0, 0], [.5, 0, 0], [0, .5, 0], [.5, -.5, 0]], q)
        dg, dh = np.array([[0, -1], [1, 0]]), np.diag([1, -1])
        reference = IrrepSet(group, (np.array([np.eye(2), dg, dh, dg @ dh]),), 'analytic')
        # Change the virtual orbital gauge; keep the reference table fixed.
        v = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
        virtual = [[sewing(v.conj().T @ d @ v)] for d in reference.matrices[0]]
        def analyze(x):
            return analyze_tda_exciton(x, [ParticleHoleBlock(0, 's', 1, 2)], [[0, 0, 0]],
                                       [[sewing(1)]] * 4, virtual, reference, electron_kpoints=[q])
        result = analyze(np.eye(2)).symmetry
        assert_allclose(result.characters, [2, 0, 0, 0], atol=1e-14)
        left, right = [rep.matrix for rep in result.representations[1:3]]
        assert_allclose(left @ right, -(right @ left), atol=1e-14)
        self.assertEqual(result.match.multiplicities, {'irrep_0': 1})
        with self.assertRaisesRegex(ValueError, 'subspace is not closed'):
            analyze(np.eye(2)[:, :1])

    def setUp(self):
        self.q = np.array([.25, 0., 0.])
        self.holes = np.array([[0., .25, 0.], [0., -.25, 0.]])
        # Distinct reciprocal folding on each row, with the ph blocks
        # deliberately listed in the reverse order of both endpoint arrays.
        self.electrons = self.holes + self.q + [[-1, -1, 0], [2, 1, 0]]
        self.blocks = [ParticleHoleBlock(k, 'alpha', 1, 1) for k in (1, 0)]
        self.glide_phase = np.exp(-1j * np.pi * self.q[0])
        self.orbital_phase = np.exp(.6j)
        self.occupied = [[sewing(1)] * 2] * 2
        self.virtual = [
            [sewing(1)] * 2,
            [sewing(self.glide_phase * phase) for phase in (self.orbital_phase,
                                                           self.orbital_phase.conjugate())],
        ]
        self.reference = self.glide_reference([[0, 0, 0], [0, 0, 0]])

    def glide_reference(self, shifts):
        shifts = np.asarray(shifts)
        rotations = [np.eye(3), np.diag([1, -1, 1])]
        translations = np.array([[0., 0., 0.], [.5, 0., 0.]]) + shifts
        group = find_little_group(rotations, translations, self.q)
        phases = np.exp(-2j * np.pi * (shifts @ self.q))
        rows = tuple((phases * [1, sign * self.glide_phase])[:, None, None]
                     for sign in (1, -1))
        return IrrepSet(group, rows, 'analytic glide eigenvalues')

    def analyze(self, **changes):
        inputs = dict(amplitudes=np.eye(2), blocks=self.blocks, kpoints=self.holes,
                      occupied_maps=self.occupied, virtual_maps=self.virtual,
                      reference=self.reference, electron_kpoints=self.electrons)
        return analyze_tda_exciton(**(inputs | changes))

    def test_complex_projective_glide_with_folded_paired_endpoints(self):
        # The glide swaps the two pair blocks and accumulates a phase.
        # Compare to its explicit dense action in an independent root gauge.
        glide = self.glide_phase * np.array([[0, self.orbital_phase.conjugate()],
                                            [self.orbital_phase, 0]])
        root_basis = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
        result = self.analyze(amplitudes=root_basis)
        matrix = result.symmetry.representations[1].matrix
        assert_array_equal(result.kpoint_permutations, [[0, 1], [1, 0]])
        assert_allclose(matrix, root_basis.conj().T @ glide @ root_basis, atol=1e-14)
        # At q_x=1/4, a sign error in the transfer would give +i instead.
        assert_allclose(matrix @ matrix, -1j * np.eye(2), atol=1e-14)
        assert_allclose(result.symmetry.characters, [2, 0], atol=1e-14)
        self.assertEqual(result.symmetry.match.multiplicities, {'irrep_0': 1, 'irrep_1': 1})

    def test_noncanonical_representatives_with_gamma_reference(self):
        # Shift both coset representatives, including the representative of
        # the identity. Only the exciton receives a net translation phase.
        reference = self.glide_reference([[1, 0, 0], [1, 0, 0]])
        phase = np.exp(-2j * np.pi * self.q[0])
        virtual = [[sewing(phase * block.matrix) for block in row] for row in self.virtual]
        empty = [sewing(np.empty((0, 0)))] * 2
        ref_maps = [[row, empty] for row in self.occupied]
        ref_phases = reference_determinant_characters(self.holes, ref_maps, reference.group)
        assert_allclose(ref_phases, [1, -1], atol=1e-14)
        root = np.array([[1], [self.orbital_phase]]) / np.sqrt(2)
        common = dict(amplitudes=root, reference=reference, virtual_maps=virtual)
        excitation = self.analyze(**common)
        total = self.analyze(**common, reference_characters=ref_phases)
        assert_allclose(excitation.symmetry.characters, phase * np.array([1, self.glide_phase]),
                        atol=1e-14)
        assert_allclose(total.symmetry.characters, phase * np.array([1, -self.glide_phase]),
                        atol=1e-14)
        self.assertEqual(excitation.symmetry.match.irrep, 'irrep_0')
        self.assertEqual(total.symmetry.match.irrep, 'irrep_1')
        self.assertEqual(total.scope, 'total_state')
        with self.assertRaisesRegex(ValueError, 'reference characters'):
            self.analyze(**common, reference_characters=excitation.symmetry.characters)

    def test_glide_squared_uses_the_declared_bloch_sign(self):
        group = self.reference.group
        negative = find_little_group(group.rotations, group.translations, self.q, bloch_phase=-1)
        reference = IrrepSet(negative, tuple(d.conj() for d in self.reference.matrices), 'analytic')
        virtual = [[sewing(s.matrix.conj()) for s in row] for row in self.virtual]
        result = self.analyze(reference=reference, virtual_maps=virtual)
        glide = result.symmetry.representations[1].matrix
        assert_allclose(glide @ glide, 1j * np.eye(2), atol=1e-14)
        with self.assertRaisesRegex(ValueError, "projective sewing group law"):
            self.analyze(reference=reference)

    def test_rejects_nonzero_reference_momentum_and_inconsistent_pair_data(self):
        # A singly occupied reference at q itself has K0 != Gamma even
        # though the one-body reference sewings obey the glide group law.
        empty = [sewing(np.empty((0, 0)))]
        ref_maps = [[[sewing(1)], empty], [[sewing(self.glide_phase)], empty]]
        with self.assertRaisesRegex(ValueError, 'zero total momentum'):
            reference_determinant_characters(self.q[None, :], ref_maps, self.reference.group)
        with self.assertRaisesRegex(ValueError, 'explicit electron_kpoints'):
            self.analyze(electron_kpoints=None)
        with self.assertRaisesRegex(ValueError, 'must equal q'):
            self.analyze(electron_kpoints=self.holes - self.q)
        with self.assertRaisesRegex(ValueError, 'must equal q'):
            self.analyze(electron_kpoints=self.electrons[::-1])
        with self.assertRaisesRegex(ValueError, 'projective sewing group law'):
            self.analyze(virtual_maps=self.occupied)
