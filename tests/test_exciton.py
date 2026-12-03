"""Independent checks on the zero-momentum TDA band and k transformations."""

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
