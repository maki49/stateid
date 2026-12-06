"""Analytic LCAO examples with no output files or program-specific conventions."""

from dataclasses import replace
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np
from numpy.testing import assert_allclose

from stateid.models import BasisConvention, LRData, OrbitalData, Structure, TDAData
from stateid.symmetry import AOLabel
from stateid.workflows import analyze_exciton, analyze_orbitals, analyze_tda_spin

HAS_SYMMETRY = all(importlib.util.find_spec(p) for p in ("spgrep", "spglib"))


def orbital_inputs():
    # A triclinic primitive cell with one inversion center. Two s shells and
    # a full p shell give even and odd orbitals with known inversion signs.
    cell = Structure(np.array([[3., 0, 0], [.4, 4., 0], [.3, .7, 5.]]),
                     np.zeros((1, 3)), ("X",))
    labels = (AOLabel(0, "X", 0, 1, 0), AOLabel(0, "X", 0, 2, 0),
              *(AOLabel(0, "X", 1, 1, m) for m in (0, 1, -1)))
    orbitals = OrbitalData(
        coefficients=np.diag([.5j, 1, 1, 1, 1]), energies_ry=np.array([-1., 2, 1, 3, 4]),
        occupations=np.array([1., 0, 0, 0, 0]), band_numbers=np.array([11, 15, 12, 13, 14]),
    )
    return dict(orbitals=orbitals, cell=cell, ao_labels=labels, kpoint_fractional=np.zeros(3),
                overlap=np.diag([4., 1, 1, 1, 1]), full_occupation=1.,
                hamiltonian_ry=np.diag([-4., 2, 1, 3, 4]))


def tda():
    inputs = orbital_inputs()
    # Root 1 promotes s to p, root 2 promotes s to s. Put the p row first.
    data = LRData(np.eye(2), None, np.array([1., 2.]),
                  np.array([[0, 0, 0, 0, 2], [0, 0, 0, 0, 1]]), "TDA")
    return TDAData(
        data=data, channel="singlet", cell=inputs["cell"], ao_labels=inputs["ao_labels"],
        kpoints_fractional=np.zeros((1, 3)), weights=np.ones(1),
        orbital_coefficients=((inputs["orbitals"].coefficients,),), overlaps=inputs["overlap"][None],
        occupied_counts=(1,), windows={0: (range(1), range(1, 3))},
    )


def inversion(subspace):
    return next(op for op in subspace["operations"]
                if np.array_equal(op["rotation_fractional"], -np.eye(3)))


class WorkflowDependencyTests(unittest.TestCase):
    @unittest.skipUnless(HAS_SYMMETRY, "optional symmetry dependencies")
    def test_all_workflows_run_without_io(self):
        # A fresh interpreter prevents earlier tests from caching the readers.
        example = Path(__file__).resolve().parents[1] / "examples" / "generic_workflows.py"
        script = """
import runpy
import sys
sys.modules["stateid.io"] = None
runpy.run_path(sys.argv[1], run_name="__main__")
"""
        result = subprocess.run([sys.executable, "-c", script, str(example)],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)


class OrbitalAnalysisTests(unittest.TestCase):
    @unittest.skipUnless(HAS_SYMMETRY, "optional symmetry dependencies")
    def test_parity_with_independent_ao_and_band_permutations(self):
        inputs = orbital_inputs()
        data = inputs["orbitals"]
        report = analyze_orbitals(**inputs)
        json.dumps(report, allow_nan=False)
        self.assertEqual(report["little_group_order"], 2)
        self.assertEqual(report["band_edges"]["gap_ry"], 2.)
        self.assertLess(report["checks"]["eigen_equation_maxabs_ry"], 1e-12)
        self.assertEqual([s["band_numbers"] for s in report["subspaces"]], [[11], [12]])
        ao = [3, 2, 0, 4, 1]
        bands = [1, 4, 2, 0, 3]
        shuffled = replace(data, coefficients=data.coefficients[np.ix_(ao, bands)],
                           band_numbers=data.band_numbers[bands], energies_ry=None, occupations=None)
        explicit = analyze_orbitals(
            shuffled, cell=inputs["cell"], ao_labels=tuple(inputs["ao_labels"][j] for j in ao),
            kpoint_fractional=inputs["kpoint_fractional"], overlap=inputs["overlap"][np.ix_(ao, ao)],
            bands=[[11], [12]],
        )
        for result in (report, explicit):
            assert_allclose([inversion(s)["character_real"] for s in result["subspaces"]], [1, -1])
        self.assertIsNone(explicit["subspaces"][0]["energies_ry"])
        self.assertIsNone(explicit["subspaces"][0]["occupations_raw"])

    def test_rejects_inconsistent_data_before_symmetry_discovery(self):
        inputs = orbital_inputs()
        data = inputs["orbitals"]
        for changes, message in [
            (dict(full_occupation=None), "full_occupation"),
            (dict(orbitals=replace(data, occupations=np.zeros(2))), "occupations"),
            (dict(orbitals=replace(data, band_numbers=[1, 2, 3, 4, 1])), "distinct"),
            (dict(overlap=np.diag([1, 1, 1, 1, -1])), "indefinite"),
            (dict(orbitals=replace(data, coefficients=2 * data.coefficients)), "S-orthonormal"),
            (dict(ao_labels=inputs["ao_labels"][:-1]), "AO labels"),
            (dict(kpoint_fractional=[0, np.nan, 0]), "kpoint"),
        ]:
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                analyze_orbitals(**(inputs | changes))
        for groups in ([], [[11, 11]], [[True]], [[99]]):
            with self.subTest(groups=groups), self.assertRaises(ValueError):
                analyze_orbitals(**inputs, bands=groups)

    @unittest.skipUnless(HAS_SYMMETRY, "optional symmetry dependencies")
    def test_checks_supplied_hamiltonian(self):
        with self.assertRaisesRegex(ValueError, "consistency"):
            analyze_orbitals(**(orbital_inputs() | {"hamiltonian_ry": np.eye(5)}))


class TDADataTests(unittest.TestCase):
    @unittest.skipUnless(HAS_SYMMETRY, "optional symmetry dependencies")
    def test_finite_q_uses_electron_window_and_folded_bloch_gauge(self):
        # Inversion returns the atom by -a, reversing each orbital's parity
        # between Gamma and X. Gamma -> X has one ph row, X -> Gamma has four.
        cell = Structure(orbital_inputs()["cell"].lattice_angstrom,
                         np.array([[.5, 0, 0]]), ("X",))
        labels = orbital_inputs()["ao_labels"]  # s, s, p shell
        points = np.array([[0., 0, 0], [.5, 0, 0]])
        rows = np.array([[0, 0, 0, 0, 2], [1, 0, 0, 0, 1], [1, 0, 0, 0, 2],
                         [1, 0, 1, 0, 1], [1, 0, 1, 0, 2]])
        order = [1, 3, 0, 2, 4]
        data = LRData(np.eye(5)[order], None, np.arange(5.), rows[order], "TDA")
        for sign, centers in ((1, 0), (1, 1), (-1, 1)):
            phase = np.exp(-2j * np.pi * sign * centers * (points @ cell.fractional_positions[0]))
            frame = TDAData(
                data, "singlet", points, np.full(2, .5), (tuple(z * np.eye(5) for z in phase),),
                np.array([np.eye(5)] * 2), ((1, 2),),
                {0: ((range(1), range(2)), (range(1, 3), range(2, 3)))},
                cell, labels, q_fractional=points[1], electron_k_indices=[1, 0],
                basis_convention=BasisConvention(sign, centers),
            )
            report = analyze_exciton(frame, roots=[[1], [2, 4], [3, 5]], scope="total_state")
            self.assertEqual(report["electron_kpoints"], points[::-1].tolist())
            self.assertEqual(report["band_windows"][0]["virtual"], [3])
            self.assertEqual(report["band_windows"][1]["virtual"], [2, 3])
            for space, character in zip(report["subspaces"], (1, -2, 2)):
                assert_allclose(inversion(space)["character"], [character, 0], atol=1e-12)
            assert_allclose(report["reference_characters"], [[1, 0], [1, 0]], atol=1e-12)
        with self.assertRaisesRegex(NotImplementedError, "q=0"):
            analyze_tda_spin(frame)
        with self.assertRaisesRegex(ValueError, "kpoint_name"):
            analyze_exciton(frame, roots=[[1]], labels="irrep")
        for wrong, message in ((None, "explicit"), ([0, 0], "permutation"), ([0, 1], "must equal q")):
            with self.subTest(wrong=wrong), self.assertRaisesRegex(ValueError, message):
                analyze_exciton(replace(frame, electron_k_indices=wrong), roots=[[1]])

    @unittest.skipUnless(HAS_SYMMETRY, "optional symmetry dependencies")
    def test_transition_permutation_and_reference_phase(self):
        frame = tda()
        data = frame.data
        swapped = replace(data, transitions=data.transitions[::-1], x=data.x[::-1])
        for lr in (data, swapped):
            report = analyze_exciton(replace(frame, data=lr), roots=[[1], [2]], scope="total_state")
            json.dumps(report, allow_nan=False)
            assert_allclose(report["reference_characters"], [[1, 0], [1, 0]], atol=1e-12)
            assert_allclose([inversion(s)["character"] for s in report["subspaces"]],
                            [[-1, 0], [1, 0]], atol=1e-12)

    def test_interleaved_spin_and_k_with_frozen_occupied_band(self):
        # The two equal amplitudes at the same k form a singlet. Opposite
        # signs give the M_s=0 triplet, regardless of row or dictionary order.
        x = np.array([[0., 0], [1, -1], [1, 1], [0, 0]]) / np.sqrt(2)
        rows = np.array([[0, 0, 1, 0, 2], [1, 1, 1, 1, 2],
                         [1, 0, 1, 0, 2], [0, 1, 1, 1, 2]])
        frame = TDAData(
            data=LRData(x, None, np.array([1., 2.]), rows, "TDA"), channel="openshell",
            kpoints_fractional=np.array([[.25, 0, 0], [-.25, 0, 0]]), weights=np.full(2, .5),
            orbital_coefficients=((np.eye(3), np.eye(3)),) * 2,
            overlaps=np.array([np.eye(3)] * 2), occupied_counts=(2, 2),
            windows={s: (range(1, 2), range(2, 3)) for s in (1, 0)}, unreduced=True,
        )
        report = analyze_tda_spin(frame)
        self.assertEqual(report["n_alpha"], 4)
        assert_allclose([r["s2"] for r in report["roots"]], [0, 2], atol=1e-12)
        with self.assertRaisesRegex(ValueError, "unreduced"):
            analyze_tda_spin(replace(frame, unreduced=False))

    def test_both_analyses_reject_bad_layout_or_reference(self):
        frame = tda()
        lr = frame.data
        for bad in (
            replace(frame, data=replace(lr, transitions=lr.transitions[[0, 0]])),
            replace(frame, data=replace(lr, transitions=lr.transitions + [0, 0, 0, 0, 1])),
            replace(frame, data=replace(lr, transitions=lr.transitions + [0, 0, 0, 1, 0])),
            replace(frame, data=replace(lr, method="full_lr", y=lr.x)),
            replace(frame, data=replace(lr, x=2 * lr.x)),
            replace(frame, overlaps=np.eye(5)[None]),
            replace(frame, occupied_counts=(2,)),
            replace(frame, channel="openshell"),
        ):
            for run in (analyze_exciton, analyze_tda_spin):
                with self.subTest(run=run.__name__), self.assertRaises((ValueError, NotImplementedError)):
                    run(bad, roots=[[1]] if run is analyze_exciton else [1])
