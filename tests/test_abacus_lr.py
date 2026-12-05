import tempfile
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from stateid.io import AbacusLRDistribution, AbacusReader
from stateid.io.abacus_lr import abacus_tda_files, read_abacus_tda
from stateid.io.errors import UnsupportedFormatError


class AbacusTDATests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)

    def write(self, name, data):
        path = self.directory / name
        path.write_text(data, encoding="utf-8")
        return path

    def test_serial_real_root_major_and_global_band_indices(self):
        energy = self.write("Excitation_Energy_singlet.dat", " 0.125 0.25 \n")
        amplitude = self.write("Excitation_Amplitude_singlet_1.dat",
                               " 0 0.6 0 0.8 \n 0.8 0.0 0.6 0.0 \n\n")
        data = AbacusReader().read_lr_eigenvectors(
            self.directory, format="abacus_tda", channel="singlet", nk=1,
            windows={0: ([2, 3], [4, 5])},
        )
        self.assertEqual(data.method, "TDA")
        self.assertIsNone(data.y)
        assert_allclose(data.energies_ev, [1.70071225, 3.4014245])
        assert_array_equal(data.transitions, [[0, 0, 2, 0, 4], [0, 0, 2, 0, 5],
                                              [0, 0, 3, 0, 4], [0, 0, 3, 0, 5]])
        assert_allclose(data.x, [[0, .8], [.6, 0], [0, .6], [.8, 0]])
        self.assertEqual(abacus_tda_files(self.directory, channel="singlet"), (energy, amplitude))

    def test_mpi_complex_openshell_non_square_grid_reconstructs_serial(self):
        # A separate explicit block profile avoids mirroring the reader's
        # ownership formula. Rows are virtual and columns are occupied.
        blocks = [
            # Alpha: nvirt=5, nocc=3
            ([[0, 1, 4], [2, 3]], [[0, 1], [2], []], 3, 5),
            # Beta: nvirt=4, nocc=5
            ([[0, 1], [2, 3]], [[0, 1], [2, 3], [4]], 5, 4),
        ]
        layout = AbacusLRDistribution(2, (2, 3), ((1, 2), (0, 0), (1, 0),
                                                   (0, 2), (1, 1), (0, 1)))
        windows = {0: ([5, 6, 7], [8, 9, 10, 11, 12]),
                   1: ([2, 3, 4, 5, 6], [7, 8, 9, 10])}
        rng = np.random.default_rng(92)
        x, _ = np.linalg.qr(rng.normal(size=(70, 3)) + 1j * rng.normal(size=(70, 3)))

        def writer_lines(rows):
            return "\n".join(" ".join(f"({v.real:.8e},{v.imag:.8e})" for v in x[rows, s])
                             for s in range(3)) + "\n\n"

        self.write("Excitation_Energy_openshell_step0.dat", " 0.1 0.2 0.3 \n")
        amplitude = self.write("Excitation_Amplitude_openshell_step0_1.dat", writer_lines(np.arange(70)))
        serial = read_abacus_tda(self.directory, channel="openshell", nk=2,
                                 windows=windows, step=0)
        for rank, (row, col) in enumerate(layout.rank_coordinates, 1):
            local_indices = []
            offset = 0
            for virt_groups, occ_groups, nocc, nvirt in blocks:
                for k in range(2):
                    for i in occ_groups[col]:
                        for a in virt_groups[row]:
                            local_indices.append(offset + k*nocc*nvirt + i*nvirt + a)
                offset += 2*nocc*nvirt
            self.write(f"Excitation_Amplitude_openshell_step0_{rank}.dat", writer_lines(local_indices))
        parallel = read_abacus_tda(self.directory, channel="openshell", nk=2, windows=windows,
                                   step=0, distribution=layout)
        assert_allclose(parallel.x, x, atol=5e-10)
        assert_array_equal(parallel.x, serial.x)
        assert_array_equal(parallel.transitions, serial.transitions)
        assert_array_equal(parallel.transitions[[0, 14, 15, 29, 30, 50, 69]],
                           [[0, 0, 5, 0, 8], [0, 0, 7, 0, 12], [1, 0, 5, 0, 8],
                            [1, 0, 7, 0, 12], [0, 1, 2, 1, 7], [1, 1, 2, 1, 7],
                            [1, 1, 6, 1, 10]])
        with self.assertRaisesRegex(UnsupportedFormatError, "runtime process grid"):
            read_abacus_tda(self.directory, channel="openshell", nk=2, windows=windows, step=0)
        amplitude.unlink()
        with self.assertRaises(FileNotFoundError):
            read_abacus_tda(self.directory, channel="openshell", nk=2, windows=windows,
                            step=0, distribution=layout)

    def test_rejects_bad_token_truncated_root_and_wrong_norm(self):
        self.write("Excitation_Energy_triplet.dat", "0.25\n")
        for body, diagnosis in (("1 junk\n", "invalid numeric value"),
                                ("1 nan\n", "nonfinite"),
                                ("1\n", "wrong number"),
                                ("\n\n", "truncated"),
                                ("1 1\n", "squared norm"),
                                ("1 0\n0 1\n", "wrong number")):
            self.write("Excitation_Amplitude_triplet_1.dat", body)
            with self.subTest(body=body), self.assertRaisesRegex(ValueError, diagnosis):
                read_abacus_tda(self.directory, channel="triplet", nk=1,
                                windows={0: ([0], [1, 2])})

    def test_rejects_wrong_window_and_grid(self):
        self.write("Excitation_Energy_singlet.dat", "0.25\n")
        self.write("Excitation_Amplitude_singlet_1.dat", "1 0\n")
        for windows in ({1: ([0], [1, 2])}, {0: ([0, 0], [1])}, {0: ([2], [0, 1])}):
            with self.subTest(windows=windows), self.assertRaises(ValueError):
                read_abacus_tda(self.directory, channel="singlet", nk=1, windows=windows)
        with self.assertRaisesRegex(ValueError, "exactly once"):
            AbacusLRDistribution(2, (1, 2), ((0, 0), (0, 0)))
