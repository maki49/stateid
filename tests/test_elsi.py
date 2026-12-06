"""ELSI CSC layout, independent of the FHI-aims adapter."""

from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np
from numpy.testing import assert_array_equal
from scipy.sparse import csc_matrix

from stateid.io.elsi import read_elsi_csc
from stateid.io.errors import UnsupportedFormatError


def matrix_bytes(*, version=170915, kind=0, ptr=(1, 3, 3), rows=(1, 3, 2), values=(2., 3., 4.)):
    header = struct.pack("<16q", version, -910910, kind, 3, 2, 3, *([-910910]*10))
    return header + struct.pack("<3q3i", *ptr, *rows) + struct.pack(f"<{len(values)}d", *values)


class ElsiTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / "matrix.csc"

    def test_real_with_empty_column(self):
        self.path.write_bytes(matrix_bytes())
        matrix = read_elsi_csc(self.path)
        self.assertIsInstance(matrix, csc_matrix)
        self.assertEqual(matrix.dtype, np.float64)
        assert_array_equal(matrix.toarray(), [[2, 0, 0], [0, 0, 4], [3, 0, 0]])

    def test_complex_with_trailing_data_from_previous_iteration(self):
        self.path.write_bytes(matrix_bytes(kind=1, values=(2, -1, 3, 1, 4, 5)) + bytes(20))
        matrix = read_elsi_csc(self.path)
        assert_array_equal(matrix.toarray(), [[2-1j, 0, 0], [0, 0, 4+5j], [3+1j, 0, 0]])

    def test_unsupported_format(self):
        for options in (dict(version=0), dict(kind=2)):
            self.path.write_bytes(matrix_bytes(**options))
            with self.assertRaises(UnsupportedFormatError):
                read_elsi_csc(self.path)

    def test_invalid_data(self):
        for data in (matrix_bytes()[:127], matrix_bytes()[:-1], matrix_bytes(ptr=(0, 3, 3)),
                     matrix_bytes(ptr=(1, 3, 2)), matrix_bytes(ptr=(1, 2, 5)),
                     matrix_bytes(rows=(1, 4, 2)), matrix_bytes(rows=(1, 1, 2)),
                     matrix_bytes(values=(1, np.nan, 2))):
            self.path.write_bytes(data)
            with self.assertRaises(ValueError):
                read_elsi_csc(self.path)
