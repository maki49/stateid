"""Read square matrices in the ELSI CSC binary format."""

from pathlib import Path

import numpy as np
from scipy.sparse import csc_matrix

from .errors import UnsupportedFormatError


def read_elsi_csc(path):
    """Read a real or complex ELSI 170915 file as a SciPy CSC matrix."""
    path = Path(path)
    with path.open("rb") as file:
        header = np.fromfile(file, "<i8", count=16)
        if len(header) != 16:
            raise ValueError("truncated ELSI header")
        if header[0] != 170915 or header[2] not in (0, 1):
            raise UnsupportedFormatError("expected little-endian ELSI 170915 real or complex data")
        n, nnz = int(header[3]), int(header[5])
        dtype = np.dtype("<f8" if header[2] == 0 else "<c16")
        # MPI-IO can leave trailing bytes when a later SCF step writes fewer entries.
        size = 128 + 8*n + (4 + dtype.itemsize)*nnz
        if n <= 0 or not 0 <= nnz <= n*n or path.stat().st_size < size:
            raise ValueError("inconsistent ELSI dimensions or file size")

        # ELSI stores one-based indices and omits the last column pointer.
        ptr = np.fromfile(file, "<i8", count=n)
        rows = np.fromfile(file, "<i4", count=nnz)
        values = np.fromfile(file, dtype, count=nnz)
    if ptr[0] != 1 or np.any(ptr[1:] < ptr[:-1]) or ptr[-1] > nnz + 1:
        raise ValueError("invalid ELSI column pointers")
    if np.any(rows < 1) or np.any(rows > n) or not np.all(np.isfinite(values)):
        raise ValueError("invalid ELSI row indices or matrix entries")
    matrix = csc_matrix((values, rows - 1, np.append(ptr - 1, nnz)), shape=(n, n))
    if not matrix.has_canonical_format:
        raise ValueError("expected strictly increasing ELSI row indices in each column")
    return matrix
