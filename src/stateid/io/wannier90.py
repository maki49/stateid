"""Wannier90 formatted .mmn as written by the ABACUS Wannier interface."""

from pathlib import Path

import numpy as np

from stateid.qgt.overlaps import BandLinks


def read_mmn(path, *, kpoints_fractional, band_indices):
    """Read physical overlaps; supply the ordered .nnkp mesh and included zero-based KS bands.

    The header contains counts only. File indices start at one; the bra band
    varies fastest. Keep distinct reciprocal images even for the same k pair.
    """
    path = Path(path)
    with path.open() as stream:
        stream.readline()  # free-form comment
        def integers(count, field):
            tokens = stream.readline().split()
            if len(tokens) != count:
                raise ValueError(f"{path}: expected {count} integers in {field}")
            return tuple(map(int, tokens))

        nb, nk, neighbors = integers(3, "header")
        if min(nb, nk, neighbors) < 1 or nb != len(band_indices) or nk != len(kpoints_fractional):
            raise ValueError(f"{path}: header disagrees with the supplied k mesh or band map")
        matrices = {}
        counts = np.zeros(nk, dtype=int)
        for _ in range(nk * neighbors):
            source, target, *shift = integers(5, "edge")
            key = (source - 1, target - 1, *shift)
            if not (1 <= source <= nk and 1 <= target <= nk) or key in matrices:
                raise ValueError(f"{path}: invalid or duplicate .mmn edge {key}")
            counts[source - 1] += 1
            values = np.empty(nb * nb, dtype=complex)
            for entry in range(len(values)):
                pair = stream.readline().replace("D", "E").replace("d", "e").split()
                if len(pair) != 2:
                    raise ValueError(f"{path}: expected real and imaginary parts for edge {key}")
                values[entry] = complex(float(pair[0]), float(pair[1]))
            matrices[key] = values.reshape(nb, nb, order="F")
        if np.any(counts != neighbors) or any(line.strip() for line in stream):
            raise ValueError(f"{path}: inconsistent neighbor counts or trailing .mmn records")
    return BandLinks(kpoints_fractional, band_indices, matrices)
