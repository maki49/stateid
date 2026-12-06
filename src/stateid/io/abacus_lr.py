"""Reader for real/complex text X from the ABACUS LCAO TDA writer.

The files have no shape, band indices, method, cell, or layout metadata.
The caller certifies the TDA writer, exact KS windows and k order, and
one process grid storing all k points. Supply files from a single run/step.
"""

from dataclasses import dataclass
from pathlib import Path
import re

import numpy as np

from stateid._validation import positive_tolerance
from stateid.models import LRData
from .errors import UnsupportedFormatError

_RY_TO_EV = 13.605698  # ABACUS ModuleBase::Ry_to_eV


def _integer(value, name, *, minimum=0):
    if (isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, np.integer)) or value < minimum):
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


@dataclass(frozen=True)
class AbacusLRDistribution:
    """Runtime 2D block-cyclic layout of the native TDA X shards.

    Both axes use block_size, originating at grid coordinates (0, 0).
    rank_coordinates gives (row, col) for each file in suffix order starting
    at 1. A complete single BLACS grid is required. Do not infer grid order
    or automatically chosen block size from the number of files or INPUT.
    """

    block_size: int
    grid_shape: tuple[int, int]
    rank_coordinates: tuple[tuple[int, int], ...]

    def __post_init__(self):
        block_size = _integer(self.block_size, "block_size", minimum=1)
        if len(self.grid_shape) != 2:
            raise ValueError("grid_shape must contain two dimensions")
        grid = tuple(_integer(n, "grid dimension", minimum=1) for n in self.grid_shape)
        coordinates = tuple(tuple(_integer(i, "rank coordinate") for i in pair)
                            for pair in self.rank_coordinates)
        if (len(coordinates) != grid[0] * grid[1] or len(set(coordinates)) != len(coordinates)
                or any(len(pair) != 2 or pair[0] >= grid[0] or pair[1] >= grid[1]
                       for pair in coordinates)):
            raise ValueError("rank_coordinates must cover the whole process grid exactly once")
        object.__setattr__(self, "block_size", block_size)
        object.__setattr__(self, "grid_shape", grid)
        object.__setattr__(self, "rank_coordinates", coordinates)


def abacus_tda_files(directory, *, channel, step=None, distribution=None):
    """Return the energy file followed by all amplitude files in rank order.

    channel selects one of the native singlet, triplet, or openshell files.
    step is None for an unnumbered file, or the zero-based LR step in its
    filename. No automatic selection among steps or channels is performed.
    """
    if channel not in ("singlet", "triplet", "openshell"):
        raise UnsupportedFormatError("channel must be singlet, triplet, or openshell")
    label = channel if step is None else f"{channel}_step{_integer(step, 'step')}"
    directory = Path(directory)
    if distribution is not None and not isinstance(distribution, AbacusLRDistribution):
        raise ValueError("distribution must be an AbacusLRDistribution")
    nranks = 1 if distribution is None else len(distribution.rank_coordinates)
    energy = directory / f"Excitation_Energy_{label}.dat"
    prefix = f"Excitation_Amplitude_{label}_"
    shards = tuple(directory / f"{prefix}{rank}.dat" for rank in range(1, nranks + 1))
    observed = {path for path in directory.glob(f"{prefix}*.dat")
                if re.fullmatch(r"[0-9]+\.dat", path.name[len(prefix):])}
    if distribution is None and observed - set(shards):
        raise UnsupportedFormatError("MPI TDA shards require the explicit runtime process grid")
    if observed - set(shards):
        raise ValueError("unexpected TDA amplitude rank files for the specified process grid")
    for path in (energy, *shards):
        if not path.is_file():
            raise FileNotFoundError(path)
    return (energy, *shards)


def _band_windows(windows, channel):
    expected = (0, 1) if channel == "openshell" else (0,)
    keys = tuple(_integer(spin, "spin code") for spin in windows)
    if set(keys) != set(expected):
        raise ValueError(f"{channel} requires band windows for spin codes {expected}")
    bands = []
    for spin in expected:
        occupied, virtual = windows[spin]
        occupied = [_integer(i, "occupied band") for i in occupied]
        virtual = [_integer(i, "virtual band") for i in virtual]
        if (not occupied or not virtual
                or np.any(np.diff(occupied) != 1) or np.any(np.diff(virtual) != 1)
                or occupied[-1] + 1 != virtual[0]):
            raise ValueError("occupied and virtual bands must form consecutive windows")
        bands.append((spin, occupied, virtual))
    return bands


def _real(token):
    return float(token.replace("D", "E").replace("d", "e"))


def _complex(token):
    if not (token.startswith("(") and token.endswith(")")):
        raise ValueError("expected C++ (real,imag) amplitude")
    real, imag = token[1:-1].split(",")
    return complex(_real(real), _real(imag))


def _numeric_lines(path, *, complex_allowed=False):
    encoding = None
    try:
        with path.open(encoding="utf-8") as stream:
            for line_number, line in enumerate(stream, 1):
                tokens = line.split()
                if not tokens:
                    continue
                complex_line = tokens[0].startswith("(")
                if ((complex_line and not complex_allowed)
                        or (encoding is not None and encoding != complex_line)):
                    raise ValueError(f"{path}:{line_number}: inconsistent real/complex format")
                encoding = complex_line
                parser = _complex if complex_line else _real
                try:
                    values = np.array([parser(token) for token in tokens])
                except ValueError as exc:
                    raise ValueError(f"{path}:{line_number}: invalid numeric value") from exc
                if not np.all(np.isfinite(values)):
                    raise ValueError(f"{path}:{line_number}: nonfinite numeric value")
                yield values
    except UnicodeError as exc:
        raise UnsupportedFormatError(f"{path}: TDA amplitude and energy files must be text") from exc


def _transitions(nk, windows):
    blocks = []
    for spin, occupied, virtual in windows:
        k, i, a = np.meshgrid(np.arange(nk), occupied, virtual, indexing="ij")
        spin_codes = np.full(k.size, spin)
        blocks.append(np.column_stack((k.ravel(), spin_codes, i.ravel(), spin_codes, a.ravel())))
    return np.concatenate(blocks)


def _local_rows(nk, windows, distribution, rank):
    """Global ph row offsets in the file's contiguous rank-local order."""
    process_row, process_col = distribution.rank_coordinates[rank]
    nprows, npcols = distribution.grid_shape
    block_size = distribution.block_size
    offset = 0
    rows = []
    for _, occupied, virtual in windows:
        nocc, nvirt = len(occupied), len(virtual)
        occ = np.arange(nocc)
        virt = np.arange(nvirt)
        occ = occ[(occ // block_size) % npcols == process_col]
        virt = virt[(virt // block_size) % nprows == process_row]
        local = occ[:, None] * nvirt + virt[None, :]
        k_offsets = np.arange(nk) * nocc * nvirt + offset
        rows.append((k_offsets[:, None] + local.ravel()).ravel())
        offset += nk * nocc * nvirt
    return np.concatenate(rows)


def read_abacus_tda(directory, *, channel, nk, windows, step=None,
                   distribution=None, atol=1e-5):
    """Read text X and energies into LRData with zero-based global KS indices.

    windows is {spin_code: (occupied_indices, virtual_indices)}. Indices follow
    the actual consecutive LR window in full KS band numbering. A spin-adapted singlet or
    triplet uses one spatial block encoded with spin code 0; openshell uses
    codes 0 and 1. nk is the spatial k count in the LR run's exact k order.

    Each amplitude file contains all roots, with one root per line. Each
    root uses spin outermost, then k, then occupied column, virtual row
    fastest. In MPI each (virtual, occupied) block is distributed with
    explicit runtime metadata. Only an undivided file _1.dat is accepted
    without that metadata. The caller must establish that this is TDA X from
    the documented writer, since these files contain no method tag. Full LR
    X/Y and truncated transition-analysis tables have no adapter here.

    Energies are converted from Ry to eV. Root norms are checked against one,
    accounting for text rounding in atol, without rescaling the amplitudes.
    """
    atol = positive_tolerance(atol)
    nk = _integer(nk, "nk", minimum=1)
    files = abacus_tda_files(directory, channel=channel, step=step, distribution=distribution)
    ordered_windows = _band_windows(windows, channel)
    energy_lines = list(_numeric_lines(files[0]))
    if len(energy_lines) != 1:
        raise ValueError(f"{files[0]}: expected one nonempty line of root energies")
    energies = energy_lines[0] * _RY_TO_EV
    if not np.all(np.isfinite(energies)):
        raise ValueError(f"{files[0]}: root energy conversion overflow")
    transitions = _transitions(nk, ordered_windows)
    nph, nroots = len(transitions), len(energies)
    if nroots > nph:
        raise ValueError("more TDA roots than dimensions in the specified particle-hole window")
    amplitudes = np.empty((nph, nroots), dtype=complex)
    assigned = np.zeros(nph, dtype=bool)
    for rank, path in enumerate(files[1:]):
        rows = (slice(None) if distribution is None
                else _local_rows(nk, ordered_windows, distribution, rank))
        width = nph if distribution is None else len(rows)
        if np.any(assigned[rows]):
            raise ValueError(f"{path}: duplicate global particle-hole indices")
        assigned[rows] = True
        count = 0
        for state, values in enumerate(_numeric_lines(path, complex_allowed=True)):
            if state >= nroots or len(values) != width:
                raise ValueError(f"{path}: wrong number of roots or amplitudes per root")
            amplitudes[rows, state] = values
            count += 1
        if count != (nroots if width else 0):
            raise ValueError(f"{path}: truncated TDA amplitude file")
    if not np.all(assigned):
        raise ValueError("missing global particle-hole indices")
    squared_norms = np.einsum("ir,ir->r", amplitudes.conj(), amplitudes).real
    bad = np.flatnonzero(~np.isfinite(squared_norms) | (abs(squared_norms - 1.0) > atol))
    if len(bad):
        root = bad[0]
        raise ValueError(f"TDA root {root} has squared norm {squared_norms[root]:.8g}, expected 1")
    return LRData(amplitudes, None, energies, transitions, "TDA", str(files[0]))
