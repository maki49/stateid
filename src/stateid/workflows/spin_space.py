"""SOC-free spin-1/2 reference tables from a structure and Cartesian site moments."""
from dataclasses import replace
from importlib.util import find_spec
import json
from pathlib import Path
import os
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from stateid._validation import positive_tolerance
from stateid.symmetry.groups import real_array
from stateid.symmetry.spin_space import align_spin_frame, compare_spin_tables


def spin_space_references(cell, magnetic_moments, kpoints=(), *, ssgreps_root=None, spin_frame=None,
                          symprec=1e-6, mag_symprec=1e-5, bloch_phase=1, include_matrices=False):
    """Identify the SSG and BNS group. Optionally return aligned small-corep tables.

    Input lattice vectors are rows, k uses input reciprocal fractions, and moments
    are Cartesian vectors in mu_B. Spin frame columns express the SSGReps axes in
    material spin coordinates. All callers retain their cwd and module search path.
    """
    from stateid.io.irssg_tables import read_native_tables

    if not isinstance(include_matrices, bool):
        raise ValueError("include_matrices must be a boolean")
    for value, name in ((symprec, "symprec"), (mag_symprec, "mag_symprec")):
        if isinstance(value, bool) or not isinstance(value, (float, int, np.number)):
            raise ValueError(f"{name} must be a positive number")
        positive_tolerance(value, name)
    if isinstance(bloch_phase, bool) or bloch_phase not in (-1, 1):
        raise ValueError("bloch_phase must be +1 or -1")
    if isinstance(cell.species, (str, bytes)):
        raise ValueError("species must contain one name per atom")
    n = len(cell.species)
    lattice = real_array(cell.lattice_angstrom, (3, 3), "lattice_angstrom")
    positions = real_array(cell.fractional_positions, (n, 3), "fractional_positions")
    if (not n or np.linalg.matrix_rank(lattice) != 3
            or not all(isinstance(s, str) and s.strip() for s in cell.species)):
        raise ValueError("supply a nonsingular cell with one species name per atom")
    cell = replace(cell, lattice_angstrom=lattice, fractional_positions=positions)
    if (magnetic_moments is None or np.asarray(magnetic_moments).dtype.kind not in "iuf"
            or any(isinstance(x, (bool, np.bool_)) for x in np.asarray(magnetic_moments, dtype=object).flat)):
        raise ValueError("supply Cartesian magnetic_moments in atom order")
    moments = real_array(magnetic_moments, (n, 3), "magnetic_moments")
    points = [real_array(k, (3,), "kpoint") for k in kpoints]
    if (spin_frame is not None or include_matrices) and not points:
        raise ValueError("spin_frame and include_matrices require one or more kpoints")
    root = ssgreps_root or os.environ.get("STATEID_SSGREPS_ROOT")
    if points and (not root or not (Path(root) / "VERSION").is_file()):
        raise ValueError("set ssgreps_root or STATEID_SSGREPS_ROOT to a SSGReps v0.2.0 checkout")
    if find_spec("irssg") is None:
        raise ImportError("install stateid[spin-space] for IRSSG discovery")
    request = dict(lattice=lattice.tolist(), positions=positions.tolist(), types=cell.species_ids.tolist(),
                   moments=moments.tolist(), kpoints=[(bloch_phase*k).tolist() for k in points],
                   ssgreps_root=str(Path(root).resolve()) if root else None,
                   symprec=float(symprec), mag_symprec=float(mag_symprec), include_matrices=include_matrices)
    worker = Path(__file__).resolve().parents[1] / "io" / "_spin_space_native.py"
    with TemporaryDirectory(prefix="stateid-ssg-") as tmp:
        path = Path(tmp)
        proc = subprocess.run([sys.executable, str(worker)], cwd=tmp, input=json.dumps(request),
                              capture_output=True, text=True)
        if proc.returncode or not (path / "group.json").is_file():
            diagnostic = (proc.stderr.strip() or proc.stdout.strip()).splitlines()
            raise ValueError("spin-space backend failed: " + (diagnostic[-1] if diagnostic else
                             f"process exited with status {proc.returncode}"))
        info = json.loads((path / "group.json").read_text())
        info.update(symprec_angstrom=symprec, mag_symprec_ub=mag_symprec)
        if not points:
            return info, ()
        native, ir_tables = read_native_tables((path / "irssg.out").read_text())
        if len(ir_tables) != len(points):
            raise ValueError("IRSSG returned an unexpected number of k-point tables")
        setting = np.asarray(info["conventional_from_input"])
        origin = np.asarray(info["origin_shift"])
        with np.load(path / "full.npz") as ops:
            frame = align_spin_frame(cell, moments, ops, setting, origin, native, frame=spin_frame,
                                     symprec=symprec, mag_symprec=mag_symprec)
        info["ssgreps_spin_frame"] = frame.tolist()
        tables = []
        for i, (k, ir_table) in enumerate(zip(points, ir_tables)):
            with np.load(path / f"little_{i}.npz") as data:
                tables.append(compare_spin_tables(data, native, ir_table, setting, origin, frame, k,
                                                  bloch_phase=bloch_phase))
        return info, tuple(tables)
