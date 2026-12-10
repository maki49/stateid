"""Private, process-isolated adapter for IRSSG 1.0.4 and SSGReps 0.2.0.

The native Fortran driver writes fixed filenames in its working directory.
The parent provides a private directory and reads only the theoretical tables.
"""
from importlib.metadata import version
import json
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np


def _atomic_reference(cell, kpoints):
    lattice, positions, types, moments = cell
    def row(values):
        return " ".join(format(x, ".16g") for x in values)
    sites = [row([*p, *m, ion, 1]) for p, m, ion in zip(positions, moments, types)]
    Path("tbbox.in").write_text("\n".join([
        "spinpol = False", "hr_name = atomic_hr.dat", "proj:", "orbt = 2", "spincov = 2",
        f"ntau = {len(sites)}", *sites, "end projections", "kpoint:", "kmesh = 1",
        f"Nk = {len(kpoints)}", *map(row, kpoints), "end kpoint", "unit_cell:",
        *map(row, lattice), "end unit", ""]))
    n = 2 * len(sites)
    with Path("atomic_hr.dat").open("w") as out:
        out.write(f"on-site identity in one spinful s orbital per site\n{n}\n1\n1\n")
        for j in range(n):
            for i in range(n):
                out.write(f"0 0 0 {i+1} {j+1} {int(i == j)} 0\n")


def run(data):
    import irssg
    import spglib
    from irssg.ssg.find_ssg_operation import get_msg_operation
    from irssg.ssg.get_ssg_number import search4ssg
    from irssg.ssg.msg import format_msg_label, get_msg_info_from_cell

    if version("irssg") != "1.0.4":
        raise ValueError("this adapter requires irssg==1.0.4")
    cell = tuple(np.asarray(data[key]) for key in ("lattice", "positions", "types", "moments"))
    tol, tolm = data["symprec"], data["mag_symprec"]
    info = get_msg_info_from_cell(cell, symprec=tol, mag_symprec=tolm)
    symbol, bns, og = format_msg_label(info, return_pair=True)
    if not bns or not symbol:
        raise ValueError("IRSSG could not identify the magnetic space group")
    msg_info = dict(symbol=symbol, bns_number=bns, og_number=og, type=int(info["type"]),
                    uni_number=int(info["uni_number"]))
    # IRSSG exposes the BNS identifiers; take the operations from the same spglib dataset.
    magnetic = spglib.get_magnetic_symmetry_dataset(cell, symprec=tol, mag_symprec=tolm, angle_tolerance=5.0)
    if magnetic is None or magnetic.uni_number != msg_info["uni_number"]:
        raise ValueError("magnetic operations and IRSSG BNS identification disagree")
    msg_info["operations"] = [dict(rotation=w.tolist(), translation=t.tolist(), antiunitary=bool(a))
                              for w, t, a in zip(magnetic.rotations, magnetic.translations, magnetic.time_reversals)]
    if not np.any(np.linalg.norm(cell[3], axis=1) > tolm):
        if data["kpoints"]:
            raise ValueError("the ordered SSG catalogs require nonzero magnetic moments")
        Path("group.json").write_text(json.dumps(dict(irssg_version=version("irssg"), ssg_number=None,
            spin_only_group="O(3)", magnetic_space_group=msg_info)))
        return
    db = irssg.load_ssg_list()
    ops = irssg.findAllOp(cell, tol=tol, tolm=tolm)
    number = search4ssg(cell, db, tol=tol, tolm=tolm)
    if not isinstance(number, str) or not re.fullmatch(r"\d+\.\d+\.\d+\.\d+(?:\.[PL])?", number):
        raise ValueError(f"IRSSG could not identify the spin space group ({number})")
    name = irssg.get_SSG_label(number, db)
    setting = np.asarray(ops["transformation_matrix"])
    shift = np.asarray(ops["original_shift"])
    info = dict(ssg_number=number, irssg_symbol=name, magnetic_space_group=msg_info,
        parent_space_group=int(ops["Gnum"]), spin_preserving_space_group=int(ops["Hnum"]),
        conventional_from_input=setting.tolist(),
        origin_shift=shift.tolist(), irssg_version=version("irssg"))
    info["representatives_modulo_spin_only"] = [
        dict(rotation=np.rint(w).astype(int).tolist(), translation=np.asarray(t).tolist(),
             spin_rotation=np.asarray(u).tolist(), antiunitary=bool(np.linalg.det(u) < 0))
        for w, t, u in zip(ops["RotC"], ops["TauC"], ops["spin"])]
    points = np.asarray(data["kpoints"])
    if len(points):
        root = Path(data["ssgreps_root"])
        if (root / "VERSION").read_text().strip() != "0.2.0":
            raise ValueError("point ssgreps_root to the SSGReps v0.2.0 checkout")
        sys.path.insert(0, str(root / "SSGReps"))
        from ssg_database import load_database
        from SG_utils import identify_SG_lattice
        from SSGReps import load_little_group

        msg, _ = get_msg_operation(cell, ops, cell[3], tolm=tolm, tol=tol)
        irssg.generate_irssg_in(ops["Gnum"], name, symbol, cell, cell[3], ops, msg, tolm=tolm)
        _atomic_reference(cell, points)
        package = Path(irssg.__file__).resolve().parent
        env = {**os.environ, "IRVSPDATA": str(package / "data")}
        with Path("irssg.out").open("w") as out:
            proc = subprocess.run([str(package / "bin" / "irssg"), "--wann"], env=env,
                                  stdout=out, stderr=subprocess.PIPE, text=True)
        stdout = Path("irssg.out").read_text(errors="replace")
        if proc.returncode or "TOTAL END" not in stdout:
            diagnostic = proc.stderr.strip() or stdout.strip()
            raise ValueError(f"IRSSG theoretical-table calculation failed: {diagnostic[-800:]}")
        rec = load_database()[number]
        pure = identify_SG_lattice(rec["Gid"])[1] @ rec["superCell"]
        basis = np.linalg.solve(setting, pure)
        if (not np.allclose(basis, np.rint(basis), atol=1e-7, rtol=0)
                or abs(round(np.linalg.det(basis))) != 1):
            raise ValueError("little-group tables require a primitive cell of the magnetic translations")
        info.update(ssgreps_version="0.2.0", ssgreps_number=rec["ssgNum"], ssgreps_seed=0,
                    pure_translations_conventional=pure.T.tolist())
        for i, point in enumerate(points):
            lg = load_little_group(number, basis.T @ point, False, "double", rec, seed=0)
            if i == 0:
                np.savez("full.npz", rotations=lg.ssg.rotC, translations=lg.ssg.tauC, spin=lg.ssg.spin,
                         anti=np.asarray(lg.ssg.time_reversal) < 0)
            matrices = ({f"corep_{j}": v for j, v in enumerate(lg.correp_matrix)}
                        if data.get("include_matrices") else {})
            np.savez(f"little_{i}.npz", rotations=lg.rotC, translations=lg.tauC,
                     spin=lg.spin, lifts=lg.su2s, anti=np.asarray(lg.time_reversal) < 0,
                     multiplication=np.asarray(lg.mul_table) - 1, projective_factor=lg.factor,
                     bloch_characters=lg.linear_character, dimensions=lg.rep_degree,
                     torsion=lg.torsion, k_pure=basis.T @ point, **matrices)
    Path("group.json").write_text(json.dumps(info, allow_nan=False))


if __name__ == "__main__":
    run(json.loads(sys.stdin.read()))
