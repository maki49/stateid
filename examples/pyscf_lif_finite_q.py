"""Report finite-q characters for two-atom rocksalt LiF with PySCF KRHF/TDA.

Run from the repository root with PySCF 2.15.1 and stateid[symmetry]:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=src \
        python examples/pyscf_lif_finite_q.py

The small GTH basis and four-point line mesh serve as a symmetry check.
"""

import json

import numpy as np


def main():
    from pyscf import df, lib
    from pyscf.pbc import gto, scf
    from pyscf.pbc.tdscf.krhf import TDA
    from stateid.pyscf_exciton import analyze_pyscf_tda

    lib.num_threads(1)
    # If A contains the original direct-space primitive vectors as rows,
    # A_new = U A and k_new = U k for reciprocal fractional columns.
    # U sends the Γ–X line, (t,0,t), onto (0,0,t).
    primitive = (4.027177 / 2) * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    change = np.array([[0, 1, 0], [-1, 0, 1], [0, 0, 1]])
    lattice = change @ primitive
    # Real-space fractional columns transform by U^{-T}.
    fluorine = np.mod(np.linalg.solve(change.T, [0.5, 0.5, 0.5]), 1.0) @ lattice
    cell = gto.Cell(
        atom=[("Li", [0., 0., 0.]), ("F", fluorine)], a=lattice, unit="Angstrom",
        basis="gth-szv", pseudo={"Li": "gth-pbe-q1", "F": "gth-pbe"},
        precision=1e-8, verbose=0,
    ).build()
    kpoints = cell.make_kpts([1, 1, 4], wrap_around=True)
    mf = scf.KRHF(cell, kpoints, exxdiv=None).density_fit(auxbasis=df.aug_etb(cell))
    mf.conv_tol = 1e-10
    mf.chkfile = None
    mf.kernel()
    if not mf.converged:
        raise RuntimeError("PySCF KRHF did not converge")

    # In the PySCF convention q=k[0]-k[kshift]. The two sectors are
    # the negative Γ–X midpoint and X, modulo a reciprocal lattice vector.
    td = TDA(mf, kshift_lst=[1, 2])
    td.nstates, td.conv_tol = 12, 1e-9
    td.kernel()
    reports = []
    for shift, roots in ((1, [[1, 2], [3]]), (2, [[1, 2]])):
        report = analyze_pyscf_tda(td, kshift=shift, roots=roots, scope="total_state")
        report["q_rocksalt_primitive_fractional"] = np.linalg.solve(
            change, report["q_fractional"],
        ).tolist()
        # A polar vector along Gamma-X carries A1 on the line. Its transverse
        # components carry E on the line and Eu (odd inversion parity) at X.
        axis = np.linalg.solve(lattice, report["q_fractional"])
        axis /= np.linalg.norm(axis)
        assert report["little_group_order"] == (8 if shift == 1 else 16)
        for subspace in report["subspaces"]:
            for op in subspace["operations"]:
                rot = lattice.T @ np.asarray(op["rotation_fractional"]) @ np.linalg.inv(lattice.T)
                longitudinal = axis @ rot @ axis
                expected = np.trace(rot) - longitudinal if len(subspace["roots"]) == 2 else longitudinal
                np.testing.assert_allclose(complex(*op["character"]), expected, atol=1e-5, rtol=0)
        reports.append(report)
    print(json.dumps({"reports": reports}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
