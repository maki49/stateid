"""Check the symmetry of actual PySCF KRHF/TDA roots at q = +/- a3*/3.

Run from the repository root with PySCF 2.15.1 and stateid[symmetry]:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=src \
        python examples/pyscf_finite_q.py

The periodic helium array and its minimal s+p basis are a numerical test
model. The excitation energies depend on the chosen cell and basis.
"""

import numpy as np
from numpy.testing import assert_allclose


def _build_tda():
    from pyscf import lib
    from pyscf.pbc import gto, scf
    from pyscf.pbc.tdscf import krhf

    lib.num_threads(1)
    cell = gto.Cell(
        atom="He 0 0 0",
        a=np.diag([5.0, 5.0, 4.0]),
        unit="Angstrom",
        basis={"He": [[0, [1.6, 1.0]], [1, [0.7, 1.0]]]},
        precision=1e-9,
        verbose=0,
    ).build()
    kpts = cell.make_kpts([1, 1, 3], wrap_around=True)
    mf = scf.KRHF(cell, kpts, exxdiv=None).density_fit()
    mf.conv_tol = 1e-11
    mf.kernel()
    if not mf.converged:
        raise RuntimeError("PySCF KRHF did not converge")

    td = krhf.TDA(mf, kshift_lst=[1, 2])
    td.nstates = 9  # 3 k points × 1 occupied × 3 virtual spatial orbitals
    td.conv_tol = 1e-10
    td.kernel()
    if not np.all(td.converged):
        raise RuntimeError("PySCF TDA did not converge for each selected root")
    return td


def _ao_translation_phases(mf):
    """Measure the active a3 translation and verify a C4 action on the AOs."""
    cell = mf.cell
    labels = [label[2:] for label in cell.ao_labels(fmt=False)]
    if labels != [("1s", ""), ("2p", "x"), ("2p", "y"), ("2p", "z")]:
        raise ValueError(f"unexpected order for the model s+p basis: {labels}")
    probes = np.array([[.41, .23, .11], [-.17, .29, .37], [.28, -.35, .14]])

    def evaluate(positions):
        return np.asarray(cell.pbc_eval_gto("GTOval_sph", positions, kpts=mf.kpts))

    orbitals = evaluate(probes)
    lattice_vector = cell.lattice_vectors()[2]  # eval_gto takes Bohr
    translated = evaluate(probes - lattice_vector)
    phases = np.einsum("kri,kri->k", orbitals.conj(), translated)
    phases /= np.einsum("kri,kri->k", orbitals.conj(), orbitals)
    assert_allclose(translated, phases[:, None, None] * orbitals, atol=1e-11)
    assert_allclose(phases, np.exp(-1j * (mf.kpts @ lattice_vector)), atol=1e-11)

    quarter_turn = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    ao_rotation = np.eye(4)
    ao_rotation[1:, 1:] = quarter_turn
    assert_allclose(evaluate(probes @ quarter_turn), orbitals @ ao_rotation, atol=1e-11)
    return phases, quarter_turn


def _translation_character(x, root_numbers, pair_phases, expected_phase):
    """Project a lattice translation measured on PySCF Bloch sums."""
    selected = x[:, :, np.asarray(root_numbers) - 1]
    transformed = selected * pair_phases[:, None, None]
    flat = selected.reshape(-1, len(root_numbers))
    matrix = flat.conj().T @ transformed.reshape(flat.shape)
    assert_allclose(matrix, expected_phase * np.eye(len(root_numbers)), atol=1e-10)
    assert_allclose(transformed, expected_phase * selected, atol=1e-10)
    return np.trace(matrix)


def main():
    from pyscf import __version__ as pyscf_version
    from pyscf.pbc.lib.kpts_helper import get_kconserv_ria
    from stateid.io.pyscf import read_pyscf_tda
    from stateid.workflows import analyze_exciton

    td = _build_tda()
    mf = td._scf
    partners = get_kconserv_ria(mf.cell, mf.kpts)
    phases, quarter_turn = _ao_translation_phases(mf)
    # In C4v, (x,y) carry the E irrep and z carries A1.
    root_groups = [[1, 2], [3]]

    print(f"PySCF {pyscf_version} · one-He tetragonal cell · 1×1×3 k mesh")
    for i, kshift in enumerate(td.kshift_lst):
        # PySCF returns a spin-adapted spatial vector with 2||X||² = 1.
        x = np.stack([np.asarray(root_x).reshape(3, -1) for root_x, _ in td.xy[i]], axis=-1)
        x *= np.sqrt(2)
        flat = x.reshape(-1, x.shape[-1])
        assert_allclose(flat.conj().T @ flat, np.eye(9), atol=1e-10)
        sector = read_pyscf_tda(td, kshift=kshift)
        report = analyze_exciton(sector, roots=root_groups)
        q = np.asarray(report["q_fractional"])
        q -= np.rint(q)
        assert_allclose(q, [0, 0, (-1 if i == 0 else 1) / 3], atol=1e-10)
        assert_allclose(report["electron_k_indices"], partners[kshift], atol=0, rtol=0)
        partner_k = np.asarray(report["electron_kpoints"])
        separation = partner_k - np.asarray(report["hole_kpoints"]) - q
        assert_allclose(separation, np.rint(separation), atol=1e-10)

        pair_phases = phases[partners[kshift]] * phases.conj()
        translation_phase = np.exp(-2j * np.pi * q[2])
        print(f"q_z={q[2]:+.9f} in reciprocal fractional coordinates")
        for subspace, label in zip(report["subspaces"], ("E", "A1")):
            operations = subspace["operations"]
            rotations = np.asarray([op["rotation_fractional"] for op in operations])
            quarter_turn_indices = np.flatnonzero(np.all(rotations == quarter_turn, axis=(1, 2)))
            if len(rotations) != 8 or len(quarter_turn_indices) != 1:
                raise ValueError("expected the C4v little group with a quarter turn")
            expected = np.trace(rotations[:, :2, :2], axis1=1, axis2=2) if label == "E" else np.ones(8)
            characters = np.asarray([complex(*op["character"]) for op in operations])
            assert_allclose(characters, expected, atol=1e-8)
            eigenvalues = np.asarray(operations[quarter_turn_indices[0]]["eigenvalues"])
            assert_allclose(eigenvalues[:, 0], 0 if label == "E" else 1, atol=1e-8)
            assert_allclose(np.sort(eigenvalues[:, 1]), [-1, 1] if label == "E" else [0], atol=1e-8)
            assert list(subspace["irreps"].values()) == [1], subspace["irreps"]
            root_numbers = subspace["roots"]
            translation = _translation_character(x, root_numbers, pair_phases, translation_phase)
            closure = max(op["closure_error"] for op in operations)
            energies = np.array(subspace["energies_ev"])
            print(f"  roots {root_numbers} {label}: {energies.round(8)} eV, "
                  f"closure {closure:.2e}, χ({{I|a3}})={translation:.9f}")

    shift_difference = float(np.max(np.abs(td.e[0] - td.e[1])))
    assert_allclose(td.e[0], td.e[1], rtol=0, atol=1e-9)
    print(f"Max energy difference across q and −q: {shift_difference:.2e} Ha")


if __name__ == "__main__":
    main()
