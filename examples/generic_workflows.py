"""Analyze inversion parity and TDA spin without reading any output files."""

import numpy as np

from stateid.models import LRData, OrbitalData, Structure, TDAData
from stateid.symmetry import AOLabel
from stateid.workflows import analyze_exciton, analyze_orbitals, analyze_tda_spin


def main():
    # At the inversion center of a triclinic cell, s is even and p is odd.
    cell = Structure(np.array([[3., 0, 0], [.4, 4., 0], [.3, .7, 5.]]),
                     np.zeros((1, 3)), ("X",))
    labels = (AOLabel(0, "X", 0, 1, 0),
              *(AOLabel(0, "X", 1, 1, m) for m in (0, 1, -1)))
    orbitals = OrbitalData(
        coefficients=np.diag([.5, 1., 1., 1.]), band_numbers=np.arange(1, 5),
        energies_ry=np.array([-1., 1., 2., 3.]), occupations=np.array([2., 0., 0., 0.]),
    )
    k = np.zeros(3)
    overlap = np.diag([4., 1., 1., 1.])
    report = analyze_orbitals(orbitals, cell=cell, ao_labels=labels, kpoint_fractional=k,
                              overlap=overlap, full_occupation=2.)
    for subspace in report["subspaces"]:
        index, = subspace["inversion_operation_indices"]
        parity = subspace["operations"][index]["character_real"]
        print(f'{subspace["name"]}  inversion = {parity:+.0f}')

    # One singlet root excites column 0 to column 1 at Gamma.
    lr = LRData(x=np.ones((1, 1)), y=None, energies_ev=np.array([2.5]),
                transitions=np.array([[0, 0, 0, 0, 1]]), method="TDA")
    tda = TDAData(
        data=lr, channel="singlet", cell=cell, ao_labels=labels,
        kpoints_fractional=k[None], weights=np.ones(1),
        orbital_coefficients=((orbitals.coefficients,),), overlaps=overlap[None],
        occupied_counts=(1,), windows={0: (range(1), range(1, 2))},
    )
    root, = analyze_exciton(tda, roots=[[1]], scope="total_state")["subspaces"]
    inversion = next(op for op in root["operations"]
                     if np.array_equal(op["rotation_fractional"], -np.eye(3)))
    spin, = analyze_tda_spin(tda)["roots"]
    print(f'root 1  inversion = {inversion["character"][0]:+.0f}  <S^2> = {spin["s2"]:.3f}')


if __name__ == "__main__":
    main()
