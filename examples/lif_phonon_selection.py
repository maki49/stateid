"""LiF spatial selection rules from the supplied ABACUS orbitals, TDA roots and forces.

    python -m pip install -e '.[phonons,labels]'
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python examples/lif_phonon_selection.py
"""

from pathlib import Path

import numpy as np

from stateid.io import solve_phonopy_modes
from stateid.models import AOLabel, LRData, Structure, TDAData
from stateid.symmetry import (
    analyze_optical_transition, analyze_phonon_modes, analyze_phonon_scattering,
    irrep_labels, optical_phonon_qpoints,
)
from stateid.workflows import project_excitons


FIXTURE = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "lif_phonons"


def lif_frame(sector):
    """Load one of the three sectors sharing the same 8 k points and KS gauge."""
    with np.load(FIXTURE / "tda.npz") as data:
        cell = Structure(data["lattice"], data["positions"], ("Li", "F"))
        labels = tuple(AOLabel(i, cell.species[i], ell, zeta, m)
                       for i, ell, zeta, m in data["ao_labels"])
        lr = LRData(data[f"{sector}_x"], None, data[f"{sector}_energies_ev"],
                    data["transitions"], "TDA", converged=data[f"{sector}_residuals_ry"] < 1e-10)
        return TDAData(lr, "singlet", data["kpoints"], data["weights"], (tuple(data["c"]),),
                       data["s"], (5,), {0: (range(5), range(5, 6))}, cell, labels, unreduced=True,
                       q_fractional=data[f"{sector}_q"], electron_k_indices=data[f"{sector}_electrons"])


def lif_phonon():
    import phonopy

    return phonopy.load(FIXTURE / "phonopy_params.yaml", is_nac=False,
                        fc_calculator="traditional", symmetrize_fc=True)


def names(reference, cell, sector):
    return irrep_labels(reference, cell.lattice_angstrom, cell.fractional_positions,
                        cell.species_ids, sector).labels


def polarization(rule, axis):
    """Identify the calculated subspaces relative to the cubic Gamma-L or Gamma-X axis."""
    longitudinal = np.outer(axis, axis)
    directions = []
    for channel in rule.polarizations:
        if channel.multiplicity:
            if np.allclose(channel.projector, longitudinal):
                directions.append("parallel")
            else:
                np.testing.assert_allclose(channel.projector, np.eye(3) - longitudinal, atol=1e-8)
                directions.append("perpendicular")
    return "+".join(directions) or "forbidden"


def main():
    phonon = lif_phonon()
    states = {
        "GM": project_excitons(lif_frame("GM"), roots=[[1, 2, 3], [4, 5, 6]], scope="total_state"),
        "L": project_excitons(lif_frame("L"), roots=[[1, 2], [5]], scope="total_state"),
        "X": project_excitons(lif_frame("X"), roots=[[1, 2]], scope="total_state"),
    }
    bright, dark = states["GM"]
    gamma_labels = names(bright.symmetry.reference, bright.cell, "GM")
    dipole = analyze_optical_transition(bright).dipole
    dipole_labels = names(dipole.reference, bright.cell, "GM")
    print("GM electric dipole", {dipole_labels[k]: n for k, n in dipole.match.multiplicities.items()})
    for state in (bright, dark):
        direct = analyze_optical_transition(state)
        print("GM", state.roots, gamma_labels[state.symmetry.match.irrep],
              f"{state.energies_ev[0]:.6f} eV, direct invariants = {direct.multiplicity}")

    for sector in ("L", "X"):
        first = states[sector][0]
        # Both points satisfy +Q = -Q modulo G. Solve only once per point.
        q, = optical_phonon_qpoints(first)
        modes = solve_phonopy_modes(phonon, q)
        groups = analyze_phonon_modes(modes)
        electronic = names(first.symmetry.reference, first.cell, sector)
        vibrational = names(groups[0].symmetry.reference, modes.cell, sector)
        axis = np.linalg.solve(modes.cell.lattice_angstrom, q)
        axis /= np.linalg.norm(axis)
        for state in states[sector]:
            print(f"\n{sector} {state.roots} {electronic[state.symmetry.match.irrep]} "
                  f"{state.energies_ev[0]:.6f} eV, q = {q}, axis = {axis.round(4)}")
            print("bands     THz     phonon   to GM4-    light emission with phonon emission")
            for mode in groups:
                scatter = analyze_phonon_scattering(state, bright, mode, process="emission")
                optical = analyze_optical_transition(state, phonon=mode, process="emission")
                print(f"{str(mode.bands):9} {mode.frequencies_thz.mean():7.4f} "
                      f"{vibrational[mode.symmetry.match.irrep]:8} {scatter.multiplicity:6}     "
                      f"{polarization(optical, axis)} (n={optical.multiplicity})")

    # A strict intersection of three different little groups, without a photon.
    initial, final = states["L"][0], states["X"][0]
    q = final.symmetry.reference.group.kpoint - initial.symmetry.reference.group.kpoint
    print(f"\nL -> X, phonon absorption, q = {q}")
    for mode in analyze_phonon_modes(solve_phonopy_modes(phonon, q)):
        rule = analyze_phonon_scattering(initial, final, mode)
        print(f"bands {mode.bands}, |H| = {rule.common_group.order}, n = {rule.multiplicity}")


if __name__ == "__main__":
    main()
