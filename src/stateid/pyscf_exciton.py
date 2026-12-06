"""Convenience entry point for spatial characters of periodic PySCF TDA roots."""

from stateid.io.pyscf import read_pyscf_tda
from stateid.workflows import analyze_exciton


def analyze_pyscf_tda(td, *, kshift, roots, scope="excitation_operator",
                      atol=1e-5, energy_atol_ev=1e-3, symprec=1e-6):
    """Read one solved PySCF momentum sector and analyze one-based root groups."""
    calculation = read_pyscf_tda(td, kshift=kshift)
    report = analyze_exciton(calculation, roots=roots, scope=scope, atol=atol,
                             energy_atol_ev=energy_atol_ev, symprec=symprec)
    for key in ("backend", "pyscf_version", "kshift"):
        report[key] = calculation.metadata[key]
    return report
