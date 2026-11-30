from .abacus import AbacusReader, UnsupportedFormatError, read_gamma_wavefunctions, read_wavefunctions
from .abacus_lr import AbacusLRDistribution, abacus_tda_files, read_abacus_tda
from .arrays import read_lr_npz, read_overlap_npy
from .csr import iter_csr, read_csr
from .models import LRData, OrbitalData, OutputReader

__all__ = ["AbacusReader", "UnsupportedFormatError", "read_gamma_wavefunctions", "read_wavefunctions", "iter_csr", "read_csr",
           "read_lr_npz", "read_overlap_npy", "LRData", "OrbitalData", "OutputReader",
           "AbacusLRDistribution", "abacus_tda_files", "read_abacus_tda"]

__all__ += ["read_transition_analysis", "Transition", "TransitionState"]

from .ao_labels import read_ao_labels
__all__ += ["read_ao_labels"]


def __getattr__(name):
    # Keep the CLI module unloaded for python -m stateid.io.abacus_transitions.
    if name in {"read_transition_analysis", "Transition", "TransitionState"}:
        from importlib import import_module
        return getattr(import_module(".abacus_transitions", __name__), name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

from .metadata import (AbacusStructure, KPointData, read_structure, read_kpoints_info,
                       read_input_parameters, read_scf_log)
__all__ += ["AbacusStructure", "KPointData", "read_structure", "read_kpoints_info",
            "read_input_parameters", "read_scf_log"]

from .abacus import read_multik_wavefunctions
__all__ += ["read_multik_wavefunctions"]

from .abacus_calculation import AbacusTDACalculation, read_abacus_tda_calculation
__all__ += ["AbacusTDACalculation", "read_abacus_tda_calculation"]
