"""Optional phonopy solver adapter. Symmetry analysis uses only PhononModes."""

from stateid._validation import positive_tolerance
from stateid.models import PhononModes, Structure
from stateid.symmetry.groups import real_array


def solve_phonopy_modes(phonon, q_fractional):
    """Diagonalize one q using a configured phonopy.Phonopy with force constants.

    Keep phonopy's primitive basis, atom order and phases. Frequencies are
    in THz even if phonopy has a custom output conversion. At Gamma use the
    analytic matrix, without a direction-dependent non-analytic correction.
    """
    try:
        from phonopy.interface.calculator import get_calculator_physical_units
    except ImportError as exc:
        raise ImportError("install stateid[phonons] to solve modes with phonopy") from exc

    q = real_array(q_fractional, (3,), "q_fractional")
    primitive = phonon.primitive
    units = get_calculator_physical_units(phonon.calculator)
    cell = Structure(primitive.cell * units.distance_to_A, primitive.scaled_positions.copy(),
                     tuple(primitive.symbols), source="phonopy primitive")
    factor = positive_tolerance(phonon.unit_conversion_factor, "phonopy unit conversion factor")
    result = phonon.run_qpoints([q], with_eigenvectors=True)
    return PhononModes(cell, q, result.eigenvectors[0].copy(), "phonopy",
                       result.frequencies[0] * (units.factor / factor), masses=primitive.masses.copy())
