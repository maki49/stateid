"""Read one solved periodic restricted PySCF TDA sector into stateid models."""

from functools import partial
from numbers import Integral

import numpy as np

from stateid.models import LRData, Structure, TDAData
from stateid.models.data import paired_electron_indices


def _ao_matrices(cell, rotation, translation, points, _target_points):
    """Active Gaussian AO maps in PySCF order. Its cell gauge is periodic in G."""
    from pyscf.pbc.symm.space_group import SPGElement
    from pyscf.pbc.symm.symmetry import make_Dmats, transform_mo_coeff

    op = SPGElement(rotation, translation)
    dmats, _ = make_Dmats(cell, [op.a2r(cell).rot])
    identity = np.eye(cell.nao_nr())
    try:
        return [transform_mo_coeff(cell, k, identity, op, dmats[0]) for k in points]
    except AssertionError as exc:
        raise ValueError("PySCF could not map the atoms and AO shells under the operation") from exc


def read_pyscf_tda(td, *, kshift):
    """Read all roots at one PySCF kshift, retaining their solver order and convergence.

    PySCF stores X[k_h][occupied, virtual at k_e] in a restricted spatial basis
    with 2||X||² = 1. The returned TDAData uses unit-norm spin-adapted amplitudes.
    """
    import pyscf
    from pyscf.data.nist import HARTREE2EV
    from pyscf.pbc.lib.kpts_helper import get_kconserv_ria
    from pyscf.pbc.tdscf.krhf import TDA

    if not isinstance(td, TDA):
        raise ValueError("expected PySCF periodic restricted TDA")
    mf = td._scf
    cell = mf.cell
    if cell.dimension != 3 or not mf.converged or td.xy is None or td.e is None:
        raise ValueError("expected a converged 3D periodic SCF and solved TDA roots")
    if not isinstance(td.singlet, (bool, np.bool_)):
        raise ValueError("select a closed-shell singlet or triplet TDA channel")
    if not isinstance(mf.kpts, np.ndarray) or mf.kpts.ndim != 2 or mf.kpts.shape[1] != 3:
        raise ValueError("PySCF TDA requires an explicit full k mesh")
    points = cell.get_scaled_kpts(mf.kpts)
    nk = len(points)
    shifts = list(td.kshift_lst)
    if (isinstance(kshift, (bool, np.bool_)) or not isinstance(kshift, Integral)
            or not 0 <= kshift < nk or shifts.count(kshift) != 1):
        raise ValueError("kshift must identify one solved PySCF mesh index")
    if any(values is None or len(values) != len(shifts) for values in (td.e, td.xy, td.converged)):
        raise ValueError("expected energies, amplitudes and convergence flags for each solved sector")
    sector = shifts.index(kshift)
    # PySCF uses k_h - k_e = k[shift] - k[0] modulo G.
    electrons = get_kconserv_ria(cell, mf.kpts)[kshift]
    q = points[0] - points[kshift]
    q -= np.rint(q)
    electrons = paired_electron_indices(points, q, electrons, atol=1e-8)

    coefficients, counts, virtual = [], [], []
    metadata = dict(backend="pyscf", pyscf_version=pyscf.__version__, kshift=int(kshift))
    if len(mf.mo_coeff) != nk or len(mf.mo_occ) != nk:
        raise ValueError("expected one orbital coefficient and occupation array per k point")
    for k, (c, occupations) in enumerate(zip(mf.mo_coeff, mf.mo_occ)):
        c, occupations = np.asarray(c), np.asarray(occupations)
        if c.ndim != 2 or occupations.shape != (c.shape[1],) or not np.all(np.isin(occupations, (0, 2))):
            raise ValueError("restricted TDA requires an occupation of zero or two per orbital")
        occ = np.flatnonzero(occupations == 2)
        virt = np.flatnonzero(occupations == 0)
        order = np.r_[occ, virt]
        if not np.array_equal(order, np.arange(len(order))):
            # PySCF enumerates each masked subspace in the original column order.
            c = c[:, order]
            metadata.setdefault("source_band_numbers", {})[str(k)] = (order + 1).tolist()
        coefficients.append(c)
        counts.append(len(occ))
        virtual.append(range(len(occ), len(order)))

    transitions, shapes = [], []
    for k, electron in enumerate(electrons):
        no, nv = counts[k], len(virtual[electron])
        shapes.append((no, nv))
        i, a = np.indices((no, nv)).reshape(2, -1)
        rows = np.zeros((len(i), 5), dtype=int)
        rows[:, 0], rows[:, 2], rows[:, 4] = k, i, a + counts[electron]
        transitions.append(rows)
    energies = np.asarray(td.e[sector]) * HARTREE2EV
    roots = td.xy[sector]
    if not len(roots) or energies.shape != (len(roots),):
        raise ValueError("expected one excitation energy per returned TDA root")
    columns = []
    for number, (x, y) in enumerate(roots, 1):
        if np.any(y) or len(x) != nk or any(np.shape(block) != shape for block, shape in zip(x, shapes)):
            raise ValueError(f"root {number}: expected resonant amplitudes on the paired MO windows")
        columns.append(np.concatenate([np.ravel(block) for block in x]))
    data = LRData(x=np.sqrt(2.) * np.column_stack(columns), y=None, energies_ev=energies,
                  transitions=np.concatenate(transitions), method="TDA",
                  converged=np.asarray(td.converged[sector]))
    structure = Structure(cell.lattice_vectors(unit="Angstrom"), cell.get_scaled_atom_coords(),
                          tuple(cell.atom_symbol(i) for i in range(cell.natm)))
    return TDAData(
        data=data, channel="singlet" if td.singlet else "triplet", cell=structure,
        kpoints_fractional=points, weights=np.full(nk, 1. / nk), unreduced=True,
        q_fractional=q, electron_k_indices=electrons, orbital_coefficients=(tuple(coefficients),),
        overlaps=mf.get_ovlp(), occupied_counts=(tuple(counts),),
        windows={0: (tuple(range(n) for n in counts), tuple(virtual))},
        ao_matrix_builder=partial(_ao_matrices, cell), metadata=metadata,
    )
