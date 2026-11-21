"""One sampled-k scalar ABACUS SCF workflow, independent of CLI handling."""
import hashlib
import numpy as np
from stateid.io import (read_structure,read_scf_log,read_input_parameters,
    read_kpoints_info,read_wavefunctions,read_ao_labels,read_csr)
from stateid.realspace import k_cartesian_to_fractional
from stateid.bands import select_band_edges
from stateid.symmetry import (symmetry_from_structure,spgrep_irreps,
    build_bloch_ao_operation,analyze_little_group,c3v_labels,irrep_labels)
from stateid import __version__


def _maxabs(a):
    return float(np.max(np.abs(a)))


def analyze_abacus_little_group(config):
    """Load only the requested k/spin WFC; validate then report KS symmetry.

    Currently requires single-step scalar SCF, modern complex text WFC, explicit
    primitive-cell geometry, and complete s/p/d shells. No ABACUS execution,
    global band-edge search, spin multiplicity, or total excited-state label.
    """
    run = config.run_directory
    out = run/f'OUT.{config.suffix}'
    files = [config.source,run/'STRU',out/'STRU_FINAL',out/'running_scf.log',
             out/'INPUT.info',out/'KPT.info',out/'Orbital',out/'srg1_nao.csr']
    meta = read_scf_log(out/'running_scf.log')
    if not meta['converged']:
        raise ValueError('SCF did not converge')
    inp = read_input_parameters(out/'INPUT.info')
    if inp.get('basis_type') != 'lcao' or inp.get('calculation') != 'scf':
        raise ValueError('workflow requires a single LCAO SCF calculation')
    nspin = int(inp['nspin'])
    if nspin not in (1,2) or inp.get('gamma_only') not in {'0','false'}:
        raise ValueError('workflow requires scalar nspin=1/2 and gamma_only=0 complex WFC')
    if nspin == 1:
        if config.spin != 'unspecified':
            raise ValueError('nspin=1 requires spin=unspecified')
        channel = 0
    else:
        if config.spin not in {'alpha','beta'}:
            raise ValueError('nspin=2 requires an explicit alpha/beta spin')
        channel = ('alpha','beta').index(config.spin)
    cell = read_structure(run/'STRU')
    final = read_structure(out/'STRU_FINAL')
    delta = final.fractional_positions-cell.fractional_positions if final.species==cell.species else None
    if (delta is None or _maxabs(final.lattice_angstrom-cell.lattice_angstrom)>1e-7
            or _maxabs(delta-np.rint(delta))>1e-7):
        raise ValueError('input/final structure mismatch')
    points = read_kpoints_info(out/'KPT.info')
    if config.k_index is not None:
        candidates = np.flatnonzero(points.indices==config.k_index)
    else:
        delta = points.fractional-np.array(config.k_fractional)
        candidates = np.flatnonzero(np.max(abs(delta-np.rint(delta)),axis=1)<1e-7)
    if len(candidates) != 1:
        raise ValueError('requested k point must match exactly one sampled KPT.info row')
    ik = int(candidates[0]); k = points.fractional[ik]
    spin_suffix = f's{channel+1}' if nspin==2 else ''
    wfc_path = out/'WFC'/f'wfk{ik+1}{spin_suffix}g1_nao.txt'
    files.append(wfc_path)
    data = read_wavefunctions(wfc_path,format='k_text',spin=config.spin)
    if (data.k_index != channel*len(points.indices)+ik+1 or
            _maxabs(k_cartesian_to_fractional(data.k_cartesian,cell.lattice_vectors)-k)>1e-7):
        raise ValueError('WFC k index/coordinate disagrees with metadata')
    labels = read_ao_labels(out/'Orbital')
    sr = read_csr(out/'srg1_nao.csr')
    sk = sr.to_k(k); c = data.coefficients
    if c.shape[0] != len(labels) or sr.basis_size != len(labels):
        raise ValueError('C/S/AO label dimensions differ')
    if sr.lattice_vectors is not None:
        if _maxabs(sr.lattice_vectors*sr.lattice_constant_angstrom-cell.lattice_angstrom)>1e-5:
            raise ValueError('CSR/STRU physical cell mismatch')
    norm_error = _maxabs(c.conj().T@sk@c-np.eye(c.shape[1]))
    if norm_error>config.atol:
        raise ValueError(f'raw orbitals are not S-orthonormal: {norm_error:.3g}')
    w,t = symmetry_from_structure(cell.lattice_angstrom,cell.fractional_positions,
                                  cell.species_ids,symprec=config.symprec)
    ref = spgrep_irreps(w,t,k)
    ops = [build_bloch_ao_operation(cell.fractional_positions,cell.lattice_angstrom,
        cell.species,labels,wg,k,translation_fractional=tg,symprec=config.symprec)
        for wg,tg in zip(ref.group.rotations,ref.group.translations)]
    names = None
    if config.labels == 'c3v':
        names = c3v_labels(ref,atol=config.atol)
    elif config.labels == 'irrep':
        names = irrep_labels(ref,cell.lattice_angstrom,cell.fractional_positions,
            cell.species_ids,config.kpoint_name,symprec=config.symprec,atol=config.atol)
    edge_info = None
    if config.selection == 'band_edges':
        scale = config.full_occupation
        if scale is None:
            scale = (2 if nspin==1 else 1)*float(points.weights[ik])
        edges = select_band_edges(data.energies_ry,data.occupations,full_occupation=scale,
            energy_tol=config.energy_tol_ry,occupation_tol=config.occupation_tol)
        chosen = [('local_valence_edge',edges.valence_indices),
                  ('local_conduction_edge',edges.conduction_indices)]
        edge_info = dict(gap_ry=edges.gap,full_occupation_raw=scale)
    else:
        lookup = {int(b):j for j,b in enumerate(data.band_numbers)}
        chosen = []
        for j,block in enumerate(config.bands):
            if any(b not in lookup for b in block):
                raise ValueError('requested band label is absent from WFC')
            chosen.append((f'subspace_{j+1}',np.array([lookup[b] for b in block])))
    checks = dict(raw_normalization_maxabs=norm_error)
    if config.verify_hamiltonian:
        hpath = out/f'hrs{channel+1}g1_nao.csr'
        files.append(hpath)
        hk = read_csr(hpath).to_k(k)
        if hk.shape != sk.shape:
            raise ValueError('H/S dimensions differ')
        checks['eigen_equation_maxabs_ry'] = _maxabs(hk@c-(sk@c)*data.energies_ry)
        checks['hamiltonian_covariance_maxabs_ry'] = max(_maxabs(op.matrix.conj().T@hk@op.matrix-hk) for op in ops)
        if max(checks[key] for key in checks if key.endswith('_ry'))>config.hamiltonian_tol_ry:
            raise ValueError('H/C/S consistency or Hamiltonian covariance exceeds tolerance')
    analyses = []
    for title,bands in chosen:
        result = analyze_little_group(c[:,bands],ops,ref,sk,atol=config.atol)
        if not result.match.valid:
            raise ValueError(f'{title}: invalid irrep character decomposition')
        operations = []
        for j,(wg,tg,op,rep) in enumerate(zip(ref.group.rotations,ref.group.translations,ops,result.representations)):
            values = rep.eigenvalues
            operations.append(dict(index=j,rotation_fractional=wg.tolist(),
                translation_fractional=tg.tolist(),character_real=rep.character.real,
                character_imag=rep.character.imag,eigenvalues_real=values.real.tolist(),
                eigenvalues_imag=values.imag.tolist(),closure_error=rep.closure_error,
                ao_metric_error=rep.ao_metric_error,
                max_atom_error_angstrom=float(np.max(op.ao_operation.atom_errors))))
        analyses.append(dict(name=title,band_numbers=data.band_numbers[bands].tolist(),
            energies_ry=data.energies_ry[bands].tolist(),occupations_raw=data.occupations[bands].tolist(),
            irreps={names.labels[key] if names else key:n for key,n in result.match.multiplicities.items()},
            local_irrep_ids=result.match.multiplicities,group_error=result.group_error,
            unitarity_error=result.unitarity_error,character_residual=result.match.residual,
            operations=operations,
            inversion_operation_indices=np.flatnonzero(np.all(ref.group.rotations==-np.eye(3),axis=(1,2))).tolist()))
    return dict(schema_version=1,task='little_group',stateid_version=__version__,
        physical_scope='scalar KS orbital subspaces at one sampled k point',
        run_directory=str(run),metadata=meta,spin=config.spin,kpoint_index=int(points.indices[ik]),
        kpoint_fractional=k.tolist(),k_weight_raw=float(points.weights[ik]),
        nao=len(labels),little_group_order=ref.group.order,irrep_backend=ref.backend,
        label_source=names.source if names else 'local IDs only; no conventional labels',
        selection=config.selection,band_edges=edge_info,checks=checks,
        tolerances=dict(atol=config.atol,symprec_angstrom=config.symprec,
            energy_tol_ry=config.energy_tol_ry,occupation_tol=config.occupation_tol,
            hamiltonian_tol_ry=config.hamiltonian_tol_ry),subspaces=analyses,
        sha256={str(path):hashlib.sha256(path.read_bytes()).hexdigest() for path in files})
