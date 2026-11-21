"""Validated JSON configuration for command workflows (schema version 1)."""
from dataclasses import dataclass
import json
from pathlib import Path
import numpy as np
from stateid._validation import positive_tolerance


def _keys(value, allowed, required=(), name='config'):
    if not isinstance(value, dict):
        raise ValueError(f'{name} must be an object')
    if set(value)-set(allowed) or set(required)-set(value):
        raise ValueError(f'{name}: unknown or missing keys; allowed={sorted(allowed)}, required={sorted(required)}')


def _number(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f'{name} must be a finite positive number')
    return positive_tolerance(value, name)


def _integer(value, name):
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ValueError(f'{name} must be a positive integer')
    return value


@dataclass(frozen=True)
class LittleGroupConfig:
    run_directory: Path
    suffix: str
    k_index: int | None
    k_fractional: tuple | None
    spin: str
    selection: str
    bands: tuple
    full_occupation: float | None
    labels: str
    kpoint_name: str | None
    atol: float
    symprec: float
    energy_tol_ry: float
    occupation_tol: float
    verify_hamiltonian: bool
    hamiltonian_tol_ry: float
    output: Path | None
    source: Path


def load_config(path):
    path = Path(path).resolve()
    def unique(pairs):
        result = {}
        for k,v in pairs:
            if k in result:
                raise ValueError(f'duplicate JSON key: {k}')
            result[k] = v
        return result
    raw = json.loads(path.read_text(), object_pairs_hook=unique)
    _keys(raw, {'schema_version','task','run_directory','suffix','kpoint','spin',
               'selection','labels','tolerances','verify_hamiltonian','output'},
          {'schema_version','task','run_directory','kpoint'})
    if type(raw['schema_version']) is not int or raw['schema_version'] != 1:
        raise ValueError('schema_version must be 1')
    if raw['task'] != 'little_group':
        raise ValueError('supported task: little_group')
    def resolved(value):
        if not isinstance(value,str) or not value.strip():
            raise ValueError('paths must be nonempty strings')
        return (path.parent/value).resolve()
    run = resolved(raw['run_directory'])
    suffix = raw.get('suffix','stateid')
    if not isinstance(suffix,str) or not suffix or any(c in suffix for c in '/\\') or suffix in {'.','..'}:
        raise ValueError('suffix must be a nonempty directory-name suffix')
    k = raw['kpoint']
    _keys(k, {'index','fractional'}, name='kpoint')
    if len(k) != 1:
        raise ValueError('kpoint: specify exactly one of index or fractional')
    ki = _integer(k['index'],'kpoint.index') if 'index' in k else None
    kf = None
    if 'fractional' in k:
        vector = k['fractional']
        if not isinstance(vector,list) or any(isinstance(v,bool) or not isinstance(v,(int,float)) for v in vector):
            raise ValueError('kpoint.fractional must be a numeric three-vector')
        a = np.asarray(vector,dtype=float)
        if a.shape != (3,) or not np.all(np.isfinite(a)):
            raise ValueError('kpoint.fractional must be a finite three-vector')
        kf = tuple(a)
    spin = raw.get('spin','unspecified')
    if spin not in {'unspecified','alpha','beta'}:
        raise ValueError('spin must be unspecified, alpha, or beta')
    sel = raw.get('selection',{'mode':'band_edges'})
    _keys(sel, {'mode','bands','full_occupation'}, {'mode'}, 'selection')
    mode = sel['mode']
    bands = ()
    full = sel.get('full_occupation')
    if mode == 'bands':
        if 'full_occupation' in sel or not isinstance(sel.get('bands'),list) or not sel['bands']:
            raise ValueError('selection.bands requires a nonempty list of band lists')
        for block in sel['bands']:
            if not isinstance(block,list) or not block:
                raise ValueError('each band subspace must be a nonempty list')
            for band in block:
                _integer(band,'band label')
            if len(set(block)) != len(block):
                raise ValueError('duplicate band in a subspace')
        bands = tuple(tuple(block) for block in sel['bands'])
    elif mode == 'band_edges':
        if 'bands' in sel:
            raise ValueError('band_edges does not accept explicit bands')
        if full is not None:
            full = _number(full,'full_occupation')
    else:
        raise ValueError('selection.mode must be band_edges or bands')
    label = raw.get('labels',{'mode':'local'})
    _keys(label, {'mode','kpoint_name'}, {'mode'}, 'labels')
    lm = label['mode']
    if lm not in {'local','c3v','irrep'}:
        raise ValueError('labels.mode must be local, c3v, or irrep')
    kn = label.get('kpoint_name')
    if lm == 'irrep':
        if not isinstance(kn,str) or not kn.strip():
            raise ValueError('irrep labels require an explicit kpoint_name, e.g. GM')
    elif kn is not None:
        raise ValueError('kpoint_name is only applicable to irrep labels')
    defaults = dict(atol=1e-5,symprec=1e-6,energy_tol_ry=1e-6,
                    occupation_tol=1e-5,hamiltonian_tol_ry=1e-5)
    tolerances = raw.get('tolerances',{})
    _keys(tolerances,defaults,name='tolerances')
    defaults.update(tolerances)
    for key,value in defaults.items():
        defaults[key] = _number(value,key)
    if defaults['occupation_tol'] >= .5:
        raise ValueError('occupation_tol must be less than 0.5')
    verify = raw.get('verify_hamiltonian',False)
    if not isinstance(verify,bool):
        raise ValueError('verify_hamiltonian must be a boolean')
    return LittleGroupConfig(run,suffix,ki,kf,spin,mode,bands,full,lm,kn,
        **defaults,verify_hamiltonian=verify,
        output=resolved(raw['output']) if 'output' in raw else None,source=path)
