"""Validated JSON configuration for command workflows (schema version 1)."""
from dataclasses import dataclass
import json
from pathlib import Path

from ._validation import check_keys, positive_integer, positive_tolerance
from .cli_readers import READERS
from .io.reader import detect_reader


def _number(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f'{name} must be a finite positive number')
    return positive_tolerance(value, name)


@dataclass(frozen=True)
class LittleGroupConfig:
    run_directory: Path
    reader: str
    reader_options: dict
    selection: str
    bands: tuple
    full_occupation: float | None
    labels: str
    kpoint_name: str | None
    atol: float
    symprec: float
    energy_tol_ry: float
    occupation_tol: float
    hamiltonian_tol_ry: float
    output: Path | None
    source: Path
    magnetic_moments: list | None = None
    mag_symprec: float = 1e-5
    spin_space: dict | None = None


@dataclass(frozen=True)
class SpinStructureConfig:
    structure: dict | None
    stru: Path | None
    run_directory: Path | None
    suffix: str
    magnetic_moments: list | None
    kpoints: list
    options: dict
    output: Path | None
    source: Path


def _spin_structure_config(raw, path, resolved, spin_space):
    required = {'schema_version', 'task'}
    allowed = required | {'structure','stru','run_directory','magnetic_moments','kpoints',
                          'tolerances','output','suffix'}
    check_keys(raw, allowed, required, 'spin-space structure')
    if sum(key in raw for key in ('structure','stru','run_directory')) != 1:
        raise ValueError('specify exactly one of structure, stru or run_directory')
    if 'run_directory' not in raw and 'magnetic_moments' not in raw:
        raise ValueError('supply Cartesian magnetic_moments in structure atom order')
    if 'structure' in raw:
        keys = {'lattice_angstrom','fractional_positions','species'}
        check_keys(raw['structure'], keys, keys, 'structure')
    if 'suffix' in raw and 'run_directory' not in raw:
        raise ValueError('suffix applies only to an ABACUS run_directory')
    suffix = raw.get('suffix','stateid')
    if not isinstance(suffix,str) or not suffix or Path(suffix).name != suffix or suffix in ('.','..'):
        raise ValueError('suffix must be a directory-name suffix')
    tols = raw.get('tolerances', {})
    check_keys(tols, {'symprec','mag_symprec'}, name='tolerances')
    spin_space.update({key: _number(val,key) for key,val in tols.items()})
    points = raw.get('kpoints', [])
    if not isinstance(points,list):
        raise ValueError('kpoints must be a list of fractional three-vectors')
    return SpinStructureConfig(raw.get('structure'), resolved(raw['stru']) if 'stru' in raw else None,
        resolved(raw['run_directory']) if 'run_directory' in raw else None, suffix,
        raw.get('magnetic_moments'), points, spin_space,
        resolved(raw['output']) if 'output' in raw else None, path)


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
    if not isinstance(raw,dict):
        raise ValueError('config must be an object')
    required = {'schema_version','task'}
    if not required <= raw.keys():
        raise ValueError(f'config: missing keys {sorted(required - raw.keys())}')
    if type(raw['schema_version']) is not int or raw['schema_version'] != 1:
        raise ValueError('schema_version must be 1')
    if raw['task'] not in ('little_group', 'spin_space_group'):
        raise ValueError('supported tasks: little_group, spin_space_group')
    def resolved(value):
        if not isinstance(value,str) or not value.strip():
            raise ValueError('paths must be nonempty strings')
        return (path.parent/value).resolve()
    spin_space = None
    if raw['task'] == 'spin_space_group':
        spin_space = {}
        if 'ssgreps_root' in raw:
            spin_space['ssgreps_root'] = resolved(raw.pop('ssgreps_root'))
        if 'include_matrices' in raw:
            if not isinstance(raw['include_matrices'], bool):
                raise ValueError('include_matrices must be a boolean')
            spin_space['include_matrices'] = raw.pop('include_matrices')
        if 'spin_frame' in raw:
            spin_space['spin_frame'] = raw.pop('spin_frame')
        if 'kpoint' not in raw:
            return _spin_structure_config(raw, path, resolved, spin_space)
    required |= {'run_directory','kpoint'}
    if not required <= raw.keys():
        raise ValueError(f'config: missing keys {sorted(required - raw.keys())}')
    run = resolved(raw['run_directory'])
    reader = raw['reader'] if 'reader' in raw else detect_reader(run)
    if not isinstance(reader,str) or reader not in READERS:
        raise ValueError(f'reader must be one of {sorted(READERS)}')
    common = required | {'reader','selection','labels','tolerances','output','magnetic_moments'}
    moments = raw.get('magnetic_moments')
    if 'magnetic_moments' in raw and (not isinstance(moments, list) or not moments):
        raise ValueError('magnetic_moments must provide one signed moment or Cartesian vector per atom')
    options = {key:value for key,value in raw.items() if key not in common}
    _, parse_options = READERS[reader]
    reader_options = parse_options(raw['kpoint'], options)
    if spin_space is not None:
        if reader != 'abacus':
            raise ValueError('spin-space orbital input currently requires the ABACUS spinor reader')
        reader_options['spin_space'] = True
    sel = raw.get('selection',{'mode':'band_edges'})
    check_keys(sel, {'mode','bands','full_occupation'}, {'mode'}, 'selection')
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
                positive_integer(band,'band label')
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
    check_keys(label, {'mode','kpoint_name'}, {'mode'}, 'labels')
    lm = label['mode']
    if lm not in {'local','c3v','irrep'}:
        raise ValueError('labels.mode must be local, c3v, or irrep')
    kn = label.get('kpoint_name')
    if lm == 'irrep':
        if not isinstance(kn,str) or not kn.strip():
            raise ValueError('irrep labels require an explicit kpoint_name, e.g. GM')
    elif kn is not None:
        raise ValueError('kpoint_name is only applicable to irrep labels')
    defaults = dict(atol=1e-5,symprec=1e-6,mag_symprec=1e-5,energy_tol_ry=1e-6,
                    occupation_tol=1e-5,hamiltonian_tol_ry=1e-5)
    tolerances = raw.get('tolerances',{})
    check_keys(tolerances,defaults,name='tolerances')
    defaults.update(tolerances)
    for key,value in defaults.items():
        defaults[key] = _number(value,key)
    if defaults['occupation_tol'] >= .5:
        raise ValueError('occupation_tol must be less than 0.5')
    return LittleGroupConfig(run,reader,reader_options,mode,bands,full,lm,kn,magnetic_moments=moments,
        spin_space=spin_space, **defaults,output=resolved(raw['output']) if 'output' in raw else None,source=path)
