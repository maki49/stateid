"""Reader-specific options for the little_group command."""
import numpy as np

from ._validation import check_keys, positive_integer
from .io.abacus import AbacusReader
from .io.aims import AimsReader


def _abacus_options(k, raw):
    check_keys(raw, {'suffix','spin','verify_hamiltonian'}, name='abacus')
    suffix = raw.get('suffix','stateid')
    if not isinstance(suffix,str) or not suffix or any(c in suffix for c in '/\\') or suffix in {'.','..'}:
        raise ValueError('suffix must be a nonempty directory-name suffix')
    check_keys(k, {'index','fractional'}, name='kpoint')
    if len(k) != 1:
        raise ValueError('kpoint: specify exactly one of index or fractional')
    ki = positive_integer(k['index'],'kpoint.index') if 'index' in k else None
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
    if spin not in ('unspecified','alpha','beta','spinor'):
        raise ValueError('spin must be unspecified, alpha, beta, or spinor')
    verify = raw.get('verify_hamiltonian',False)
    if not isinstance(verify,bool):
        raise ValueError('verify_hamiltonian must be a boolean')
    return dict(suffix=suffix, k_index=ki, k_fractional=kf, spin=spin, read_hamiltonian=verify)


def _aims_options(k, raw):
    check_keys(raw, set(), name='aims')
    check_keys(k, {'index','band_segment'}, {'index'}, 'kpoint')
    options = dict(k_index=positive_integer(k['index'],'kpoint.index'))
    if 'band_segment' in k:
        options['band_segment'] = positive_integer(k['band_segment'],'kpoint.band_segment')
    return options


READERS = {'abacus': (AbacusReader, _abacus_options), 'aims': (AimsReader, _aims_options)}
