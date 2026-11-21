"""Reusable workflows: validated configuration → physical analysis report."""
from .config import LittleGroupConfig, load_config
from .little_group import analyze_abacus_little_group


def run_workflow(config):
    if isinstance(config, LittleGroupConfig):
        return analyze_abacus_little_group(config)
    raise ValueError('unsupported workflow configuration')


__all__ = ['LittleGroupConfig','load_config','run_workflow','analyze_abacus_little_group']
