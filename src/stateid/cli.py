"""Run an orbital symmetry analysis from a JSON configuration and write the report."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

from .cli_config import LittleGroupConfig, load_config
from .io import AbacusReader
from .workflows import analyze_orbitals


def analyze_abacus_little_group(config):
    """Read the selected k/spin block and retain the configuration provenance."""
    inputs = AbacusReader().read_orbital_inputs(
        config.run_directory, suffix=config.suffix, k_index=config.k_index,
        k_fractional=config.k_fractional, spin=config.spin,
        full_occupation=config.full_occupation, read_hamiltonian=config.verify_hamiltonian,
    )
    report = analyze_orbitals(
        **inputs, bands=config.bands if config.selection == 'bands' else None,
        labels=config.labels, kpoint_name=config.kpoint_name,
        atol=config.atol, symprec=config.symprec, energy_tol_ry=config.energy_tol_ry,
        occupation_tol=config.occupation_tol, hamiltonian_tol_ry=config.hamiltonian_tol_ry,
    )
    report['run_directory'] = str(config.run_directory)
    report['sha256'] = {str(config.source): hashlib.sha256(config.source.read_bytes()).hexdigest(),
                        **report['sha256']}
    return report


def run_workflow(config):
    """Run a validated command configuration."""
    if isinstance(config, LittleGroupConfig):
        return analyze_abacus_little_group(config)
    raise ValueError('unsupported workflow configuration')


def main(argv=None):
    parser = argparse.ArgumentParser(prog='stateid', description='Analyze electronic-state evidence from a JSON configuration.')
    parser.add_argument('config',type=Path,help='workflow JSON (paths relative to this file)')
    parser.add_argument('-o','--output',type=Path,help='JSON report path; overrides config.output, relative to cwd')
    args = parser.parse_args(argv)
    try:
        config = load_config(args.config)
        report = run_workflow(config)
        output = args.output.resolve() if args.output else config.output
        rendered = json.dumps(report,indent=2,allow_nan=False)+'\n'
        if output:
            if (str(output.resolve()) in report['sha256']
                    or output.resolve() in {config.run_directory/'INPUT',config.run_directory/'KPT'}):
                raise ValueError('output must not overwrite an analysis input file')
            output.parent.mkdir(parents=True,exist_ok=True)
            output.write_text(rendered)
        else:
            sys.stdout.write(rendered)
    except (ValueError,TypeError,OSError,ImportError,NotImplementedError,RuntimeError,KeyError) as exc:
        print(f'stateid: {exc}',file=sys.stderr)
        return 2
    return 0
