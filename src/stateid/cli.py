"""Run an orbital symmetry analysis from a JSON configuration and write the report."""

import argparse
import json
from pathlib import Path
import sys

from .cli_config import LittleGroupConfig, load_config
from .cli_readers import READERS
from .io.reader import hash_file
from .workflows import analyze_orbitals


def run_workflow(config):
    """Read the selected orbitals and retain the configuration provenance."""
    if not isinstance(config, LittleGroupConfig):
        raise ValueError('unsupported workflow configuration')
    reader, _ = READERS[config.reader]
    inputs = reader().read_orbital_inputs(config.run_directory, **config.reader_options)
    if config.full_occupation is not None:
        inputs['full_occupation'] = config.full_occupation
    if config.magnetic_moments is not None:
        inputs['magnetic_moments'] = config.magnetic_moments
        inputs['metadata'] = {**inputs.get('metadata', {}), 'magnetic_moments_source': 'input JSON'}
    report = analyze_orbitals(
        **inputs, bands=config.bands if config.selection == 'bands' else None,
        labels=config.labels, kpoint_name=config.kpoint_name,
        atol=config.atol, symprec=config.symprec, mag_symprec=config.mag_symprec, energy_tol_ry=config.energy_tol_ry,
        occupation_tol=config.occupation_tol, hamiltonian_tol_ry=config.hamiltonian_tol_ry,
    )
    report['run_directory'] = str(config.run_directory)
    report['sha256'] = {str(config.source): hash_file(config.source), **report['sha256']}
    return report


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
            reader, _ = READERS[config.reader]
            protected = {Path(path).resolve() for path in report['sha256']}
            protected.update((config.run_directory/name).resolve() for name in reader.protected_filenames)
            if output in protected:
                raise ValueError('output must not overwrite an analysis input file')
            output.parent.mkdir(parents=True,exist_ok=True)
            output.write_text(rendered)
        else:
            sys.stdout.write(rendered)
    except (ValueError,TypeError,OSError,ImportError,NotImplementedError,RuntimeError,KeyError) as exc:
        print(f'stateid: {exc}',file=sys.stderr)
        return 2
    return 0
