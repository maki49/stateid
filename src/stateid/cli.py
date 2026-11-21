"""Command-line orchestration; physical calculations live in workflows."""
import argparse
import json
from pathlib import Path
import sys
from .workflows import load_config, run_workflow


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
