"""Analyze Q=0 ABACUS LR-TDDFT/TDA roots from a single geometry."""

import argparse
import json
from pathlib import Path
import sys

from stateid.io import AbacusLRDistribution, AbacusReader
from stateid.workflows import analyze_exciton


def analyze_abacus_exciton(run_directory, *, channel, roots, suffix="stateid",
                          labels="local", scope="excitation_operator", atol=1e-5,
                          symprec=1e-6, occupation_tol=1e-4, energy_atol_ev=1e-3,
                          distribution=None, step=None):
    """Return checked irreps for explicit groups of one-based native root numbers.

    SCF and LR must belong to the same static or explicitly selected ks-lr
    relaxation step. The default labels the
    excitation operator. Scope "total_state" also verifies the full occupied
    reference and includes its determinant character. All sampled k points
    must be closed under the spatial group, without symmetry unfolding.
    """
    calculation = AbacusReader().read_tda(
        run_directory, channel=channel, suffix=suffix, step=step, atol=atol,
        occupation_tol=occupation_tol, distribution=distribution)
    report = analyze_exciton(calculation, roots=roots, labels=labels, scope=scope,
                             atol=atol, symprec=symprec, energy_atol_ev=energy_atol_ev)
    report["tolerances"]["occupation_tol"] = occupation_tol
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path, help="JSON configuration with run_directory, channel and roots")
    parser.add_argument("-o", "--output", type=Path, help="write JSON to this file (default: stdout)")
    args = parser.parse_args(argv)
    try:
        config = json.loads(args.config.read_text())
        if not isinstance(config, dict):
            raise ValueError("configuration must be a JSON object")
        run = (args.config.parent / config.pop("run_directory")).resolve()
        if "distribution" in config:
            config["distribution"] = AbacusLRDistribution(**config["distribution"])
        report = analyze_abacus_exciton(run, **config)
        rendered = json.dumps(report, indent=2, allow_nan=False) + "\n"
        if args.output:
            with args.output.open("x") as output:
                output.write(rendered)
        else:
            sys.stdout.write(rendered)
    except (OSError, ValueError, TypeError, KeyError, RuntimeError, ImportError, NotImplementedError) as exc:
        print(f"stateid exciton: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
