"""Compute spin expectation values of ABACUS TDA roots from one SCF/LR frame."""

import argparse
import json
from pathlib import Path
import sys

from stateid.io import AbacusLRDistribution, AbacusReader
from stateid.workflows import analyze_tda_spin


def analyze_abacus_tda_spin(
    run_directory, *, channel, roots=None, target_spin=None, suffix="stateid",
    step=None, distribution=None, atol=1e-5, occupation_tol=1e-4,
):
    """Analyze the determinant/CSF model represented by collinear spin-conserving X.

    Report dimensionless S² (in units of hbar²), once per root. For multi-k
    output this is the total spin of the discrete, equally weighted k mesh.
    The X coefficients and each k's occupied orbitals are used once each.
    """
    calculation = AbacusReader().read_tda(
        run_directory, channel=channel, suffix=suffix, step=step, distribution=distribution,
        atol=atol, occupation_tol=occupation_tol,
    )
    return analyze_tda_spin(calculation, roots=roots, target_spin=target_spin, atol=atol)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path, help="JSON configuration with run_directory and channel")
    parser.add_argument("-o", "--output", type=Path, help="new JSON report path (default: stdout)")
    args = parser.parse_args(argv)
    try:
        config = json.loads(args.config.read_text())
        if not isinstance(config, dict):
            raise ValueError("configuration must be a JSON object")
        run = args.config.resolve().parent / Path(config.pop("run_directory")).expanduser()
        if "distribution" in config:
            config["distribution"] = AbacusLRDistribution(**config["distribution"])
        report = analyze_abacus_tda_spin(run, **config)
        rendered = json.dumps(report, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
        if args.output is None:
            sys.stdout.write(rendered)
        else:
            with args.output.open("x") as output:
                output.write(rendered)
    except (OSError, ValueError, TypeError, KeyError, RuntimeError, ImportError, NotImplementedError) as exc:
        print(f"stateid spin: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
