"""Inversion characters of the Gamma band edges in a periodic H2 cell."""

import argparse
from collections import Counter
from pathlib import Path

from stateid.io.aims import AimsReader
from stateid.workflows import analyze_orbitals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    fixture = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "aims_h2" / "spd"
    parser.add_argument("directory", type=Path, nargs="?", default=fixture)
    parser.add_argument("--labels", action="store_true", help="use standard Gamma labels from stateid[labels]")
    args = parser.parse_args()
    inputs = AimsReader().read_orbital_inputs(args.directory)
    if args.labels:
        inputs.update(labels="irrep", kpoint_name="GM")
    report = analyze_orbitals(**inputs)
    counts = Counter(label.ell for label in inputs["ao_labels"])
    print("AO basis =", ", ".join(f"{counts[ell]} {name}" for ell, name in enumerate("spd") if counts[ell]))
    print(f"max |C†SC - I| = {report['checks']['raw_normalization_maxabs']:.2e}")
    for space in report["subspaces"]:
        index, = space["inversion_operation_indices"]
        parity = space["operations"][index]["character_real"]
        print(f"{space['name']}  bands = {space['band_numbers']}  inversion = {parity:+.0f}  {space['irreps']}")


if __name__ == "__main__":
    main()
