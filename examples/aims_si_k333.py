"""Local band edges at the four inequivalent points of a 3x3x3 Si mesh."""

import argparse
from pathlib import Path

from stateid.io.aims import AimsReader
from stateid.workflows import analyze_orbitals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    fixture = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "aims_si_k333"
    parser.add_argument("directory", type=Path, nargs="?", default=fixture)
    args = parser.parse_args()

    reader = AimsReader()
    for segment, index in ((1, 1), (1, 2), (2, 1), (2, 2)):
        inputs = reader.read_orbital_inputs(args.directory, band_segment=segment, k_index=index)
        report = analyze_orbitals(**inputs)
        print(f"k = {report['kpoint_fractional']}  little group order = {report['little_group_order']}"
              f"  max |C†SC - I| = {report['checks']['raw_normalization_maxabs']:.2e}")
        for space in report["subspaces"]:
            print(f"  {space['name']}  bands = {space['band_numbers']}  {space['irreps']}")


if __name__ == "__main__":
    main()
