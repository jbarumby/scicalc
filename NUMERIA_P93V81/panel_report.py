"""Emit or replay the exact GL120 error allocation for every panel."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

from .audit import write
from .quadrature import FAR_ENVELOPE, NEAR_ENVELOPE, PANELS, panel_entry_remainder, quadrature_budget
from .source import read_source, require


def report():
    _, _, _, width = read_source()
    data = quadrature_budget(width)
    rows = [{"left_exact": str(left), "right_exact": str(right),
             "envelope_exact": str(NEAR_ENVELOPE if right <= 16 else FAR_ENVELOPE),
             "entry_error_upper_exact": str(panel_entry_remainder(left, right))}
            for left, right in PANELS]
    require(sum(Fraction(row["entry_error_upper_exact"]) for row in rows)
            == Fraction(data["entry_error_upper_exact"]), "GL120 panel sum")
    return {**data, "panels": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    data = report()
    if args.verify:
        require(data == json.loads(args.verify.read_text()), "per-panel report differs")
    else:
        write(args.out, data)


if __name__ == "__main__":
    main()
