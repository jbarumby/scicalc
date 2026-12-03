"""Replay exactly the positive cells of the authenticated V80 table."""

import argparse
import json
from pathlib import Path

from flint import arb, ctx

from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V80.replay import ElevenTerm

from .audit import write
from .source import groups, read_source, require


def replay():
    files, reference, _, _ = read_source()
    cells = groups(files["deficit11.csv"])
    lower = None
    count = 0
    bits = reference["bits"]
    with ctx.workprec(bits):
        symbol = ElevenTerm()
        for block in cells:
            for left, right, deficit in block:
                margin = symbol.cell_margin(arb(left)/16, arb(right)/16, arb(deficit)/10**6, False)
                require(margin > 0, f"unresolved listed cell {left}/16")
                lower = margin if lower is None else min(lower, margin)
                count += 1
        minimum = dyadic(lower)
    require(count == reference["accepted_listed"] and minimum == reference["minimum_listed_lower_dyadic"],
            "listed-cell V80 count or directed minimum differs")
    return {"schema": "NUMERIA.P93V81.V80_LISTED_REPLAY.1", "bits": bits,
            "table_sha256": reference["table_sha256"], "accepted_listed": count,
            "minimum_listed_lower_dyadic": minimum,
            "omitted_cells_covered_by_authenticated_V80_report": reference["accepted_omitted"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = replay()
    if args.verify:
        require(result == json.loads(args.verify.read_text()), "listed-cell replay differs")
    else:
        write(args.out, result)


if __name__ == "__main__":
    main()
