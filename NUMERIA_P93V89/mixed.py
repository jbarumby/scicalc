"""Directed ordinary mixed Loewner bounds for prefixes of the localization."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from NUMERIA_P93V85.prime23 import trial_width
from NUMERIA_P93V87.phase import PI_LO, ceil

from .basis import require
from .ordinary import _ordinary_cells


ROOT = Path(__file__).resolve().parent
LATTICE = 2**80


def trace_bound(cells, width, modes, parity):
    """Bound tr(P_m O P_m) by the oscillatory Riccati energy."""
    require(modes > 0 and parity in (0, 1), "mixed trace coordinates")
    largest = 2*(modes-1)+parity
    degree_sum = modes*(2*modes+2*parity-1)
    coefficient = 2*width*degree_sum/(PI_LO*16_000_000)
    total = 0
    for left, weight in cells:
        denominator = (width*F(left, 16))**2-largest*(largest+1)
        require(denominator > 0, "ordinary frequencies are in the oscillatory regime")
        total += ceil(LATTICE*coefficient*weight/denominator)
    return F(total, LATTICE)


def replay():
    raw = (ROOT/"ordinary.json").read_bytes()
    data = json.loads(raw)
    width = trial_width()
    cells = _ordinary_cells()
    require(F(data["width_exact"]) == width and len(cells) == data["ordinary_cells"],
            "common width and ordinary data")
    return {
        "schema": "NUMERIA.P93V89.ORDINARY_MIXED_LOEWNER.1",
        "ordinary_certificate_sha256": sha256(raw).hexdigest(),
        "width_exact": str(width), "modes_discarded_from_moment_space": 600,
        "directional_matrix": "use ordinary active Gram plus upper quadrature error and omitted PSD trace times identity",
        "certificate_inequality": "C_m^* C_m <= trace_cap_p_m * O_UU_upper",
        "prefixes": [
            {"modes": m, "parities": [
                {"parity": p, "trace_cap_exact": str(trace_bound(cells, width, m, p))}
                for p in (0, 1)
            ]}
            for m in (200, 400, 600)
        ],
        "signed_cross_entries_certified": False, "pilot_gate_approved": False,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    app = cli.add_mutually_exclusive_group(required=True)
    app.add_argument("--verify", type=Path)
    app.add_argument("--out", type=Path)
    args = cli.parse_args()
    report = replay()
    if args.verify:
        require(report == json.loads(args.verify.read_bytes()), "ordinary mixed budget differs")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
