"""Full arithmetic producer for one physical M194 sector."""

import json
from pathlib import Path
import sys
import flint
from flint import arb, ctx
from fractions import Fraction as Q
import cap27, window, head, recovery as m, bridge as b, direct, powers
from geometry194 import WIDTHS, setup, active, PARAMS, VARIANTS
from binetaudit import check_boundary, expansion
from certify import need

BASE = "8a638519100e763f702c88378b430271f59c7ea6"
FLAGS = ("S30_bridge", "full_1050", "L2_certified", "L3_certified", "RH_certified")
SHIFTS = {"162": (448, 436), "165": (484, 472)}
RESERVE = 49


def generate_head(tag, p):
    a = WIDTHS[tag]
    params, raw = window.assemble(a, p)
    _, params["cap"] = cap27.cap(a, active(a))
    return params, [head.canonical(x) for x in raw]


def calculate(tag, p, params, mats):
    width = WIDTHS[tag]
    need(
        params["p"] == p
        and Q(params["width"]) == width
        and params["bits"] == b.HEAD_BITS,
        "head mismatch",
    )
    h, n, _, _, _, end = PARAMS[tag]
    r, k = m.R, m.LIFT
    data = m.collect(params, mats)
    stats = data.stats
    need(stats["spatial"]["signed_shifts"] == 2 * len(active(width)), "shifts")
    boundary = check_boundary(width, p, h, h, expansion(20)[0])
    need(boundary["count"] == stats["spatial"]["boundary_entries"] == 210, "boundary")
    print("assembled", tag, p, flush=True)
    N, trial = direct.direct_bound(mats[0], data, arb((1, -7)))
    del data
    with ctx.workprec(1536):
        # This is the only correction applied to N. No assumption on its sign.
        M, change = powers.refine(
            N, width, p, h, stats, {"status": "unevaluated"}, exponent=RESERVE
        )
        del N
        delta = arb((1, -SHIFTS[tag][p]))
        s = arb((1, -RESERVE))
        cert = direct.gram_test(M, delta, reserve=s)
        print("Gram", tag, p, cert["status"], cert.get("index"), flush=True)
        extra = {}
        if cert["status"] == "negative_minorant":
            j = cert["index"] + 1
            sub = direct.gram_test(b.block(M, j, j, n - j, n - j), delta, reserve=s)
            need(sub["status"] == "positive", "restriction")
            extra["restriction"] = dict(start=j, certificate=sub)
    return dict(
        stage="M194",
        base_commit=BASE,
        tag=tag,
        parity=p,
        head=params,
        active=[list(t) for t in active(width)],
        cut=h,
        bands=list(m.CUTS),
        translations=r,
        log_columns=k,
        young="1/128",
        order=6,
        order_binet=20,
        angular_rank=20,
        bits=[b.HEAD_BITS, b.PROJECTION_BITS, b.CONTACT, b.WORK, 2560, 1536],
        reference_panel_end=end,
        boundary=boundary,
        accounting=stats,
        proposal=trial,
        refinement=change,
        certificate=cert,
        **extra,
        **dict.fromkeys(FLAGS, False)
    )


def write(obj, dest):
    with Path(dest).open("xb") as f:
        f.write((json.dumps(obj, sort_keys=True, indent=2) + "\n").encode())


if __name__ == "__main__":
    need(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    tag, parity, dest = sys.argv[1:]
    p = int(parity)
    variant = tag if tag in VARIANTS else None
    if variant:
        tag = "165"
    with setup(tag, variant):
        write(calculate(tag, p, *generate_head(tag, p)), dest)
