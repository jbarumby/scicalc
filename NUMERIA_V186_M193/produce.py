"""Fresh arithmetic for one parity and one half-width."""

import json
from pathlib import Path
import sys
from fractions import Fraction as Q
import flint
from flint import arb, ctx
import bridge as b
import recovery as m
from certify import need
from binetaudit import check_boundary, expansion
import window as w
from direct import direct_bound, gram_test
import widthcap

HERE = Path(__file__).resolve().parent
R1 = HERE.parent / "NUMERIA_V186_M192R1"
BASE = "768b7a70fba1c45d3570958719f60f155a8e2054"
FLAGS = ("S30_bridge", "full_1050", "L2_certified", "L3_certified", "RH_certified")
EXPONENTS = {"S37": (376, 364), "pre25": (416, 404), "post25": (432, 420)}


def head_input(tag, p):
    if tag == "S37":
        params, raw = b.head.assemble(p)
    else:
        params, raw = w.assemble(w.WIDTHS[tag], p)
        _, params["cap"] = widthcap.cap(w.WIDTHS[tag], w.terms(w.WIDTHS[tag]))
    return params, [b.head.canonical(x) for x in raw]


def refined_case(N, tag, p, stats, baseline, exponent, previous=None):
    from powers import refine
    from variational import quad, dot
    from assembly import box
    from flint import arb_mat

    new, change = refine(N, w.WIDTHS[tag], p, w.H, stats, baseline, exponent=exponent)
    if previous is not None:
        v = arb_mat(m.S, 1, list(map(int, previous["vector"])))
        change["previous_witness_rayleigh"] = box(quad(new, v) / dot(v, v))
        print("rebalanced", change["previous_witness_rayleigh"]["display"], flush=True)
    reserve = arb((1, -exponent))
    delta = arb((1, -EXPONENTS[tag][p]))
    result = gram_test(new, delta, reserve=reserve)
    attempt = dict(certificate=result, refinement=change)
    if result["status"] == "negative_minorant":
        start = result["index"] + 1
        projection = b.block(new, start, start, m.S - start, m.S - start)
        sub = gram_test(projection, delta, reserve=reserve)
        need(sub["status"] == "positive", "restriction")
        attempt["restriction"] = dict(start=start, certificate=sub)
    return attempt


def run(tag, p, params, mats):
    width = w.WIDTHS[tag]
    need(params["p"] == p and Q(params["width"]) == width, "inconsistent physical head")
    data = m.collect(params, mats)
    powers = w.terms(width)
    need(data.stats["spatial"]["signed_shifts"] == 2 * len(powers), "shift count")
    if tag == "S37":
        reference = json.loads((R1 / f"sector-{p}.json").read_bytes())["M192R1"]
        need(
            params == reference["head"] and data.stats == reference["accounting"],
            "R1 reconstruction",
        )
    boundary = check_boundary(width, p, w.H, w.H, expansion(20)[0])
    need(boundary["count"] == data.stats["spatial"]["boundary_entries"], "boundary")
    print("assembled", tag, p, flush=True)
    y = arb((1, -7))
    N, proposal = direct_bound(mats[0], data, y)
    stats = data.stats
    del data
    with ctx.workprec(1536):
        result = gram_test(N, arb((1, -EXPONENTS[tag][p])))
        print("initial", tag, p, result["status"], result.get("index"), flush=True)
        extension = {}
        if tag != "S37" and result["status"] == "negative_minorant":
            baseline = result
            attempt = refined_case(N, tag, p, stats, baseline, 54)
            if (
                tag == "post25"
                and p == 0
                and attempt["certificate"]["status"] == "negative_minorant"
            ):
                extension["first_refinement"] = attempt
                # Restart from N. The two reserve choices are alternatives.
                attempt = refined_case(
                    N, tag, p, stats, baseline, 45, attempt["certificate"]
                )
            result = attempt.pop("certificate")
            extension.update(baseline=baseline, **attempt)
        print("Gram", tag, p, result["status"], result.get("index"), flush=True)
    return dict(
        stage="M193-S37",
        base_commit=BASE,
        tag=tag,
        parity=p,
        head=params,
        active=[list(x) for x in powers],
        cut=w.H,
        bands=list(m.CUTS),
        translations=m.R,
        log_columns=m.LIFT,
        young="1/128",
        order=6,
        order_binet=20,
        bits=[b.HEAD_BITS, b.PROJECTION_BITS, b.CONTACT, b.WORK, 1536],
        boundary=boundary,
        accounting=stats,
        proposal=proposal,
        certificate=result,
        **extension,
        **dict.fromkeys(FLAGS, False),
    )


def encode(obj):
    return (json.dumps(obj, sort_keys=True, indent=2) + "\n").encode()


if __name__ == "__main__":
    need(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    tag, sector, dest = sys.argv[1:]
    p = int(sector)
    with w.geometry(tag):
        record = run(tag, p, *head_input(tag, p))
    with Path(dest).open("xb") as stream:
        stream.write(encode(record))
