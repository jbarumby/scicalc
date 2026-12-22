"""Directed physical Schur certificate for both parities, with M45 replay."""

import json, sys
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from flint import arb, arb_mat, ctx, __version__ as version
import m45
from certify import (
    J,
    FAR,
    need,
    ball,
    directional,
    band,
    prefix,
    lower,
    upper,
    schur,
    diagnose_failure,
)
from resolvent import tail
from assembly import H, assemble, box, quadratic, endpoint
from localize import columns, update, total_gram

PINS = [
    "e750357f187d2de2a8df5a2aef082fa82201623c6a475d050d3c2b7b7f10dc83",
    "455a5e73b01fe98be8672eef71ed7a9e1a905d0c97a54b25ba7a7dade2bc1be9",
]
NU = arb((1, -32))
Y = arb((1, -6))


def vector(data):
    v = arb_mat(len(data), 1, [endpoint(r) for r in data])
    need(
        v[len(data) - 1, 0] == 1 and all(x.is_exact() for x in v.entries()),
        "exact dyadic direction",
    )
    return v


def debit(gg, A, L, d, f, eps, pole):
    parts = dict(
        signed_rows=(1 + NU) * gg,
        far_translation=(1 + NU) * (1 + Y) * A / f,
        far_log=(1 + NU) * (1 + 1 / Y) * L / f,
    )
    err = (1 + 1 / NU) * (eps + pole) ** 2 / d
    G = parts["signed_rows"] + parts["far_translation"] + parts["far_log"]
    for j in range(G.ncols()):
        G[j, j] += err
    need(all(x.is_finite() for x in G.entries()), "nonfinite debit")
    return G, parts, err


def replay(p, width, head, gg, A, eps, pole, d, f, cap):
    raw = Path(m45.__file__).with_name("sector-%d.json" % p).read_bytes()
    need(sha256(raw).hexdigest() == PINS[p], "M45 pin")
    source = json.loads(raw)
    last = source["cases"][-1]
    need(
        last["case"] == "quartic_balanced"
        and F(last["cap"]) == cap
        and str(width) == source["width"]
        and (p, ctx.prec, J, FAR, 54)
        == tuple(source[k] for k in ["parity", "bits", "J", "FAR", "head_max"]),
        "reference",
    )
    if p:
        return None, None, None
    rec = last["next_failure"]
    v = vector(rec["dyadic_direction"])
    need(rec["cause"] == "negative_direction_of_minorant" and v.nrows() == 53, "base direction")
    L45 = directional(list(range(0, 108, 2)), 2 * FAR, 20)
    G, _, _ = debit(prefix(gg, 54), prefix(A, 54), L45, d, f, eps, pole)
    base = quadratic(v, G)
    margin = quadratic(v, prefix(head, 54) - G)
    result = {}
    for key, x in [
        ("physical_head", quadratic(v, head)),
        ("cross_majorant", base),
        ("Schur_minorant", margin),
    ]:
        b = rec["rayleigh"][key]
        need(
            endpoint(b["lo"]) <= x.upper() and endpoint(b["hi"]) >= x.lower(), "M45 overlap " + key
        )
        result[key] = box(x)
    need(margin < 0 and base > 0, "reference sign")
    result["needed_percent"] = box(-100 * margin / base)
    print("M45", margin.str(12), flush=True)
    return v, base, result


def solve(p):
    width, head, V, A, L, eps, pole, tailpole, cap, recipe, quad, info = assemble(p)
    a, c = ball(width), ball(cap)
    d, U = tail(a, p, c, tailpole, J, FAR, 4)
    f = band(a, p, c, tailpole, FAR, FAR + 1, False)[0]
    need(f / 2 > d > 0, "far allocation")
    qs = (5, 7, 3, 11, 13, 2)
    Z = columns(a, p, c, qs)
    total = total_gram(a, p, c, qs)
    gg, control, pivot, k, penalty = update(V, Z, c, f, U, total)
    print("boxes", p, Z.ncols(), k, penalty.str(12), flush=True)
    v, base, reference = replay(p, width, head, control, A, eps, pole, d, f, cap)
    baseline, _, _ = debit(control, A, L, d, f, eps, pole)
    comparison = [schur(head, baseline, d, h) for h in [52, 53, 54, 55]]
    G, parts, err = debit(gg, A, L, d, f / 2, eps, pole)
    report = {}
    if p == 0:
        cross = quadratic(v, G)
        margin = quadratic(v, head - G)
        gain = 100 * (1 - cross / base)
        print("M53", margin.str(12), gain.str(10), flush=True)
        need(margin > 0 and gain > 0, "target direction")
        report = dict(cross=box(cross), margin=box(margin), reduction_percent=box(gain))
    trials = [schur(head, G, d, i) for i in range(52, H + 1)]
    print("trials", p, [(r["h"], r.get("Schur", {}).get("dyadic")) for r in trials], flush=True)
    last = max(r["h"] for r in trials if r["status"] == "pass")
    need(last >= 64, "64 modes")
    fail = None
    if last < H:
        fail = diagnose_failure(head, G, last)
        if "dyadic_direction" in fail:
            w = vector(fail["dyadic_direction"])
            fail["components"] = {key: box(quadratic(w, val)) for key, val in parts.items()}
            fail["components"]["residue_and_pole"] = box(err)
            fail["needed_percent"] = box(-100 * quadratic(w, head - G) / quadratic(w, G))
            print(
                "next",
                p,
                w.nrows(),
                fail["cause"],
                quadratic(w, head - G).str(12),
                fail["needed_percent"]["display"],
                flush=True,
            )
    return dict(
        parity=p,
        bits=ctx.prec,
        flint=version,
        J=J,
        FAR=FAR,
        head_max=H,
        width=str(width),
        M45_sha256=PINS[p],
        M45_cap=recipe,
        M45_reference=reference,
        M53_on_M45=report,
        control=comparison,
        overlaps=H * H,
        quad=quad,
        moments=info,
        tail_floor=lower(d),
        far_floor=lower(f),
        boxes=dict(
            q=list(qs),
            side=3,
            width="1/1000",
            count=Z.ncols(),
            exterior_64ths=k,
            penalty=box(penalty),
            min_pivot=lower(pivot),
            far_remaining=lower(f / 2),
        ),
        digamma=upper(eps),
        pole_cross=upper(pole),
        tail_pole=upper(tailpole),
        nu="2^-32",
        y="1/64",
        trials=trials,
        last_pass=last,
        next_failure=fail,
        S30_bridge=False,
        full_1050=False,
        L2_certified=False,
        L3_certified=False,
        RH_certified=False,
    )


if __name__ == "__main__":
    ctx.prec = 1024
    Path(sys.argv[2]).write_text(
        json.dumps(solve(int(sys.argv[1])), indent=2, sort_keys=True) + "\n"
    )
