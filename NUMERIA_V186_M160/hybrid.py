"""Sixth-order band inverses with a single anisotropic Woodbury update."""

from fractions import Fraction
from typing import NamedTuple
from pathlib import Path
import json

import flint
from flint import arb, arb_mat, ctx
import extended
from certify import subset
from certify import (
    J,
    band,
    prefix,
    lower,
    upper,
    need,
    ball,
    digamma_residue,
    pole_cross,
    pole_debit,
    directional,
)
from assembly import box
from higher import tail6
from matrix import woodbury
from refine import refined
from fast_rows import translation_rows
from head import H, assemble, canonical

from model import CENTERS, CONFIGS, certificate

WORK = 768


class Fold(NamedTuple):
    ledger: list
    translations: arb_mat
    joint: arb_mat
    exterior_boxes: arb_mat
    metric: arb_mat
    used: arb_mat
    angular: arb_mat
    tail_floor: arb
    far_floor: arb
    eps: arb
    pole: arb


def signed_rows(raw, start, p, modes):
    # Only mutate after the raw Gram has been formed.
    roots = [arb(2 * m + 1).sqrt() for m in modes]
    for i in range(raw.nrows()):
        n = 2 * (start + i) + p
        s = arb(2 * n + 1).sqrt()
        for j, m in enumerate(modes):
            raw[i, j] = s * roots[j] / ((n - m) * (n + m + 1)) - raw[i, j]
    return raw


def signed_gram(raw, start, p, modes):
    gram = raw.transpose() * raw
    return gram, signed_rows(raw, start, p, modes)


def box_gram(Z):
    if Z.nrows() <= 8000:
        return Z.transpose() * Z
    G = arb_mat(Z.ncols(), Z.ncols())
    for start in range(0, Z.nrows(), 512):
        block = subset(Z, start, min(start + 512, Z.nrows()))
        G += block.transpose() * block
    return G


def check_cuts(cuts):
    need(
        len(cuts) > 1
        and cuts[0] == J
        and all(b - a > 6 for a, b in zip(cuts, cuts[1:])),
        "disjoint bands",
    )


def fold(p, width, c, side, den, cuts):
    need(p in (0, 1), "parity")
    check_cuts(cuts)
    ctx.prec = 1152
    a = ball(width)
    c = ball(c)
    tp = pole_debit(width, J, p)
    modes = list(range(p, 2 * H + p, 2))
    saved = extended.FAR
    try:
        extended.FAR = cuts[-1]
        Z = extended.columns(a, p, c, CENTERS, side, den)
    finally:
        extended.FAR = saved
    need(Z.nrows() == cuts[-1] and Z.ncols() == 2 * side * len(CENTERS), "box geometry")
    print("columns", p, Z.ncols(), flush=True)
    ctx.prec = WORK
    total, C = extended.cost(a, p, c, CENTERS, side, den)
    # Remove rows below J as well when isolating the exterior Gram.
    E = total - box_gram(Z)
    print("box residual", p, E.trace().str(10), flush=True)
    joint = arb_mat(H + Z.ncols(), H + Z.ncols())
    ledger = []
    used = arb_mat(H, H)
    for lo, hi in zip(cuts, cuts[1:]):
        with ctx.workprec(1152):
            rows = translation_rows(width, modes, p, hi, 0 if lo == J else lo)
        if lo == J:
            overlap = prefix(rows, H)
            first = subset(rows, 0, J)
            used = first.transpose() * first
            rows = subset(rows, J, hi)
        raw, V = signed_gram(rows, lo, p, modes)
        used += raw
        floor, U = tail6(a, p, c, tp, lo, hi)
        if lo == J:
            d = floor
        need(floor >= d and d > 0, "floor")
        gram, pivot = extended.weighted_band(V, U, Z, lo)
        joint += gram
        ledger.append(
            dict(
                lo=lo,
                hi=hi,
                floor=lower(floor),
                pivot=lower(pivot),
                raw_trace=box(raw.trace()),
                signed_trace=box((V.transpose() * V).trace()),
            )
        )
        print("band", p, lo, hi, flush=True)
        del rows, V, gram, U
    f = band(a, p, c, tp, cuts[-1], cuts[-1] + 1, False)[0]
    L = directional(modes, 2 * cuts[-1] + p, 20)
    eps = digamma_residue(width, p, J, 20)
    pole = pole_cross(width, J)
    return Fold(ledger, overlap, joint, E, C, used, L, d, f, eps, pole)


def evaluate(vals, ar, total, share):
    ledger, overlap, joint, E, C, used, L, d, f, eps, pole = vals
    ctx.prec = WORK
    need(
        all(
            a.overlaps(b) for a, b in zip(overlap.entries(), ar.entries(), strict=True)
        ),
        "translations",
    )
    A = total - used
    need(A.trace() > 0 and E.trace() > 0, "Parseval accounting")
    payment = f * ball(share)
    kept = f - payment
    need(f > payment > 0 and kept > d > 0, "allocation")
    T = C + E / payment
    r = C.ncols()
    D = prefix(joint, H)
    X = arb_mat(r, H, [joint[H + i, j] for i in range(r) for j in range(H)])
    B = arb_mat(r, r, [joint[H + i, H + j] for i in range(r) for j in range(r)])
    folded = woodbury(D, X, B, T)
    nu, y = arb((1, -32)), arb((1, -6))
    pieces = dict(
        signed=(1 + nu) * folded,
        exterior_translation=(1 + nu) * (1 + y) * A / kept,
        exterior_log=(1 + nu) * (1 + 1 / y) * L / kept,
    )
    err = (1 + 1 / nu) * (eps + pole) ** 2 / d
    G = pieces["signed"] + pieces["exterior_translation"] + pieces["exterior_log"]
    for i in range(H):
        G[i, i] += err
    need(all(x.is_finite() for x in G.entries()), "nonfinite debit")
    return G, dict(
        ledger=ledger,
        payment=str(share),
        floor=lower(f),
        kept=lower(kept),
        tail=lower(d),
        error=upper(err),
        residual_translation=box(A.trace()),
        residual_boxes=box(E.trace()),
        metric_trace=box(T.trace()),
    )


def compute(params, matrices, target):
    p = params["p"]
    side, den, cuts, share = CONFIGS[target]
    vals = fold(
        p, Fraction(params["width"]), Fraction(params["cap"]["cap"]), side, den, cuts
    )
    G, stats = evaluate(vals, matrices[1], matrices[2], share)
    trials = []
    for h in (target - 16, target):
        trial = refined(matrices[0], G, vals.tail_floor, h)
        trials.append(trial)
        print(
            "prefix",
            p,
            h,
            trial["status"],
            trial.get("physical", {}).get("decimal_down"),
            flush=True,
        )
    return certificate(params, stats, trials, target)


if __name__ == "__main__":
    import sys

    p = int(sys.argv[1])
    out = Path(sys.argv[2])
    need(flint.__version__ == "0.9.0", "python-flint")
    params, values = assemble(p)
    matrices = [canonical(x) for x in values]
    del values
    for target in map(int, sys.argv[3:]):
        result = compute(params, matrices, target)
        (out / f"sector-{target}-{p}.json").write_text(
            json.dumps(result, indent=2, sort_keys=True) + "\n"
        )
        need(result["target_certified"], "unresolved target")
