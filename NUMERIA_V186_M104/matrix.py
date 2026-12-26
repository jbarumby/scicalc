"""Independent matrix refinement of the M53 estimate."""

import json
import sys
from pathlib import Path
import assembly
import m53
from certify import blocks_positive, need, J, FAR, arb
from flint import ctx, arb_mat
import extended
import certify
from resolvent import weighted_band
from cap import improve
from higher import tail6
from refine import refined
from certify import ball, band, lower, upper, diagnose_failure
from localize import columns, total_gram

QS = (5, 7, 3, 11, 13, 2, 17, 19)


def absorb(V, Z, c, f, U, total, metric=None):
    h, r = V.ncols(), Z.ncols()
    need(r in (64, 128, 144, 288) and c > 0 and f > 0, "matrix parameters")
    if r == 64:
        # Preserve the original M104 summation order.
        W = arb_mat(V.nrows(), h + r)
        for i in range(V.nrows()):
            for j in range(h):
                W[i, j] = V[i, j]
            for j in range(r):
                W[i, h + j] = Z[i + J, j]
        gram, pivot = weighted_band(W, U)
    else:
        gram, pivot = extended.weighted_band(V, U, Z, J)

    def block(i, j, n, m):
        return arb_mat(n, m, [gram[i + s, j + t] for s in range(n) for t in range(m)])

    D = block(0, 0, h, h)
    X = block(h, 0, r, h)
    remainder = total - Z.transpose() * Z
    T = (
        absorption_matrix(remainder, c, f)
        if metric is None
        else metric + remainder * 2 / f
    )
    return woodbury(D, X, block(h, h, r, r), T), pivot


def absorption_matrix(remainder, c, f):
    need(c > 0 and f > 0, "positive floors")
    r = remainder.ncols()
    penalty = remainder * 2 / f
    for j in range(r):
        penalty[j, j] += c
    return penalty


def woodbury(D, X, gram, penalty):
    B = gram + penalty
    for M in (penalty, B):
        need(blocks_positive(M, arb(0)) is not None, "matrix positivity")
    return D - X.transpose() * B.solve(X)


def solve(h, p):
    ctx.prec = 1536
    assembly.H = h
    if h > 104:
        certify.primitives = extended.contact
    assembly.improve = lambda width, weights: improve(width, weights, 131072)
    width, head, V, A, L, eps, pole, tailpole, cap, recipe, quad, info = (
        assembly.assemble(p)
    )
    a, c = ball(width), ball(cap)
    d, U = tail6(a, p, c, tailpole, J, FAR)
    f = band(a, p, c, tailpole, FAR, FAR + 1, False)[0]
    need(f / 2 > d > 0, "tail allocation")
    print("order six", p, flush=True)
    side = 12 if h >= 120 else (6 if h > 104 else 4)
    den = 640 if h >= 120 else (850 if p and h == 104 else 1000)
    qs = QS if h == 104 else QS + (4, 8, 9, 16)
    if h == 104:
        Z = columns(a, p, c, qs, side, den)
        total, metric = total_gram(a, p, c, qs, side, den), None
    else:
        Z = extended.columns(a, p, c, qs, side, den)
        total, metric = extended.cost(a, p, c, qs, side, den)
    gg, pivot = absorb(V, Z, c, f, U, total, metric)
    G, parts, err = m53.debit(gg, A, L, d, f / 2, eps, pole)
    print("absorbed", p, flush=True)
    trials = [refined(head, G, d, k) for k in range(52, h + 1)]
    last = max(t["h"] for t in trials if t["status"] == "pass")
    complete = all(t["status"] == "pass" for t in trials)
    failure = None
    if last < h:
        failure = diagnose_failure(head, G, last)
        if "dyadic_direction" in failure:
            v = m53.vector(failure["dyadic_direction"])
            failure["components"] = {
                k: assembly.box(assembly.quadratic(v, x)) for k, x in parts.items()
            }
            failure["components"]["residue_and_pole"] = assembly.box(err)
    print("last", p, last, flush=True)
    return dict(
        parity=p,
        bits=ctx.prec,
        flint=m53.version,
        J=J,
        FAR=FAR,
        head_max=h,
        width=str(width),
        overlaps=h * h,
        quad=quad,
        moments=info,
        spatial_cap=recipe,
        order=6,
        tail_floor=lower(d),
        far_floor=lower(f),
        digamma=upper(eps),
        pole_cross=upper(pole),
        tail_pole=upper(tailpole),
        nu="2^-32",
        y="1/64",
        boxes=dict(
            q=qs,
            side=side,
            width=f"1/{den}",
            count=Z.ncols(),
            absorption="matrix",
            min_pivot=lower(pivot),
            far_remaining=lower(f / 2),
        ),
        trials=trials,
        last_pass=last,
        next_failure=failure,
        target_certified=complete,
        S30_bridge=False,
        full_1050=False,
        L2_certified=False,
        L3_certified=False,
        RH_certified=False,
    )


if __name__ == "__main__":
    result = solve(int(sys.argv[1]), int(sys.argv[2]))
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    if not result["target_certified"]:
        sys.exit(2)
