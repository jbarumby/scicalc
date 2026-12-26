"""R4 full fold with signed cross rows and one 64 by 64 residual payment."""

import json
import sys
from pathlib import Path
import flint
from flint import arb, arb_mat, ctx
import assembly, cap, certify, localize, localize96, m96r, stage2, stage4
from certify import J, ball, band, blocks_positive, directional, lower, need, subset
from resolvent import tail
from refine import refined
from matrix import woodbury

CUTS = (600, 8000, 12000, 16000, 24000)


def signed_block(raw, p, lo, modes):
    # Parseval uses raw translations. Only the signed cross rows enter Woodbury.
    translation = raw.transpose() * raw
    signed = stage2.log_rows(raw, p, lo, modes)
    for i in (0, raw.nrows() - 1):
        n = 2 * (lo + i) + p
        for j, m in enumerate(modes):
            exact = arb((2 * n + 1) * (2 * m + 1)).sqrt() / ((n - m) * (n + m + 1))
            need((signed[i, j] + raw[i, j]).overlaps(exact), "signed cross identity")
    return translation, signed


def metric(E, c, payment):
    need(E.nrows() == E.ncols() == 64 and c > 0 and payment > 0, "payment domain")
    T = E / payment
    for i in range(64):
        T[i, i] += c
    need(blocks_positive(T, arb(0)) is not None, "positive metric")
    # A certified scalar upper bound is used only as a comparison.
    units = int(localize96.exterior_units(E, c, 32768))
    tau = c + units * c * c / (32768 * payment)
    need(blocks_positive(-T, -tau) is not None, "scalar domination")
    return T, units, tau


def solve(p):
    need(p in (0, 1) and J == CUTS[0], "model")
    ctx.prec = 2048
    for mod in (certify, assembly, m96r, localize96, localize):
        mod.FAR = 8000
    assembly.H = m96r.H = 104
    cells = (524288, 262144)[p]
    assembly.improve = lambda width, w: cap.improve(width, w, cells=cells, rounds=32)
    width, head, V, A, _, eps, pole, tp, cv, recipe, quad, info = assembly.assemble(p)
    a, c = ball(width), ball(cv)
    modes = list(range(p, 208 + p, 2))
    choices = [1000, 850] if p else [1000]
    records = {}
    for den in choices:
        records[den] = dict(
            E=localize.total_gram(a, p, c, m96r.QS, 4, den), pieces=[], pivots=[]
        )
    for lo, hi in zip(CUTS, CUTS[1:]):
        floor, U = tail(a, p, c, tp, lo, hi, 4)
        if lo == J:
            d = floor
            need(d > 0, "tail floor")
        else:
            need(floor > d, "band floor")
            raw = stage2.translation_rows_range(width, modes, p, lo, hi)
            gram, V = signed_block(raw, p, lo, modes)
            A = A - gram
            del raw
        for den in choices:
            rec = records[den]
            if lo == J:
                Z = localize.columns(a, p, c, m96r.QS, 4, den)
            else:
                Z = stage2.columns_range(a, p, c, m96r.QS, 4, den, start=lo, stop=hi)
            rec["E"] = rec["E"] - Z.transpose() * Z
            if lo == J:
                Z = subset(Z, J, hi)
            D, X, B, pivot = stage2.gram_blocks(V, Z, U)
            rec["pieces"].append((D, X, B))
            rec["pivots"].append(lower(pivot))
            del Z
        del V, U
        print("folded", p, lo, hi, flush=True)
    f = band(a, p, c, tp, 24000, 24001, False)[0]
    L = directional(modes, 48000 + p, 20)
    need(f / 4 > d and A.trace() > 0, "residual accounting")
    cases = []
    for den in choices:
        rec = records[den]
        D, X, B = [sum(items[1:], items[0]) for items in zip(*rec["pieces"])]
        T, units, tau = metric(rec["E"], c, 3 * f / 4)
        gg = woodbury(D, X, B, T)
        G, _, _ = stage4.joint_restband_debit(
            gg, [dict(A=A, L_ang=L, f_kept=f / 4)], d, eps, pole
        )
        trials = [refined(head, G, d, h) for h in (103, 104)]
        cases.append(
            dict(
                den=den,
                scalar_units=units,
                scalar_tau=assembly.box(tau),
                residual_trace=assembly.box(rec["E"].trace()),
                pivots=rec["pivots"],
                trials=trials,
            )
        )
        print("R5", p, den, [r["status"] for r in trials], flush=True)
    return dict(
        parity=p,
        flint=flint.__version__,
        bits=ctx.prec,
        head_max=104,
        cuts=CUTS,
        cap=recipe,
        width=str(width),
        centers=m96r.QS,
        rank=64,
        tail_floor=lower(d),
        residual_floor=lower(f),
        payment="3/4",
        cases=cases,
        target_certified=any(
            all(t["status"] == "pass" for t in r["trials"]) for r in cases
        ),
        L2_certified=False,
        L3_certified=False,
        RH_certified=False,
        S30_bridge=False,
        full_1050=False,
    )


if __name__ == "__main__":
    data = solve(int(sys.argv[1]))
    Path(sys.argv[2]).write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    if not data["target_certified"]:
        raise SystemExit(2)
