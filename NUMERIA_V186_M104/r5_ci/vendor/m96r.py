"""M96R: certified M96 (both parities) with refined localization, fine
exterior quantization and the strengthened prefix certifier.

Lineage: M31 -> M45 -> M53 (all sources authenticated by pinned SHA-256) and
the M96 expansion run of GitHub Actions 51227819343, reproduced byte-identically
from commit afc4a75108c606b0d8c4ce038075e07cb800d2f2.

Refinements (matrix-wide, identities unchanged):
  * eight prime box centers q = (5,7,3,11,13,2,17,19), m=3, w=1/1000;
    separation gap >= 0.0096154... > 6/1000 re-proven by need() checks;
  * exterior remainder pinned on the c^2/4096 grid (792/4096 c^2 vs the
    archived 13/64 = 832/4096 c^2);
  * prefix certifier escalation: blocked Cholesky -> exact dyadic diagonal
    congruence -> directed Gershgorin congruence;
  * arithmetic at PREC bits (default 2048) so that the catastrophic
    cancellation of the archimedean assembly no longer dominates the radii
    (measured: radial row-sum of the head 1.58e-80 even / 2.19e-79 odd at
    1024 bits, concentrated in the archimedean (95,95) entry).
"""

import ctypes
import gc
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
    band,
    directional,
    prefix,
    lower,
    upper,
    schur,
    blocks_positive,
    diagnose_failure,
)
from resolvent import tail
from assembly import H, assemble, box, quadratic, endpoint
from localize import columns, total_gram, update
from localize96 import update_refined, update_baseline_lean
from certify96 import certified_floor96
from NUMERIA_V186S41.physical import row_norm

PINS = [
    "e750357f187d2de2a8df5a2aef082fa82201623c6a475d050d3c2b7b7f10dc83",
    "455a5e73b01fe98be8672eef71ed7a9e1a905d0c97a54b25ba7a7dade2bc1be9",
]
BASELINE_PINS = [
    "90b7c190c203369e2d8399c98307b611fd39c62b8c22ecc21ad1133948e35d00",
    "00645df1b4de0baef0fa5dbd6c91b112d0b910a5dab846064c98056d9504b79f",
]
NU = arb((1, -32))
Y = arb((1, -6))
QS = (5, 7, 3, 11, 13, 2, 17, 19)
M_BOX = 4
DEN = 1000
QUANT = 4096
PREC = 2048
# The archived M45/M53 spatial cap (pins M45 -> last['cap']); the
# improved-cap regime may only tighten it.
ARCHIVED_CAP = F(
    687800290968763451404986205, 146647780662669071777529856,
)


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


def schur96(head, debt, d, k):
    G = prefix(debt, k)
    M = prefix(head, k) - G
    test = certified_floor96(M)
    if test is None:
        return {"h": k, "status": "inconclusive"}
    floor, witness, method = test
    physical = min(floor, d) / (1 + (row_norm(G) / d).sqrt()) ** 2
    need(physical > 0, "physical lower bound")
    if isinstance(witness, dict):
        witness = dict(witness)
        witness["certifier"] = method
    else:
        witness = {"trace": witness, "certifier": method}
    return {
        "h": k,
        "status": "pass",
        "Schur": lower(floor),
        "physical": lower(physical),
        "blocks": witness,
    }


def replay(p, width, head, gg_control, A, eps, pole, d, f, cap):
    """M45 reference replay, pinned to the archived 1024-bit regime.

    Two regimes:
      * archived_replay (FAR == 6000 and cap == ARCHIVED_CAP): the exact
        M96R behavior — strict equality/overlap/sign checks, identical JSON;
      * improved_cap_or_far (finer cap partition and/or larger FAR): the
        archived record remains the regression control; the recomputed
        values may only IMPROVE, checked one-sided (the unrefined cross
        majorant may only shrink, the unrefined Schur minorant may only
        grow, the cap may never loosen).  No approval condition is
        weakened: the certification of the M45 direction still comes from
        the REFINED cross via M96R_on_M45.margin > 0 in solve().
    """
    with ctx.workprec(1024):
        raw = Path(m45.__file__).with_name("sector-%d.json" % p).read_bytes()
        need(sha256(raw).hexdigest() == PINS[p], "M45 pin")
        source = json.loads(raw)
        last = source["cases"][-1]
        need(ARCHIVED_CAP == F(last["cap"]), "archived cap pin")
        improved = (FAR != 6000) or (cap != ARCHIVED_CAP)
        need(cap > 0 and cap <= ARCHIVED_CAP, "spatial cap must never loosen")
        need(
            last["case"] == "quartic_balanced"
            and str(width) == source["width"]
            and (p, J, source["FAR"], source["head_max"]) == (p, 600, 6000, 54),
            "reference",
        )
        if not improved:
            need(
                F(last["cap"]) == cap
                and (p, ctx.prec, J, FAR, 54)
                == tuple(source[k] for k in ["parity", "bits", "J", "FAR", "head_max"]),
                "reference regime",
            )
        if p:
            return None, None, None
        rec = last["next_failure"]
        v = vector(rec["dyadic_direction"])
        need(rec["cause"] == "negative_direction_of_minorant" and v.nrows() == 53, "base direction")
        L45 = directional(list(range(0, 108, 2)), 2 * FAR, 20)
        G, _, _ = debit(prefix(gg_control, 54), prefix(A, 54), L45, d, f, eps, pole)
        base = quadratic(v, G)
        margin = quadratic(v, prefix(head, 54) - G)
        result = {}
        archived = {}
        for key, x in [
            ("physical_head", quadratic(v, head)),
            ("cross_majorant", base),
            ("Schur_minorant", margin),
        ]:
            b = rec["rayleigh"][key]
            lo, hi = endpoint(b["lo"]), endpoint(b["hi"])
            if key == "physical_head" or not improved:
                need(
                    lo <= x.upper() and hi >= x.lower(), "M45 overlap " + key
                )
            elif key == "cross_majorant":
                need(x.upper() <= hi, "M45 cross majorant must not loosen")
            else:
                need(x.lower() >= lo, "M45 Schur minorant must not loosen")
            archived[key] = dict(lo=b["lo"], hi=b["hi"])
            result[key] = box(x)
        if improved:
            need(base > 0, "reference sign (unrefined cross positive)")
            result["regime"] = "improved_cap_or_far"
            result["archived"] = archived
        else:
            need(margin < 0 and base > 0, "reference sign")
        result["needed_percent"] = box(-100 * margin / base)
        print("M45", margin.str(12), flush=True)
        return v, base, result


def baseline_debit(V, A, L, U, c, f, a, cap, eps, pole, d, p):
    """The archived M53 debit (6 centers, c^2/64 grid) for the comparison block."""
    qs0 = (5, 7, 3, 11, 13, 2)
    Z0 = columns(a, p, c, qs0)
    total0 = total_gram(a, p, c, qs0)
    gg0, control0, pivot0, hi0, penalty0 = update_baseline_lean(V, Z0, c, f, U, total0)
    G0, parts0, err0 = debit(gg0, A, L, d, f / 2, eps, pole)
    return G0, parts0, err0, dict(qs=list(qs0), exterior_64ths=hi0)


def debt_comparison(p, head, G0, parts0, err0, G, parts, err, improved=False):
    """Before/after on the archived failing direction, plus Loewner witness."""
    raw = (Path(__file__).with_name("baseline") / ("sector-96-%d.json" % p)).read_bytes()
    need(sha256(raw).hexdigest() == BASELINE_PINS[p], "baseline pin")
    rec = json.loads(raw)["next_failure"]
    w = vector(rec["dyadic_direction"])
    k = w.nrows()

    def quad(x):
        return quadratic(w, prefix(x, k))

    old = {
        "signed_rows": quad(parts0["signed_rows"]),
        "far_translation": quad(parts0["far_translation"]),
        "far_log": quad(parts0["far_log"]),
        "residue_and_pole": err0,
    }
    new = {
        "signed_rows": quad(parts["signed_rows"]),
        "far_translation": quad(parts["far_translation"]),
        "far_log": quad(parts["far_log"]),
        "residue_and_pole": err,
    }
    old_total = sum(old.values(), arb(0))
    new_total = sum(new.values(), arb(0))
    old_deficit = quad(head) - old_total
    new_deficit = quad(head) - new_total
    result = dict(
        direction_length=k,
        direction_cause=rec["cause"],
        archived_deficit=rec["rayleigh"]["Schur_minorant"],
        before={key: box(val) for key, val in old.items()},
        after={key: box(val) for key, val in new.items()},
        before_total=box(old_total),
        after_total=box(new_total),
        before_deficit=box(old_deficit),
        after_deficit=box(new_deficit),
        reduction_percent=box(100 * (1 - new_total / old_total)),
        needed_percent=rec["needed_percent"]["display"],
        matrix_loewner_before_ge_after=blocks_positive(G0 - G, arb(0)) is not None,
    )
    if improved:
        result["regime"] = "improved_cap_or_far"
        result["archived_cross_majorant"] = rec["rayleigh"]["cross_majorant"]
    return result


def _trim():
    """Memory hygiene between the assemble and Woodbury phases: the assemble
    phase allocates and frees several large transient matrices; returning
    their arena to the OS keeps the 2048-bit Woodbury peak within the
    sandbox ceiling (measured: FAR=8000 was OOM-killed without this)."""
    gc.collect()
    try:
        ctypes.CDLL("libc.so.6").malloc_trim(0)
    except OSError:
        pass


def solve(p):
    width, head, V, A, L, eps, pole, tailpole, cap, recipe, quad, info = assemble(p)
    _trim()
    a = ball(width)
    c = ball(cap)
    d, U = tail(a, p, c, tailpole, J, FAR, 4)
    f = band(a, p, c, tailpole, FAR, FAR + 1, False)[0]
    need(f / 2 > d > 0, "far allocation")
    Z = columns(a, p, c, QS, m=M_BOX, den=DEN)
    total = total_gram(a, p, c, QS, m=M_BOX, den=DEN)
    gg, pivot, units, loss, penalty, (D, X, B) = update_refined(V, Z, c, f, U, total, quant=QUANT)
    print("boxes", p, Z.ncols(), units, penalty.str(12), flush=True)
    zcols = Z.ncols()  # recorded before freeing: the JSON needs only the count
    Z = None  # the full box matrix is no longer needed; free ~300 MB before replay/baseline
    v, base, reference = replay(p, width, head, D, A, eps, pole, d, f, cap)
    G0, parts0, err0, recipe0 = baseline_debit(V, A, L, U, c, f, a, cap, eps, pole, d, p)
    comparison = [schur(head, G0, d, h) for h in [52, 53, 54, 55]]
    G, parts, err = debit(gg, A, L, d, f / 2, eps, pole)
    report = {}
    if p == 0:
        cross = quadratic(v, G)
        margin = quadratic(v, head - G)
        gain = 100 * (1 - cross / base)
        print("M96R-on-M45", margin.str(12), gain.str(10), flush=True)
        need(margin > 0 and gain > 0, "target direction")
        report = dict(cross=box(cross), margin=box(margin), reduction_percent=box(gain))
    trials = [schur96(head, G, d, i) for i in range(52, H + 1)]
    print(
        "trials",
        p,
        [
            (
                r["h"],
                r.get("Schur", {}).get("dyadic"),
                r.get("blocks", {}).get("certifier") if isinstance(r.get("blocks"), dict) else None,
            )
            for r in trials
        ],
        flush=True,
    )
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
    comp = debt_comparison(p, head, G0, parts0, err0, G, parts, err,
                           improved=(FAR != 6000) or (cap != ARCHIVED_CAP))
    print("comparison", p, "reduction", comp["reduction_percent"]["display"],
          "after_deficit", comp["after_deficit"]["display"], flush=True)
    V = None  # last use was the baseline debit; free before serialization
    import ctypes as _ct
    gc.collect()
    try:
        _ct.CDLL("libc.so.6").malloc_trim(0)
    except OSError:
        pass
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
        M96R_on_M45=report,
        control=comparison,
        overlaps=H * H,
        quad=quad,
        moments=info,
        tail_floor=lower(d),
        far_floor=lower(f),
        boxes=dict(
            q=list(QS),
            side=3,
            width="1/1000",
            count=zcols,
            exterior_64ths=float(units) / QUANT * 64,
            exterior_units=units,
            exterior_grid="c^2/%d" % QUANT,
            exterior_loss=box(loss),
            penalty=box(penalty),
            min_pivot=lower(pivot),
            far_remaining=lower(f / 2),
            woodbury=dict(
                raw_gram_trace=box(D.trace()),
                correction_trace=box((X.transpose() * B.solve(X)).trace()),
            ),
        ),
        digamma=upper(eps),
        pole_cross=upper(pole),
        tail_pole=upper(tailpole),
        nu="2^-32",
        y="1/64",
        trials=trials,
        last_pass=last,
        next_failure=fail,
        debt_comparison=comp,
        baseline=dict(
            description="archived M53 debit (6 centers, c^2/64 exterior grid)",
            recipe=recipe0,
            trials=comparison,
        ),
        S30_bridge=False,
        full_1050=False,
        L2_certified=False,
        L3_certified=False,
        RH_certified=False,
    )


if __name__ == "__main__":
    ctx.prec = PREC
    Path(sys.argv[2]).write_text(
        json.dumps(solve(int(sys.argv[1])), indent=2, sort_keys=True) + "\n"
    )
