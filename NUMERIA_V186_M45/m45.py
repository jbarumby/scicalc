"""M45: physical Schur on E_h plus Q600, including the M31 dyadic witnesses."""

import json, sys
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as F
from flint import arb, arb_mat, ctx, __version__ as flint_version
import certify as old
from certify import (
    J,
    R,
    FAR,
    SOURCE,
    need,
    authenticate,
    inputs,
    HYBRID_SOURCE,
    ACTIVE_TERMS,
    replay_cap,
    inverse_power_entries,
    ball,
    moments,
    components,
    spatial_gram,
    translation_rows,
    directional,
    subset,
    digamma_residue,
    pole_cross,
    pole_debit,
    band,
    weighted,
    schur,
    prefix,
    diagnose_failure,
    lower,
    upper,
)
from resolvent import tail, weighted_band
from cap import improve

H = 54
PINS = [
    "d83e07bcc2ecb7a8e3b6060145ba52282c89ad6b97bdd5f9a5616b22a0c1f0ca",
    "802b8e02375cb9005c221bd8805b71296453a5254c71c9e5505e1428b269b29b",
]


def endpoint(pair):
    m, e = pair
    return arb((int(m), int(e)))


def box(x):
    need(x.is_finite(), "infinite value")
    return dict(lo=lower(x)["dyadic"], hi=upper(x)["dyadic"], display=x.str(16))


def prior(p):
    raw = Path(old.__file__).with_name("result-%s.json" % p).read_bytes()
    need(sha256(raw).hexdigest() == PINS[p], "M31 pin")
    base = json.loads(raw)
    row = next(r for r in base["results"] if r["links"])
    diag = row["diagnostic"]
    k = [45, 48][p]
    need((J, R, FAR, p) == (base["J"], base["R"], base["FAR"], base["parity"]), "same sector")
    need(
        diag["first_unresolved_prefix_at_zero_shift"] == k
        and diag["cause"] == "negative_direction_of_minorant",
        "archived failure",
    )
    v = arb_mat(k, 1, [endpoint(t) for t in diag["dyadic_direction"]])
    need(v[k - 1, 0] == 1 and all(x.is_exact() for x in v.entries()), "dyadic witness")
    return v, diag, base


def quadratic(v, M):
    return (v.transpose() * prefix(M, v.nrows()) * v)[0, 0] / (v.transpose() * v)[0, 0]


def solve(p):
    need(p in (0, 1), "parity")
    v, old_diag, archive = prior(p)
    k = v.nrows()
    authenticate(SOURCE)
    width, _ = inputs(SOURCE / "NUMERIA_V186S32/sources/v97-prepared.zip")
    hybrid = json.loads((SOURCE / HYBRID_SOURCE).read_bytes())
    need(F(hybrid["width_exact"]) == width, "width")
    exact_cap, checks = replay_cap(width, hybrid["spatial_schur"])
    need([q for q, _ in ACTIVE_TERMS] == checks["prime_powers"], "prime support")
    need(not inverse_power_entries(width, p, H, 20, cut=J), "nonzero mixed inverse power")
    a = ball(width)
    modes = list(range(p, p + 2 * H, 2))
    shifts = [(arb(q).log() / a, arb(r).log() / arb(q).sqrt()) for q, r in ACTIVE_TERMS]
    common, info = moments(width, 2 * modes[-1], reflected=True)
    arch, ar, poles = components(width, modes, p, shifts, common)
    head = arch - ar + poles
    G, quad = spatial_gram(shifts, modes)
    rows = translation_rows(width, modes, p, FAR)
    need(
        all(ar[i, j].overlaps(rows[i, j]) for i in range(H) for j in range(H)),
        "translation mismatch",
    )
    print("translation overlap", p, H * H, flush=True)
    A = G - rows.transpose() * rows
    L = directional(modes, 2 * FAR + p, 20)
    # The angular trace and dyadic Hankel majorant depend on the assembly size
    # and precision. The archived comparator needs exactly the M31 choices.
    with ctx.workprec(archive["bits"]):
        L31 = directional(modes[: old.H], 2 * FAR + p, 20)
    V = subset(rows, J, FAR)
    roots = [arb(2 * m + 1).sqrt() for m in modes]
    for i in range(J, FAR):
        n = 2 * i + p
        s = arb(2 * n + 1).sqrt()
        for j, m in enumerate(modes):
            V[i - J, j] = s * roots[j] / ((n - m) * (n + m + 1)) - V[i - J, j]
    eps = digamma_residue(width, p, J, 20)
    pole = pole_cross(width, J)
    tailpole = pole_debit(width, J, p)
    y = arb(1) / 64
    need(
        str(width) == archive["width"] and str(exact_cap) == archive["checks"]["spatial_cap_exact"],
        "model",
    )
    newcap, recipe = improve(width, hybrid["spatial_schur"]["weights"])
    need(0 < newcap < exact_cap, "better spatial bound required")
    print("cap", p, recipe["cap"], flush=True)
    head_ray = quadratic(v, head)
    reports = []
    cases = [
        ("M31", 0, exact_cap),
        ("linear", 1, exact_cap),
        ("quadratic", 2, exact_cap),
        ("quadratic_refined", 2, newcap),
        ("quartic_refined", 4, newcap),
        ("quartic_balanced", 4, newcap),
    ]
    for label, order, c in cases:
        nu = arb((1, -32)) if label == "quartic_balanced" else arb(1) / 256
        f = band(a, p, ball(c), tailpole, FAR, FAR + 1, False)[0]
        if label != "quartic_balanced":
            pivot = None
        if order == 0:
            d, U, b1 = band(a, p, ball(c), tailpole, J, R, True)
            _, W, b2 = band(a, p, ball(c), tailpole, R, FAR, True)
            gg = weighted(subset(V, 0, R - J), U, b1) + weighted(subset(V, R - J, FAR - J), W, b2)
        elif label != "quartic_balanced":
            d, U = tail(a, p, ball(c), tailpole, J, FAR, order)
            gg, pivot = weighted_band(V, U)
        need(f > d > 0, "infinite floor")
        size = old.H if order == 0 else H
        angular = L31 if order == 0 else L
        gg = prefix(gg, size)
        gf = ((1 + y) * prefix(A, size) + (1 + 1 / y) * angular) / f
        debt = (1 + nu) * (gg + gf)
        err = (1 + 1 / nu) * (eps + pole) ** 2 / d
        for i in range(size):
            debt[i, i] += err
        need(all(x.is_finite() for x in head.entries() + debt.entries()), "nonfinite")
        cross = quadratic(v, debt)
        margin = quadratic(v, prefix(head, size) - debt)
        if order == 0:
            for key, x in [
                ("physical_head", head_ray),
                ("cross_majorant", cross),
                ("Schur_minorant", margin),
            ]:
                rec = old_diag["rayleigh"][key]
                need(
                    endpoint(rec["lo"]) <= x.upper() and x.lower() <= endpoint(rec["hi"]),
                    "M31 disagreement " + key,
                )
            need(margin < 0 and cross > 0, "baseline sign")
            baseline = cross
            needed = 100 * (-margin) / cross
        decrease = 100 * (1 - cross / baseline)
        sizes = list(range(44, H + 1)) if order == 4 else sorted(set([k, 48]))
        trials = [schur(head, debt, d, h) for h in sizes]
        good = [x["h"] for x in trials if x["status"] == "pass"]
        last = max(good, default=0)
        failure = None
        if order == 4 and last < H:
            failure = diagnose_failure(head, debt, last)
            if "dyadic_direction" in failure:
                values = failure["dyadic_direction"]
                w = arb_mat(len(values), 1, [endpoint(x) for x in values])
                failure["components"] = {
                    name: box(val)
                    for name, val in [
                        ("signed_rows", (1 + nu) * quadratic(w, gg)),
                        ("far_translation", (1 + nu) * (1 + y) * quadratic(w, A) / f),
                        ("far_log", (1 + nu) * (1 + 1 / y) * quadratic(w, L) / f),
                        ("residue_and_pole", err),
                        (
                            "decrease_needed_percent",
                            -100 * quadratic(w, head - debt) / quadratic(w, debt),
                        ),
                    ]
                }
        if order >= 2:
            need(margin > 0 and k in good, "target not certified")
        if order == 4:
            need(48 in good, "48 modes")
        print(
            label,
            p,
            margin.str(12),
            decrease.str(9),
            [(t["h"], t.get("Schur", {}).get("dyadic")) for t in trials],
            flush=True,
        )
        reports.append(
            dict(
                case=label,
                nu=lower(nu)["dyadic"],
                order=order,
                cap=str(c),
                tail_floor=lower(d),
                far_floor=lower(f),
                min_LDL_pivot=None if pivot is None else lower(pivot),
                cross_on_M31=box(cross),
                margin_on_M31=box(margin),
                decrease_percent_on_M31=box(decrease),
                trials=trials,
                next_failure=failure,
            )
        )
    return dict(
        parity=p,
        bits=ctx.prec,
        flint=flint_version,
        J=J,
        FAR=FAR,
        head_max=H,
        width=str(width),
        prime_powers=checks["prime_powers"],
        overlaps=H * H,
        quad=quad,
        moments=info,
        improved_cap=recipe,
        M31_sha256=PINS[p],
        M31_size=k,
        head_on_M31=box(head_ray),
        needed_percent=box(needed),
        young_far="1/64",
        log_rank=20,
        digamma_order=20,
        digamma=upper(eps),
        pole_cross=upper(pole),
        tail_pole=upper(tailpole),
        cases=reports,
        S30_bridge=False,
        full_1050=False,
        L2_certified=False,
        L3_certified=False,
        RH_certified=False,
    )


if __name__ == "__main__":
    ctx.prec = 1024
    report = solve(int(sys.argv[1]))
    Path(sys.argv[2]).write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
