"""Independent Q600 certificate. Run through reproduce.sh."""

import json, sys
from pathlib import Path
from fractions import Fraction as F
from flint import ctx, arb, arb_mat, __version__ as flint_version
from NUMERIA_V186S31.certify import ball, inputs, lower, upper
from NUMERIA_V186S37.physical_probes import ACTIVE_TERMS
from NUMERIA_V186S41.physical import prefix, row_norm
from NUMERIA_V186S43.block_schur import certified_floor, blocks_positive
from NUMERIA_V186S43.physical import diagnose_failure
from NUMERIA_V186S43.structural import spatial_gram, polys
from NUMERIA_V186S44.intermediate_tail import authenticate, replay_cap, pole_debit, HYBRID_SOURCE
from NUMERIA_V186S44.moments import components, moments
from NUMERIA_V186S44.angular import directional
from NUMERIA_V186S44.moved_cut import digamma_residue, pole_cross
from NUMERIA_V186S44.inverse_power import inverse_power_entries

J, R, FAR, H = 600, 3000, 6000, 48
SOURCE = Path("s37")


def need(cond, why):
    if not cond:
        raise ArithmeticError(why)


def primitives(width, q, last):
    # Propagate point values and certify the residual by the generating function.
    with ctx.workprec(1024):
        x = arb(q).log() / ball(width) - 1
        need(-1 < x < 1, "contact outside interval")
        v = [arb(1), x.mid()]
        err = x.rad()
        for n in range(1, last + 1):
            val = ((2 * n + 1) * x * v[-1] - n * v[-2]) / (n + 1)
            err += val.rad()
            v.append(val.mid())
        rad = ((last + 2) ** 2 * err).upper()
        need(rad < arb((1, -900)), "primitive error")
        v = [z + arb(0, rad) for z in v]
        return [1 - x] + [(v[k - 1] - v[k + 1]) / (2 * k + 1) for k in range(1, last + 1)]


def translation_rows(width, modes, p, stop):
    a = ball(width)
    h = len(modes)
    z = arb_mat(stop, h)
    order = modes[-1]
    roots = [arb(2 * m + 1).sqrt() for m in modes]
    for q, r in ACTIVE_TERMS:
        y = arb(q).log() / a
        coeff = list(polys(-y, order))
        row = primitives(width, q, 2 * (stop - 1) + p + order + 1)
        M = arb_mat(stop, order + 1)
        for j in range(order + 1):
            for i in range(stop):
                M[i, j] = row[2 * i + p]
            if j < order:
                row = [row[1]] + [
                    ((n + 1) * row[n + 1] + n * row[n - 1]) / (2 * n + 1)
                    for n in range(1, len(row) - 1)
                ]
        X = arb_mat(
            order + 1,
            h,
            [coeff[m][i] * roots[j] for i in range(order + 1) for j, m in enumerate(modes)],
        )
        product = M * X
        mass = arb(r).log() / arb(q).sqrt()
        for i in range(stop):
            scale = mass * arb(4 * i + 2 * p + 1).sqrt()
            for j in range(h):
                z[i, j] += scale * product[i, j]
    return z


def b(a, n):
    return 4 * a * a / ((2 * n - 1) * (2 * n + 3))


def band(a, p, cap, pole, start, stop, links):
    # Binet and Cauchy-Schwarz with the global b_J for the t^-1 loss.
    shift = (2 * arb.pi()).log() + cap + pole + b(a, 2 * J + p).sqrt() / 3
    bs = [b(a, 2 * i + p) for i in range(start, stop)]
    d = [-v.log() / 2 - 2 * v - shift for v in bs]
    need(d[0] > 0 and all(x < y for x, y in zip(d, d[1:])), "tail floor")
    first = d[0].lower()
    off = [arb(0)] * (len(d) - 1)
    if links:
        for i, (x, y) in enumerate(zip(bs, bs[1:])):
            n = 2 * (i + start) + p
            u = a / arb((2 * n + 1) * (2 * n + 3)).sqrt()
            v = a / arb((2 * n + 5) * (2 * n + 3)).sqrt()
            d[i] += u * u / (2 * x)
            d[i + 1] += v * v / (2 * y)
            off[i] = u * v * (x / y).log() / (2 * (x - y))
    return first, d, off


def weighted(rows, d, off):
    # X^* (LDL^*)^-1 X by forward substitution, without midpoint solves.
    need(len(d) == rows.nrows() == len(off) + 1, "LDL shape")
    X = arb_mat(rows.nrows(), rows.ncols())
    for i, diag in enumerate(d):
        if i:
            mult = off[i - 1] / pivot
            pivot = diag - mult * off[i - 1]
            y = [rows[i, j] - mult * v for j, v in enumerate(y)]
        else:
            pivot = diag
            y = [rows[0, j] for j in range(rows.ncols())]
        need(pivot > 0, "tail pivot")
        s = 1 / pivot.sqrt()
        for j, v in enumerate(y):
            X[i, j] = s * v
    return X.transpose() * X


def subset(M, l, r):
    return arb_mat(r - l, M.ncols(), [M[i, j] for i in range(l, r) for j in range(M.ncols())])


def compare(A, B, k):
    # Prove B <= (1-r) A uniformly. No tuning enters the Schur test.
    a, b0 = prefix(A, k), prefix(B, k)
    need(blocks_positive(a, arb(0)) is not None, "arithmetic reference")
    good, bad = 0, 10001
    need(blocks_positive(a - b0, arb(0)) is not None, "no confirmed decrease")
    while bad - good > 1:
        mid = (bad + good) // 2
        if blocks_positive((10000 - mid) * a - 10000 * b0, arb(0)) is not None:
            good = mid
        else:
            bad = mid
    return good


def schur(head, debt, d, k):
    G = prefix(debt, k)
    M = prefix(head, k) - G
    test = certified_floor(M)
    if test is None:
        return {"h": k, "status": "inconclusive"}
    floor, witness = test
    physical = min(floor, d) / (1 + (row_norm(G) / d).sqrt()) ** 2
    need(physical > 0, "physical lower bound")
    return {
        "h": k,
        "status": "pass",
        "Schur": lower(floor),
        "physical": lower(physical),
        "blocks": witness,
    }


def direction(M, new_M, ga0, ga1, k):
    # Dyadic trial, minimizing the central quadratic with last coordinate fixed.
    P = prefix(M, k - 1).mid()
    need(blocks_positive(P, arb(0)) is not None, "leading block")
    rhs = arb_mat(k - 1, 1, [-M[i, k - 1].mid() for i in range(k - 1)])
    x = P.solve(rhs).mid()
    v = arb_mat(k, 1, x.entries() + [arb(1)])
    norm = (v.transpose() * v)[0, 0]

    def value(L):
        return (v.transpose() * prefix(L, k) * v)[0, 0] / norm

    old, new = value(ga0), value(ga1)
    need(old > 0 and new > 0, "bad directional debit")
    return dict(
        h=k,
        vector=[lower(z)["dyadic"] for z in v.entries()],
        arithmetic_old_lower=lower(old),
        arithmetic_new_upper=upper(new),
        decrease_percent_lower=lower(100 * (1 - new / old)),
        old_minorant_lower=lower(value(M)),
        new_minorant_lower=lower(value(new_M)),
    )


def compute(p):
    need(p in (0, 1), "parity")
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
    U = subset(rows, R, FAR)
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
    nu, y = arb(1) / 256, arb(1) / 64
    results = []
    L0 = directional(modes, 2 * R + p, 20)
    for links in (False, True):

        def section(start, stop):
            return band(a, p, ball(exact_cap), tailpole, start, stop, links)

        d, near, nearoff = section(J, R)
        r, mid, midoff = section(R, FAR)
        f = section(FAR, FAR + 1)[0]
        need(d < r < f, "floor order")
        ga0 = (A + U.transpose() * U) / r
        ga1 = weighted(U, mid, midoff) + A / f
        bound = compare(ga0, ga1, 31)
        print("arith", p, links, bound, flush=True)
        # Split at R and FAR, dropping the two positive linking bonds.
        gn = weighted(subset(V, 0, R - J), near, nearoff)
        gg = gn + weighted(subset(V, R - J, FAR - J), mid, midoff)
        debt = (1 + nu) * (gg + ((1 + y) * A + (1 + 1 / y) * L) / f)
        err = (1 + 1 / nu) * (eps + pole) ** 2 / d
        reference = (1 + nu) * (gn + (1 + y) * ga0 + (1 + 1 / y) * L0 / r)
        for i in range(H):
            debt[i, i] += err
            reference[i, i] += err
        need(all(x.is_finite() for x in debt.entries() + head.entries()), "nonfinite")
        trials = [schur(head, debt, d, k) for k in (30, 31, 32, 36, 40, 44, 45, 46, 47, H)]
        last = max(t["h"] for t in trials if t["status"] == "pass")
        diagnostic = diagnose_failure(head, debt, last) if last < H else None
        ref_trials = [schur(head, reference, d, k) for k in (31, 32)]
        dirs = [direction(head - reference, head - debt, ga0, ga1, k) for k in (31, 32)]
        print(p, links, [(t["h"], t.get("Schur", {}).get("dyadic")) for t in trials], flush=True)
        results.append(
            dict(
                links=links,
                diagnostic=diagnostic,
                reference_trials=ref_trials,
                local_directions=dirs,
                arithmetic_decrease_basis_points_h31=bound,
                arithmetic_reference="unweighted Gram j>=3000 divided by d3000",
                floors=[lower(x) for x in (d, r, f)],
                trials=trials,
            )
        )
    return dict(
        parity=p,
        bits=ctx.prec,
        version=flint_version,
        width=str(width),
        J=J,
        R=R,
        FAR=FAR,
        young=["1/256", "1/64"],
        log_rank=20,
        digamma_order=20,
        checks=checks,
        digamma=upper(eps),
        pole_cross=upper(pole),
        tail_pole=upper(tailpole),
        quad=quad,
        moments=info,
        translation_overlaps=H * H,
        results=results,
        original_direction_replayed=False,
        S30_bridge=False,
        full_1050=False,
        L2_certified=False,
        L3_certified=False,
        RH_certified=False,
    )


if __name__ == "__main__":
    ctx.prec = 896
    result = compute(int(sys.argv[1]))
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
