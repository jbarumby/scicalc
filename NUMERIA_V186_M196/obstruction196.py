"""Independent physical upper tests and two-column resolvent in a harmonic subspace.

All sign decisions are directed. Approximate solves and factors are used as
dyadic trial points only. The upper tests require no hypothesis about zeros.
"""

from fractions import Fraction as Q
from hashlib import sha256
import json
import re
import sys

import flint
from flint import acb, arb, arb_mat, ctx

K = 350
BITS = 768
POINTS = (338, 342, 344)
POWERS = (
    (2, 2),
    (3, 3),
    (4, 2),
    (5, 5),
    (7, 7),
    (8, 2),
    (9, 3),
    (11, 11),
    (13, 13),
    (16, 2),
    (17, 17),
    (19, 19),
    (23, 23),
    (25, 5),
    (27, 3),
    (29, 29),
    (31, 31),
)


def need(test, message):
    if not test:
        raise ArithmeticError(message)


def dyadic(x):
    need(x.is_exact() and x.is_finite(), "finite dyadic")
    n, e = x.man_exp()
    return [str(n), int(e)]


def box(x):
    with ctx.workprec(128):
        lo, hi = x.lower(), x.upper()
        need(lo <= x and x <= hi, "outward enclosure")
        return dict(lo=dyadic(lo), hi=dyadic(hi))


def hash_point(M):
    digest = sha256(f"{M.nrows()} {M.ncols()}\n".encode())
    for i in range(M.nrows()):
        for j in range(M.ncols()):
            x = M[i, j]
            need(x.is_exact() and x.is_finite(), "point")
            n, e = x.man_exp()
            digest.update(f"{int(n):x} {int(e)}\n".encode())
    return digest.hexdigest()


def terms(L, h):
    need(L >= arb(33) / 10 and L + h < arb(7) / 2 and h > 0, "window")
    need((L + h).exp() < 32, "power guard")
    rows = []
    for q, p in POWERS:
        d = arb(q).log()
        need(d < L or L + h < d, "unresolved contact")
        if d < L:
            rows.append((q, p, d, arb(p).log() / arb(q).sqrt()))
    return rows


def harmonics(L, h, rows, k, *, check_integrals=False):
    # D: diagonal, S: divided differences, B: even boundary coefficient.
    pi = arb.pi()
    need(1 <= k <= K, "test frequencies")
    need(sum(t for _, _, _, t in rows) < 16, "weight mass")
    E = [(-L * (4 * j + 1) / 2).exp() for j in range(99)]
    err = arb(0, arb((1, -800)))
    need(
        (-L * 397 / 2).exp() / (1 - (-2 * L).exp()) < arb((1, -800)),
        "geometric remainder",
    )
    c = -(arb(2).log() + pi / 4) - (arb(1) / 4).digamma() / 2
    D = []
    S = []
    w = []
    B = []
    for j in range(k + 1):
        t = 2 * pi * j / L
        need(abs(t) < 700, "Lipschitz constant")
        z = acb(arb(1) / 4, t / 2)
        g = z.digamma()
        v = g.imag / 2
        u = z.polygamma(1).real / 4
        b = c + g.real / 2
        for i, e in enumerate(E):
            d = arb(4 * i + 1) / 2
            s = d * d + t * t
            v -= e * t / s
            u -= e * (d * d - t * t) / s**2
            b += e * d / s
        v += err
        u += err
        b += err
        diag = g.real - pi.log() + 2 * u / L
        for _, _, d, tau in rows:
            sin, cos = (d * t).sin_cos()
            v += tau * sin
            diag -= 2 * tau * cos * (1 - d / L)
            b -= tau * cos
        S.append(v)
        D.append(diag)
        w.append(t)
        B.append(b)
    need(S[0].contains(0), "zero frequency")
    if check_integrals:
        with ctx.workprec(192):
            for j in range(min(3, k + 1)):
                independent(L, rows, w[j], D[j], S[j], B[j])
    for p in (0, 1):
        n = k + 1 - p
        M = arb_mat(n, n)
        Z = arb_mat(n, 2)
        sh = (L / 4).sinh()
        V = []
        for j in range(p, k + 1):
            r = ((1 + int(j > 0)) / L).sqrt()
            t = w[j]
            pole = 2 * sh * r * (-t if p else arb(1) / 2) / (arb(1) / 4 + t * t)
            V.append(pole)
            a = arb(0) if p else r / 2
            b = r * S[j] - 2 * sh * pole if p else r * B[j] + 2 * (L / 4).cosh() * pole
            Z[j - p, 0] = b + (h.log() - 1) * a
            Z[j - p, 1] = a
        for j in range(p, k + 1):
            for i in range(p, j + 1):
                entry = D[j] if i == j else (S[j] - S[i]) / (pi * (j - i))
                if i > 0:
                    entry += (-1) ** p * (S[j] + S[i]) / (pi * (j + i))
                elif j > 0:
                    entry *= arb(2).sqrt()
                entry += 2 * (-1) ** p * V[i - p] * V[j - p]
                M[i - p, j - p] = M[j - p, i - p] = entry
        yield p, M, Z


def floor_proof(M, ell, margin):
    """Dyadic Cholesky proposal. All rows are checked on the original M."""
    n = M.nrows()
    need(n == M.ncols() and ell > 0 and margin > 0, "test floor")
    D = arb_mat(n, n)
    for i in reversed(range(n)):
        d = (
            M[i, i].mid()
            - ell
            - margin
            - sum((D[i, j] ** 2 for j in range(i + 1, n)), arb(0))
        )
        need(d > 0, "pivot")
        D[i, i] = d.sqrt().mid()
        for k in range(i):
            v = M[k, i].mid() - sum(
                (D[k, j] * D[i, j] for j in range(i + 1, n)), arb(0)
            )
            D[k, i] = (v / D[i, i]).mid()
    err = M - D * D.transpose()
    for i in range(n):
        err[i, i] -= ell + margin
    eta = max(
        sum((err[i, j].abs_upper() for j in range(n)), arb(0)).upper() for i in range(n)
    )
    need(eta < margin, "Gram residual")
    return dict(
        factor=hash_point(D),
        floor=dyadic(ell),
        shift=dyadic(margin),
        gram_error=box(eta),
    )


def upper_trial(M):
    n = M.nrows()
    x = arb_mat(n, 1)
    x[0, 0] = 1
    for _ in range(2):
        trial = M.mid().solve(x, algorithm="approx").mid()
        x = (trial / trial[0, 0]).mid()
    ray = (x.transpose() * M * x)[0, 0] / (x.transpose() * x)[0, 0]
    need(ray > 0, "positive trial")
    margin = arb((1, -32)) * ray.mid()
    ell = (ray.mid() - 2 * margin).mid()
    return (
        dict(
            rayleigh=box(ray),
            trial_digest=hash_point(x),
            last_diag=box(M[n - 1, n - 1]),
            **floor_proof(M, ell, margin),
        ),
        ell,
    )


def response(M, Z, h, ell):
    n = M.nrows()
    X = M.mid().solve(Z.mid(), algorithm="approx").mid()
    T = M * X
    Y = X.transpose() * Z
    H = Y + Y.transpose() - X.transpose() * T
    r = Z - T
    debit = sum((v.abs_upper() ** 2 for v in r.entries()), arb(0)) / ell
    geom = arb(n).sqrt() * 65536 * h * (1 - h.log())
    small = geom / ell.sqrt()
    data = combine_response(H, debit, small, h)
    first = Z[0, 0].abs_lower()
    need(first > geom, "first boundary entry")
    return (
        dict(
            solve_digest=hash_point(X),
            edge_error=box(geom),
            first_entry=box(first),
            **data,
        ),
        H,
        debit,
        small,
    )


def combine_response(H, debit, small, h):
    need(H[0, 1].overlaps(H[1, 0]), "symmetry")
    # At a double eigenvalue the ball for a sum of squares can cross zero.
    # The exact discriminant is nonnegative by the real symmetric formula.
    diff = H[0, 0] - H[1, 1]
    disc = diff * diff + 4 * H[0, 1] * H[0, 1]
    need(disc.is_finite() and disc.upper() >= 0, "real discriminant")
    root = disc.sqrt() if disc >= 0 else arb(0).union(disc.upper().sqrt())
    lead = (H.trace() + root) / 2
    need(lead > 0 and small > 0 and lead.sqrt() > small, "response")
    lo = (lead.sqrt() - small) ** 2
    hi = ((lead + debit).sqrt() + small) ** 2
    base = lo.union(hi)
    need(base > 0 and base.rad() < base * arb((1, -100)), "width of harmonic response")
    return dict(
        lead=box(lead),
        mandl_debit=box(debit),
        matrix=[box(H[0, 0]), box(H[0, 1]), box(H[1, 1])],
        weighted_error=box(small),
        resolvent_over_h=box(base),
        resolvent=box(h * base),
    )


def geometry(a):
    L = arb(a) / 100
    h = (-48 * (L + 1) ** 2).exp()
    rows = terms(L, h)
    results = []
    total = arb_mat(2, 2)
    loss, edge = arb(0), arb(0)
    for p, M, Z in harmonics(L, h, rows, K, check_integrals=True):
        test, ell = upper_trial(M)
        rec, H, debit, small = response(M, Z, h, ell)
        total += H
        loss += debit
        edge += small**2
        results.append(dict(parity=p, size=M.nrows(), **test, **rec))
    return dict(
        L100=a,
        h=box(h),
        active=[[q, p] for q, p, _, _ in rows],
        parities=results,
        combined=combine_response(total, loss, edge.sqrt(), h),
    )


def independent(L, rows, t, D, S, B):
    """Separate Acb quadrature at low frequencies. Removable zeros use sinc."""
    i = acb(0, 1)

    def common(x):
        return (x / 2).exp() / (2 * (i * x).sinc())

    def integrate(f):
        z = acb.integral(lambda x, _: common(x) * f(x), 0, L)
        need(
            z.is_finite() and z.imag.contains(0) and z.real.rad() < arb((1, -140)),
            "quadrature",
        )
        return z.real

    sin = integrate(lambda x: t * (t * x).sinc())
    cos = integrate(lambda x: t**2 * x * (t * x / 2).sinc() ** 2 / 2)
    extra = integrate(lambda x: (t * x).cos())
    z = (-L / 2).exp()
    third = z.atanh() + z.atan()
    d0 = (arb(1) / 4).digamma() - arb.pi().log() + 2 * (cos + third + extra / L)
    b0 = cos + third - arb(2).log() - arb.pi() / 4
    for _, _, d, w in rows:
        sin += w * (t * d).sin()
        b0 -= w * (t * d).cos()
        d0 -= 2 * w * (1 - d / L) * (t * d).cos()
    for x, y in ((sin, S), (b0, B), (d0, D)):
        need(x.overlaps(y) and x.rad() < arb((1, -135)), "independent harmonic entry")


def num(pair):
    m, e = pair
    need(
        isinstance(m, str) and str(int(m)) == m and type(e) is int and abs(e) < 20000,
        "dyadic endpoint",
    )
    return int(m) * Q(2) ** e


def bounds(data):
    l, u = num(data["lo"]), num(data["hi"])
    need(l <= u, "order")
    return l, u


def overlaps(x, y):
    return max(x[0], y[0]) <= min(x[1], y[1])


def check_response(r, h):
    lead = bounds(r["lead"])
    debit = bounds(r["mandl_debit"])
    small = bounds(r["weighted_error"])
    val = bounds(r["resolvent_over_h"])
    actual = bounds(r["resolvent"])
    a, b, d = map(bounds, r["matrix"])
    q = Q(10) ** -28
    need(
        0 < small[0] <= small[1] < Q(10) ** -307
        and 0 <= debit[0] <= debit[1] < Q(10) ** -118,
        "error budget",
    )
    need(
        10000 < lead[0] <= lead[1] < 10**9 and min(val) > 0 and min(actual) > 0,
        "response sign",
    )
    need(max(lead[1], val[1]) < min(lead[0], val[0]) * (1 + q), "relative response")
    need(
        overlaps((h[0] * val[0], h[1] * val[1]), actual)
        and actual[1] < actual[0] * (1 + q),
        "response scale",
    )
    # Largest root of the 2 by 2 characteristic polynomial.
    need(lead[1] >= max(a[0], d[0]) and len(r["matrix"]) == 3, "leading diagonal")
    b2 = (
        0 if b[0] <= 0 <= b[1] else min(abs(x) for x in b) ** 2,
        max(abs(x) for x in b) ** 2,
    )
    interval = (
        max(0, lead[0] - a[1]) * max(0, lead[0] - d[1]),
        (lead[1] - a[0]) * (lead[1] - d[0]),
    )
    need(overlaps(b2, interval), "leading root")


def validate(d):
    need(
        d["bits"] == BITS
        and d["K"] == K
        and d["compressed_only"] is True
        and d["assumes_RH"] is False,
        "scope",
    )
    need([r["L100"] for r in d["geometries"]] == list(POINTS), "lengths")
    for r in d["geometries"]:
        length = r["L100"]
        h = bounds(r["h"])
        need(Q(10) ** -412 < h[0] <= h[1] < Q(10) ** -399, "strip length")
        need(
            r["active"]
            == [list(t) for t in (POWERS if length == 344 else POWERS[:-1])],
            "contact list",
        )
        need([p["parity"] for p in r["parities"]] == [0, 1], "parities")
        for row in r["parities"]:
            p = row["parity"]
            need(type(p) is int and row["size"] == K + 1 - p, "dimension")
            need(
                all(
                    re.fullmatch("[0-9a-f]{64}", row[z])
                    for z in ("trial_digest", "factor", "solve_digest")
                ),
                "digest",
            )
            floor = num(row["floor"])
            margin = num(row["shift"])
            q = bounds(row["rayleigh"])
            need(
                0 < bounds(row["gram_error"])[1] < margin
                and 0 < floor < q[0] <= q[1] < Q(2) ** (-485 + 16 * p),
                "compression",
            )
            need(
                q[0] <= floor + 2 * margin <= q[1]
                and floor + 2 * margin == margin * 2**32,
                "shift",
            )
            need(bounds(row["last_diag"])[0] > 3, "last harmonic")
            geo = bounds(row["edge_error"])
            small = bounds(row["weighted_error"])
            need(
                0 < geo[0] <= geo[1] < Q(10) ** -386
                and overlaps(
                    tuple(y * y for y in geo), tuple(y * y * floor for y in small)
                ),
                "edge scaling",
            )
            first = bounds(row["first_entry"])[0] - geo[1]
            need(
                first > 0
                and first**2 > q[1] * bounds(row["resolvent_over_h"])[1] * 10**130,
                "scalar loss",
            )
            check_response(row, h)
        g = r["combined"]
        check_response(g, h)
        for j, c in enumerate(g["matrix"]):
            intervals = [bounds(row["matrix"][j]) for row in r["parities"]]
            need(overlaps(bounds(c), tuple(map(sum, zip(*intervals)))), "combined Gram")
        for key, power in (("mandl_debit", 1), ("weighted_error", 2)):
            costs = [bounds(row[key]) for row in r["parities"]]
            need(
                overlaps(
                    tuple(x**power for x in bounds(g[key])),
                    tuple(sum(z**power for z in v) for v in zip(*costs)),
                ),
                "combined error",
            )


def audit():
    need(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    with ctx.workprec(BITS):
        out = dict(
            bits=BITS,
            K=K,
            compressed_only=True,
            assumes_RH=False,
            geometries=[geometry(a) for a in POINTS],
        )
    validate(out)
    return out


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, sort_keys=True))
