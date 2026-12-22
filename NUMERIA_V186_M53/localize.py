"""Positive part of cI-A retained by disjoint interval tests."""

from flint import arb, arb_mat, ctx
from certify import J, FAR, ACTIVE_TERMS, need, subset, blocks_positive


def primitives(x, last):
    x = x.min(arb(1)).max(arb(-1))
    row = [arb(1), x.mid()]
    err = x.rad()
    for k in range(1, last + 1):
        z = ((2 * k + 1) * x * row[k] - k * row[k - 1]) / (k + 1)
        err += z.rad()
        row.append(z.mid())
    rad = ((last + 2) ** 2 * err).upper()
    need(rad < arb((1, -880)), "accuracy of recurrence")
    return [1 - x] + [
        (row[k - 1] - row[k + 1] + arb(0, 2 * rad)) / (2 * k + 1) for k in range(1, last + 1)
    ]


def columns(a, p, c, qs=(5, 7, 3), m=3, den=1000):
    need(0 < m and p in (0, 1) and den > 0, "box parameters")
    width = arb(1) / den
    shifts = [(arb(0), c)] + [
        (sign * arb(q).log(), -arb(r).log() / arb(q).sqrt())
        for q, r in ACTIVE_TERMS
        for sign in [-1, 1]
    ]
    centers = [abs(arb(q).log() - a) for q in qs]
    need(all(m * width < x < a - m * width for x in centers), "support")
    centers = centers + [-x for x in centers]
    for i, x in enumerate(centers):
        for j, y in enumerate(centers):
            for k, (s, _) in enumerate(shifts):
                if i != j or k:
                    need(abs(x - y + s) > 2 * m * width, "separation")
    size = 2 * m * len(qs)
    deg = range(p, 2 * FAR + p, 2)
    scale = [(a * (2 * n + 1) / width).sqrt() for n in deg]
    Z = arb_mat(FAR, size)
    for i, x in enumerate(centers[: len(qs)]):

        def endpoint(t):
            values = [arb(0)] * FAR
            for s, w in shifts:
                y = t + s
                if y > a:
                    continue
                if y < -a:
                    if not p:
                        values[0] += 2 * w
                    continue
                row = primitives(y / a, deg[-1])
                values = [v + w * row[n] for v, n in zip(values, deg, strict=True)]
            return values

        left = endpoint(x - m * width)
        for l in range(2 * m):
            right = endpoint(x + (l + 1 - m) * width)
            for k in range(FAR):
                Z[k, i * 2 * m + l] = scale[k] * (left[k] - right[k])
            left = right
    return Z


def update(V, Z, c, f, U, total=None, ratio=2):
    from resolvent import weighted_band

    n, h, r = V.nrows(), V.ncols(), Z.ncols()
    Zb = subset(Z, J, FAR)
    W = arb_mat(n, h + r)
    for i in range(n):
        for j in range(h):
            W[i, j] = V[i, j]
        for j in range(r):
            W[i, j + h] = Zb[i, j]
    Gram, pivot = weighted_band(W, U)

    def sub(i, j, k, l):
        return arb_mat(k, l, [Gram[i + s, j + t] for s in range(k) for t in range(l)])

    D = sub(0, 0, h, h)
    X = sub(h, 0, r, h)
    B = sub(h, h, r, r)
    Zgram = Z.transpose() * Z
    if total is None:
        total = arb_mat(r, r)
        for i in range(r):
            total[i, i] = 2 * c * c
    remainder = total - Zgram
    lo, hi = 0, 129
    while hi - lo > 1:
        k = (lo + hi) // 2
        if blocks_positive(-remainder, -k * c * c / 64) is not None:
            hi = k
        else:
            lo = k
    need(hi <= 128, "exterior Gram")
    loss = hi * c * c / 64
    penalty = c + ratio * loss / f
    for i in range(r):
        B[i, i] += penalty
    need(blocks_positive(B, arb(0)) is not None, "positive Woodbury denominator")
    return D - X.transpose() * B.solve(X), D, pivot, hi, penalty


def total_gram(a, p, c, qs, m=3, den=1000):
    """Exact overlap formula before any Legendre projection."""
    w = arb(1) / den
    terms = [(arb(0), c)] + [
        (sign * arb(q).log(), -arb(r).log() / arb(q).sqrt())
        for q, r in ACTIVE_TERMS
        for sign in (-1, 1)
    ]
    lists = []
    for q in qs:
        x = abs(arb(q).log() - a)
        for l in range(-m, m):
            parts = []
            for s, t in terms:
                u = (x + l * w + s).max(-a)
                v = (x + (l + 1) * w + s).min(a)
                if v < u:
                    continue
                parts.append((u, v, t))
            lists.append(parts)
    n = len(lists)
    G = arb_mat(n, n)
    zero = arb(0)
    for i, col in enumerate(lists):
        for j in range(i, n):
            val = arb(0)
            for u, v, t in col:
                for r, s, b in lists[j]:
                    length = (v.min(s) - u.max(r)).max(zero)
                    reflected = (v.min(-r) - u.max(-s)).max(zero)
                    val += t * b * (length + (-1) ** p * reflected)
            G[i, j] = G[j, i] = val / w
    return G
