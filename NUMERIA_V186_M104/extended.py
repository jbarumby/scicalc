"""Extensions of M31, M45 and M53 for overlapping translated supports."""

from flint import arb, arb_mat, ctx
from certify import need, ball, FAR, ACTIVE_TERMS
from localize import primitives, total_gram


def contact(width, q, last):
    # Propagate point values and certify the residual by the generating function.
    with ctx.workprec(ctx.prec):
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
        return [1 - x] + [
            (v[k - 1] - v[k + 1]) / (2 * k + 1) for k in range(1, last + 1)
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
            if i != j:
                need(abs(x - y) > 2 * m * width, "separation")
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


def weighted_band(V, U, Z, start):
    """Banded unpivoted LDL^T followed by the Gram of D^-1/2 L^-1 V."""
    n, h = V.nrows(), V.ncols() + Z.ncols()
    w = len(U) - 1
    need(
        0 < w < n and all(len(row) == n - r for r, row in enumerate(U)),
        "upper diagonals",
    )
    pivots = []
    size = 360
    X = arb_mat(size, h)
    gram = arb_mat(h, h)
    waves = []
    lower = []
    for i in range(n):
        base = max(0, i - w)
        row = {}
        y = [V[i, j] for j in range(V.ncols())]
        y.extend(Z[start + i, j] for j in range(Z.ncols()))
        d = U[0][i]
        for k in range(base, i):
            t = U[i - k][k] - sum(
                (row[l] * pivots[l] * lower[k][l] for l in range(base, k)), arb(0)
            )
            z = t / pivots[k]
            row[k] = z
            d -= z * t
            y = [v - z * r for v, r in zip(y, waves[k], strict=True)]
        need(d > 0, "indeterminate tail pivot")
        waves.append(y)
        if i >= w:
            waves[i - w] = None
        pivots.append(d)
        lower.append(row)
        scale = 1 / d.sqrt()
        for j, v in enumerate(y):
            X[i % size, j] = scale * v
        if (i + 1) % size == 0 or i + 1 == n:
            gram += X.transpose() * X
            X = arb_mat(size, h)
    return gram, min(x.lower() for x in pivots)


def cost(a, p, c, qs, side, den):
    total = total_gram(a, p, c, qs, side, den)
    shifted = total_gram(a, p, c + 1, qs, side, den)
    gram = (shifted - total) / 2
    for j in range(gram.nrows()):
        gram[j, j] -= arb(1) / 2
    return total, gram
