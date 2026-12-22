"""Lower bounds from the compressed resolvent on a Legendre band."""

from functools import lru_cache
from flint import arb, arb_mat
from certify import b, band, J, need


def correction(a, p, start, stop, order):
    """Upper diagonals of 1/2 integral of terms 1:order, no right boundary bond."""
    need(start >= J and stop - start > order and order in range(1, 5), "domain")
    n = stop - start
    bs = [b(a, 2 * j + p) for j in range(start, stop)]
    diag = [arb(0)] * n
    off = []
    if start == J:
        k = 2 * J + p
        diag[0] = a * a / ((2 * k + 1) * (2 * k - 1))
    for i in range(n - 1):
        k = 2 * (start + i) + p
        u = a / arb((2 * k + 1) * (2 * k + 3)).sqrt()
        v = a / arb((2 * k + 5) * (2 * k + 3)).sqrt()
        diag[i] += u * u
        diag[i + 1] += v * v
        off.append(u * v)

    @lru_cache(maxsize=1024)
    def integral(idx):
        x, y = bs[idx[0]], bs[idx[-1]]
        k = len(idx) - 1
        if idx[0] == idx[-1]:
            return 1 / (k * x**k)
        if k == 1:
            return (x / y).log() / (x - y)
        return (integral(idx[1:]) - integral(idx[:-1])) / (x - y)

    out = [[arb(0)] * (n - r) for r in range(order + 1)]

    def walk(i, j, visits, coefficient):
        if j >= i:
            out[j - i][i] += coefficient * integral(tuple(sorted(visits)))
        if len(visits) <= order:
            advance(i, j, visits, coefficient)

    def advance(i, j, visits, c):
        if j:
            walk(i, j - 1, visits + (j - 1,), c * off[j - 1])
        walk(i, j, visits + (j,), c * diag[j])
        if j + 1 < n:
            walk(i, j + 1, visits + (j + 1,), c * off[j])

    for i in range(n):
        advance(i, i, (i,), arb(1) / 2)
    integral.cache_clear()
    return out


def tail(a, p, cap, pole, start, stop, order):
    floor, base, _ = band(a, p, cap, pole, start, stop, False)
    upper = correction(a, p, start, stop, order)
    upper[0] = [x + y for x, y in zip(upper[0], base, strict=True)]
    return floor, upper


def weighted_band(V, U):
    """Banded unpivoted LDL^T followed by the Gram of D^-1/2 L^-1 V."""
    n, h = V.nrows(), V.ncols()
    w = len(U) - 1
    need(0 < w < n and all(len(row) == n - r for r, row in enumerate(U)), "upper diagonals")
    pivots = []
    X = arb_mat(n, h)
    waves = []
    lower = []
    for i in range(n):
        base = max(0, i - w)
        row = {}
        y = [V[i, j] for j in range(h)]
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
        pivots.append(d)
        lower.append(row)
        scale = 1 / d.sqrt()
        for j, v in enumerate(y):
            X[i, j] = scale * v
    return X.transpose() * X, min(x.lower() for x in pivots)
