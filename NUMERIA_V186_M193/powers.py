"""Retain the positive difference between the uniform power loss and the exact loss."""

from flint import arb, arb_mat
from certify import ball, b, need, lower, upper
from binetaudit import expansion
from assembly import box
from variational import dot, quad


def recovery(width, p, first, stop, order=20):
    """Variational projection onto [first,stop-order) with all signed mixed rows."""
    need(first >= order and stop > first + order, "power projection")
    a = ball(width)
    coefficients, _ = expansion(order)
    need(all(c < 0 for c in coefficients), "power signs")
    n0 = 2 * first + p
    # One application of I in the orthonormal Legendre basis.
    up = {
        n: a / arb((2 * n + 1) * (2 * n + 3)).sqrt()
        for n in range(n0 - 2 * order - 1, 2 * stop + p + 2 * order)
    }
    bound = arb(0)
    product = arb(1)
    for k, c in enumerate(coefficients):
        product *= b(a, n0 - k)
        bound -= ball(c) * product
    W = arb_mat(stop - first, stop - first)
    for col in range(first, stop - order):
        i = col - first
        n = 2 * col + p
        v = {n: arb(1)}
        W[i, i] = bound
        for step in range(1, 2 * order + 1):
            nxt = {}
            for j, x in v.items():
                nxt[j + 1] = nxt.get(j + 1, arb(0)) + up[j] * x
                nxt[j - 1] = nxt.get(j - 1, arb(0)) - up[j - 1] * x
            v = nxt
            if step % 2 == 0:
                k = step // 2
                alpha = ball(coefficients[k - 1]) * (-1) ** k
                for j in range(i, i + k + 1):
                    W[j, i] += alpha * v[n0 + 2 * j]
        for j in range(i + 1, i + order + 1):
            W[i, j] = W[j, i]
    return W, bound


def refine(N, width, p, first, stats, baseline, exponent=54):
    stop = N.nrows()
    W, bound = recovery(width, p, first, stop)
    eps, rho = (
        arb((int(stats[key]["dyadic"][0]), stats[key]["dyadic"][1]))
        for key in ("eps", "rho")
    )
    old = arb((1, -30))
    new = arb((1, -exponent))
    need(0 < new < old, "reserve")
    # The original mixed debit is exactly (eps+rho)^2/old in the formula.
    extra = (eps + rho) ** 2 * (1 / new - 1 / old)
    result = arb_mat(N)
    for i in range(first):
        result[i, i] -= extra
    for i in range(stop - first):
        for j in range(max(i - 20, 0), min(i + 21, stop - first)):
            result[first + i, first + j] += W[i, j]
        result[first + i, first + i] += 2 * (old - new)
    detail = dict(
        first=first,
        limit=stop - 20,
        support_end=stop,
        order=20,
        uniform_power_bound=box(bound),
        mixed_increment=upper(extra),
        reserve=lower(new),
    )
    if baseline["status"] == "negative_minorant":
        v = arb_mat(stop, 1, list(map(int, baseline["vector"])))
        u = arb_mat(stop - first, 1, v.entries()[first:])
        norm = dot(v, v)
        detail.update(
            power_gain=box(quad(W, u) / norm), new_rayleigh=box(quad(result, v) / norm)
        )
    return result, detail
