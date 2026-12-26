"""Translation rows from one sequence of Legendre primitives over all shifts."""

from flint import arb, arb_mat
from certify import ACTIVE_TERMS, need
from extended import contact


def translation_rows(width, modes, p, stop, start=0):
    """All scaled translation rows with indices [start,stop), columns 0..h-1.

    Before scaling, Q(n,m) sums the integrals of P_n(x)P_m(x-y)
    on [y-1,1] over shifts y, with the usual positive masses. For n>0
    let F_n=(P_{n+1}-P_{n-1})/(2n+1), and let F_0(u)=u+1. The
    integral of d(F_n(x)F_m(x-y)) vanishes by the endpoint values.
    Consequently, for n>m>=1,
       Q(n,m+1) = Q(n,m-1)+(2m+1)/(2n+1)*(Q(n-1,m)-Q(n+1,m)).
    For m=0 replace Q(n,m-1) by -Q(n,0). The coefficients do not
    depend on y. Under x -> y-x, Q(n,m)=(-1)^(n+m) Q(m,n).
    We only use equal parities.
    """
    h = len(modes)
    need(p in (0, 1) and 0 <= start < stop and h > 0, "rows domain")
    need(list(modes) == list(range(p, 2 * h + p, 2)), "rows modes")
    # For the highest column, row n requires seeds through n + m.
    last = modes[-1]
    size = max(stop, h)
    limit = 2 * (size - 1) + p + last
    seeds = [arb(0)] * (limit + 1)
    for q, r in ACTIVE_TERMS:
        mass = arb(r).log() / arb(q).sqrt()
        values = contact(width, q, limit)
        seeds = [x + mass * v for x, v in zip(seeds, values, strict=True)]
    roots = [arb(4 * i + 2 * p + 1).sqrt() for i in range(size)]
    result = arb_mat(stop - start, h)
    previous = []
    current = seeds[::2]
    for m in range(last + 1):
        # current[i] encloses Q(m+2i,m).
        if m % 2 == p:
            j = m // 2
            for k in range(max(j, start), size):
                value = roots[k] * roots[j] * current[k - j]
                if start <= k < stop:
                    result[k - start, j] = value
                if k < h and j != k and start <= j < stop:
                    result[j - start, k] = value
        if m == last:
            break
        if m == 0:
            nxt = [
                -seeds[2 * i + 1] + (current[i] - current[i + 1]) / (4 * i + 3)
                for i in range(len(current) - 1)
            ]
        else:
            nxt = [
                previous[i + 1]
                + (2 * m + 1) * (current[i] - current[i + 1]) / (2 * m + 4 * i + 3)
                for i in range(len(current) - 1)
            ]
        previous, current = current, nxt
    return result
