"""Spatial Gram via exact Legendre primitives and an integration by parts."""

from flint import arb, arb_mat, ctx
from certify import need, ACTIVE_TERMS
from localize import primitives


def spatial_gram(shifts, modes, bits):
    """Compute the physical Gram for signed shifts (both directions of each).

    Let Q(n,m) be the sum over both signed shifts d,e of their masses
    times the integral of P_n(x+d) P_m(x+e) over their common support
    [L,U] in [-1,1].  Write F_n(x) = integral(P_n,-1,x).  For n>=1,
    F_n vanishes at both endpoints.  Integration of d(F_n F_m) gives
    the same recurrence as for translation rows, with boundary term
    (2m+1)[F_n F_m]_L^U. For n,m>=1 and n+m odd this boundary sum
    is 2*C_n*C_m, with C_n=sum_{d<0}mass(d)*F_n(1+d):
    the lower endpoints give the opposite sign by reflection, and the
    upper endpoint is zero unless U=1 (one argument would equal 1).
    Initial values Q(n,0) and Q(n,1) use d(F_n) and d(F_n P_1);
    their boundary sums also equal twice the upper endpoint sum by
    reflection for even and odd n respectively. Q(0,0) uses lengths.
    """
    p = modes[0]
    h = len(modes)
    need(p in (0, 1) and list(modes) == list(range(p, p + 2 * h, 2)), "spatial modes")
    last = modes[-1]
    nmax = 2 * last
    C = [arb(0)] * (nmax + 1)
    # seed0[2i] for Q(2i,0), seed1[2i+1] for the boundary in Q(2i+1,1)
    seed = [arb(0)] * (nmax + 1)
    terms = [(s * y, w) for y, w in shifts for s in (-1, 1)]
    for d, wd in terms:
        need(-2 < d < 2 and (d < 0 or d > 0), "interior shift")
        if d < 0:
            upper = primitives(1 + d, nmax)
            for n in range(1, nmax + 1):
                C[n] -= wd * upper[n]
        for e, we in terms:
            L = (-arb(1)).max(-1 - d).max(-1 - e)
            U = arb(1).min(1 - d).min(1 - e)
            if U < L:
                continue
            need(L < U, "separated contacts")
            weight = wd * we
            seed[0] += weight * (U - L)
            if d > 0 and not e > d:
                # If d is largest the upper endpoint gives F_n(1)=0.
                # Equality is allowed only for the very same shift.
                need(e < d or e is d, "shift ordering")
                continue
            # localize.primitives(x,k)[n] integrates from x to +1;
            # for n>=1 this equals -F_n(x).
            row = upper if e < 0 else primitives(U + d, nmax)
            odd_weight = 2 * weight * (U + e)
            even_weight = 2 * weight
            for n in range(1, nmax + 1, 2):
                seed[n] -= odd_weight * row[n]
                seed[n + 1] -= even_weight * row[n + 1]
    roots = [(arb(2 * m + 1) / 2).sqrt() for m in modes]
    result = arb_mat(h, h)
    previous = []
    current = seed[::2]
    for m in range(last + 1):
        if m % 2 == p:
            j = m // 2
            with ctx.workprec(bits):
                for k in range(j, h):
                    result[j, k] = result[k, j] = roots[j] * roots[k] * current[k - j]
        if m == last:
            break
        if m == 0:
            nxt = [
                seed[2 * i + 1] + (current[i] - current[i + 1]) / (4 * i + 3)
                for i in range(len(current) - 1)
            ]
        else:
            nxt = [
                previous[i + 1]
                + (2 * m + 1)
                * (
                    (current[i] - current[i + 1]) / (4 * i + 2 * m + 3)
                    + 2 * C[m] * C[m + 1 + 2 * i]
                )
                for i in range(len(current) - 1)
            ]
        previous, current = current, nxt
    return result, {
        "polynomial_degree": nmax,
        "method": "Legendre primitive boundary recurrence",
        "signed_shifts": len(terms),
    }


def projection(width, p, j, k, F, bits):
    """M160 translation recurrence, storing just columns [j,k)."""
    need(p in (0, 1) and 0 <= j < k <= F, "projection geometry")
    from extended import contact

    modes = list(range(p, 2 * k + p, 2))
    last = modes[-1]
    limit = 2 * (F - 1) + p + last
    seeds = [arb(0)] * (limit + 1)
    for q, r in ACTIVE_TERMS:
        mass = arb(r).log() / arb(q).sqrt()
        values = contact(width, q, limit)
        seeds = [x + mass * v for x, v in zip(seeds, values, strict=True)]
    roots = [arb(4 * i + 2 * p + 1).sqrt() for i in range(F)]
    result = arb_mat(F, k - j)
    previous = []
    current = seeds[::2]
    for m in range(last + 1):
        if m % 2 == p:
            t = m // 2
            with ctx.workprec(bits):
                if t < j:
                    for l in range(j, k):
                        result[t, l - j] = roots[l] * roots[t] * current[l - t]
                else:
                    for l in range(t, F):
                        v = roots[l] * roots[t] * current[l - t]
                        result[l, t - j] = v
                        if l < k and t != l:
                            result[t, l - j] = v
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
