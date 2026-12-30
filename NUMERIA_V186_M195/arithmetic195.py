"""Independent arithmetic audit. No zero tables, matrix or historical JSON input."""

from array import array
from heapq import merge
from math import isqrt
from flint import arb, ctx

BITS, GRID, LAST = 384, 192, 13
LIMIT = 2_300_000


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def box(y):
    """Two consecutive grid points enclosing a non-dyadic scalar."""
    require(y.is_finite() and y.rad() < arb((1, -GRID - 20)), "wide enclosure")
    scaled = y * 2**GRID
    lo = int(scaled.lower().floor().unique_fmpz())
    hi = int(scaled.upper().ceil().unique_fmpz())
    require(lo < scaled < hi and hi == lo + 1, "unresolved grid point")
    return {"lo": [str(lo), -GRID], "hi": [str(hi), -GRID]}


def bases(n):
    """Base prime of each prime power up to n, zero elsewhere."""
    prime = bytearray([1]) * (n + 1)
    for p in range(2, isqrt(n) + 1):
        if prime[p]:
            prime[p * p :: p] = bytes((n - p * p) // p + 1)
    table = array("I", [0]) * (n + 1)
    for p in range(2, n + 1):
        if prime[p]:
            q = p
            while q <= n:
                require(not table[q], "duplicated power")
                table[q] = p
                q *= p
    return table


def bracket(table, L, T):
    """Predecessor and successor among log(q) plus or minus L."""
    left, right = [], []
    for shift in (-L, L):
        bound = (T - shift).exp()
        n = int(bound.floor().unique_fmpz())
        require(1 <= n < bound < n + 1 < len(table), "cutoff range")
        j = n
        while j >= 2 and not table[j]:
            j -= 1
        k = n + 1
        while k < len(table) and not table[k]:
            k += 1
        require(k < len(table), "missing successor")
        left.append(arb(j).log() + shift if j >= 2 else L)
        right.append(arb(k).log() + shift)
    lo, hi = max(left), min(right)
    require(
        lo > L
        and lo < T < hi
        and hi + L < arb(len(table)).log()
        and not left[0].overlaps(left[1])
        and not right[0].overlaps(right[1]),
        "unresolved knots",
    )
    return lo, hi


def stream(table, L, stop, side):
    """Slope changes at the two feet and the center of every triangle."""
    for q, p in enumerate(table):
        if not p:
            continue
        u = arb(q).log()
        x = u + side * L
        if x > stop:
            break
        require(x < stop, "event at cutoff")
        c = (u if p == q else arb(p).log()) / arb(q).sqrt()
        yield x, side, q, c * (-2 if not side else 1) / L


def integrate(a, b, ea, eb, pa, pb, H, depth=0):
    """Enclose integral of positive part of H exp(t/2) minus an affine line."""
    width = b - a
    fa, fb = ea - pa, eb - pb
    if fa < 0 and fb < 0:
        return arb(0)
    error = eb * width**2 / 32
    if fa > error and fb > error:
        return 2 * (eb - ea) - width * (pa + pb) / 2
    if width < arb((1, -144)):
        return arb(0, (width * (fa.abs_upper() + fb.abs_upper())).upper())
    require(depth < 160, "insufficient resolution for integration")
    mid = (a + b) / 2
    em, pm = H * (mid / 2).exp(), (pa + pb) / 2
    return integrate(a, mid, ea, em, pa, pm, H, depth + 1) + integrate(
        mid, b, em, eb, pm, pb, H, depth + 1
    )


def at29(table, L):
    """Evaluate both sums at R=log(29) directly from the triangle."""
    sums = [arb(0), arb(0)]
    for q, p in enumerate(table):
        if not p:
            continue
        dist = (arb(q) / 29).log()
        if dist > L:
            break
        if dist < -L:
            continue
        require(abs(dist) < L, "triangle endpoint")
        term = arb(p).log() / arb(q).sqrt() * (1 - abs(dist) / L)
        sums[0] += term
        if p == q:
            sums[1] += term
    require(sums[0] > sums[1] > 0, "prime-only check")
    return sums


def diagonal(L, H):
    """Independent bound on S, for the conditional prime-only implication."""
    require(5 < L.exp() < 6, "small prime powers")
    subtotal = 2 * H + (arb(1) / 4).digamma() - arb.pi().log()
    for q, p in ((2, 2), (3, 3), (4, 2), (5, 5)):
        subtotal -= 2 * arb(p).log() / arb(q).sqrt() * (1 - arb(q).log() / L)
    stop = 2048
    for j in range(stop):
        s = arb(4 * j + 1) / 2
        subtotal += 2 * (1 - (-L * s).exp()) / (L * s * s)
    first = arb(4 * stop + 1) / 2
    ceiling = subtotal + 2 * (1 / first**2 + 1 / (2 * first)) / L
    require(0 < subtotal < ceiling < arb(84) / 1000 < L / 2, "rectangle diagonal")
    return dict(terms=stop, partial=box(subtotal), upper=box(ceiling))


def audit():
    """Use one ordered sweep of breakpoints, including the terminal half cell."""
    with ctx.workprec(BITS):
        L = arb(161) / 100
        H = 16 * (L / 4).sinh() ** 2 / L
        table = bases(LIMIT)
        direct = at29(table, L)
        bounds = {T: bracket(table, L, T) for T in range(2, LAST + 1)}
        end = bounds[LAST][1]
        stop = (end + arb(LIMIT).log() - L) / 2
        require(end < stop < arb(LIMIT).log() - L, "support coverage")
        markers = [(L, 0, 0, arb(0))]
        for T, (lo, hi) in bounds.items():
            markers.append(((lo + hi) / 2, T, 0, arb(0)))
        markers.append((arb(LAST), -1, 0, arb(0)))
        markers.sort(key=lambda v: v[0].mid())
        events = merge(
            *(stream(table, L, stop, k) for k in (-1, 0, 1)),
            markers,
            key=lambda t: t[0].mid(),
        )
        previous = arb(-2)
        p0 = p1 = s0 = s1 = arb(0)
        integral = trap = arb(0)
        nodes = positives = prime_count = 0
        smallest, argmin = None, None
        rows = []
        next_knot = None
        reached = checked29 = ended = False
        continuous = None
        for x, side, q, change in events:
            require(previous < x, "unseparated events")
            pp = p0 + s0 * (x - previous)
            prime = p1 + s1 * (x - previous)
            if reached:
                new_e = H * (x / 2).exp()
                integral += integrate(previous, x, old_e, new_e, p0, pp, H)
                old_e = new_e
                if not ended and (
                    (q and not side and q == table[q]) or (not q and side == -1)
                ):
                    # On this segment the prime-only triangular sum is convex.
                    margin = new_e * (x - last_center) ** 2 / 32
                    candidate = min(
                        (last_diff - margin).lower(), (new_e - prime - margin).lower()
                    )
                    continuous = (
                        candidate if continuous is None else min(continuous, candidate)
                    )
                    last_center, last_diff = x, new_e - prime
            if q:
                if side and reached:
                    if next_knot is not None:
                        require(next_knot.overlaps(x), "incorrect successor")
                        next_knot = None
                        if len(rows) == LAST - 1:
                            break
                    deficit = new_e - pp
                    require(deficit < 0 or deficit > 0, "deficit sign")
                    val = deficit if deficit > 0 else arb(0)
                    trap += (last_val + val) * (x - knot) / 2
                    last_val, knot = val, x
                    positives += int(deficit > 0)
                    nodes += 1
                if not side and q == table[q] and reached and x < LAST:
                    val = new_e - prime
                    require(val > 0, "prime center")
                    prime_count += 1
                    if smallest is None or val < smallest:
                        smallest, argmin = val, q
                    else:
                        require(val > smallest, "unresolved minimum")
                    if q == 29:
                        require(
                            pp.overlaps(direct[0]) and prime.overlaps(direct[1]),
                            "29 audit",
                        )
                        checked29 = True
                s0 += change
                if q == table[q]:
                    s1 += change
            elif not side:
                # The initial endpoint L is not a summand in A.
                reached = True
                old_e = H * (x / 2).exp()
                last_val, knot = arb(0), x
                last_center, last_diff = x, old_e - prime
            elif side == -1:
                require(x == LAST and reached and not ended, "prime interval")
                ended = True
            else:
                lo, hi = bounds[side]
                require(
                    next_knot is None and knot.overlaps(lo), "incorrect predecessor"
                )
                next_knot = hi
                total = trap + last_val * (x - knot)
                require(total > 0 and integral > 0, "nonpositive quadrature")
                rows.append(
                    dict(
                        T=side,
                        nodes=nodes,
                        positive=positives,
                        A=box(total),
                        midpoint=box(x),
                        integral_positive_B0=box(integral),
                        difference=box(total - integral),
                    )
                )
            p0, p1, previous = pp, prime, x
        require(
            checked29
            and ended
            and continuous > 0
            and len(rows) == LAST - 1
            and next_knot is None,
            "sweep incomplete",
        )
        return dict(
            length="161/100",
            bits=BITS,
            grid=GRID,
            finite_only=True,
            subexponential_bound_proved=False,
            eventual_prime_sign_proved=False,
            values=rows,
            prime_centers=dict(
                stop=LAST,
                count=prime_count,
                argmin=argmin,
                minimum=box(smallest),
                all_positive=True,
            ),
            log29=dict(powers=box(direct[0]), primes=box(direct[1])),
            prime_continuous_lower=box(continuous)["lo"],
            rectangle_diagonal=diagonal(L, H),
        )


if __name__ == "__main__":
    import json

    print(json.dumps(audit(), indent=2, sort_keys=True))
