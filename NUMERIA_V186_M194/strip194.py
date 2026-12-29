"""Physical translates of one rectangle. This is a restricted family of tests."""

from hashlib import sha256
from math import isqrt

from flint import arb, ctx

BITS = 320
GRID = 192
SAMPLE_TERMS = 4096
TARGET = 6


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def dyadic(x, upper=False):
    y = x * 2**GRID
    m = (y.upper().ceil() if upper else y.lower().floor()).unique_fmpz()
    require(m is not None and x.is_finite(), "outward dyadic rounding")
    return [str(m), -GRID]


def enclosure(x):
    return {"lo": dyadic(x), "hi": dyadic(x, True)}


def prime_powers(end):
    """All q = p**m, m>=1, with log(q) strictly below end."""
    n = int(end.exp().floor().unique_fmpz())
    require(n < end.exp() < n + 1, "support boundary")
    prime = bytearray([1]) * (n + 1)
    for p in range(2, isqrt(n) + 1):
        if prime[p]:
            for j in range(p * p, n + 1, p):
                prime[j] = 0
    powers = {}
    for p in range(2, n + 1):
        if prime[p]:
            logp = arb(p).log()
            q = p
            while q <= n:
                require(q not in powers, "duplicate prime power")
                powers[q] = (arb(q).log(), logp / arb(q).sqrt())
                q *= p
    return sorted(powers.items())


def triangle(powers, length, lag, exact_contact=False):
    """Direct triangular weighting, with a symbolic equality in one case."""
    total = arb(0)
    hit = arb(0)
    for q, (u, c) in powers:
        overlap = length - abs(lag - u)
        if q == 27 and exact_contact:
            require((length + lag - u).contains(0) and lag < u, "symbolic equality")
            overlap = arb(0)
        if overlap > 0:
            term = c * overlap / length
            total += term
            if q == 27:
                hit = term
        else:
            require(overlap <= 0, "triangular contact")
            if lag < u:
                break
    return total, hit


def sum_tail(k):
    # Sum_{j >= k} (2j+1/2)^(-2), first summand + decreasing integral.
    s = arb(4 * k + 1) / 2
    return 1 / s**2 + 1 / (2 * s)


def diagonal(length, powers):
    # Sum 1/(2j+1/2)^2, then two absolutely convergent exponential tails.
    t0 = arb(2).zeta(arb(1) / 4) / 4

    def exponential(t):
        k = 100
        total = sum(
            (
                (-t * (4 * j + 1) / 2).exp() / (arb(4 * j + 1) / 2) ** 2
                for j in range(k)
            ),
            arb(0),
        )
        error = sum_tail(k) * (-t * (4 * k + 1) / 2).exp()
        return total + arb(0, error.upper())

    p1 = exponential(length)
    p2 = exponential(2 * length)
    alpha0 = (arb(1) / 4).digamma() - arb.pi().log()
    arch = alpha0 + 2 * (t0 - p1) / length
    pole = 32 * (length / 4).sinh() ** 2 / length
    primes, _ = triangle(powers, length, arb(0))
    return arch - 2 * primes + pole, pole, (t0 - 2 * p1 + p2) / length


def series(length):
    return [
        (1 - (-length * (4 * j + 1) / 2).exp()) ** 2
        / (length * (arb(4 * j + 1) / 2) ** 2)
        for j in range(SAMPLE_TERMS)
    ]


def arch_cross(lag, length, coeff, full=False):
    d = lag - length
    require(d > 0, "use the endpoint formula at R=L")
    k = (
        SAMPLE_TERMS
        if full
        else (5 if d > 3 else 16 if d > 1 else 48 if d > arb(1) / 8 else 256)
    )
    z = (-d / 2).exp()
    step = z**4
    total = arb(0)
    for i in range(k - 1, -1, -1):
        total = total * step + coeff[i]
    error = z ** (4 * k + 1) * sum_tail(k) / length
    return z * total + arb(0, error.upper())


def probes(length, powers, coeff, base, pole, j0):
    out = {}
    contact = arb(27).log() - length
    eps = arb((1, -40))
    for tag, lag in (
        ("a161", length),
        ("a162", arb(163) / 100),
        ("before27", contact - eps),
        ("at27", contact),
        ("after27", contact + eps),
        ("a165", arb(169) / 100),
    ):
        prime, hit = triangle(powers, length, lag, exact_contact=tag == "at27")
        j = j0 if tag == "a161" else arch_cross(lag, length, coeff, full=True)
        pol = pole * (lag / 2).cosh()
        d = pol - prime - j
        if tag in ("after27", "a165"):
            require(hit > 0, "missing 27")
        else:
            require(hit == 0, "premature 27")
        if tag == "after27":
            expected = arb(3).log() / arb(27).sqrt() * eps / length
            require(hit.overlaps(expected), "27 weight")
        require(d.rad() < arb((1, -GRID)) and base > abs(d), "probe positivity")
        out[tag] = {
            k: enclosure(v)
            for k, v in dict(
                lag=lag,
                half_width=(length + lag) / 2,
                pole=pol,
                prime=prime,
                prime_27=hit,
                arch=j,
                cross=d,
                even=base + d,
                odd=base - d,
            ).items()
        }
    return out


def sweep(length, stop, powers, coeff, base, pole, j0):
    # The triangle of q changes slope by (+1,-2,+1)*weight/L.
    events = []
    slope = arb(0)
    for q, (u, c) in powers:
        for side in (-1, 0, 1):
            knot = u + side * length
            change = (-2 if side == 0 else 1) * c / length
            if knot < length:
                slope += change
            elif knot < stop:
                require(knot > length, "start event")
                events.append((knot, q, side, change))
            else:
                require(knot > stop, "end event")
    events.sort(key=lambda e: e[0].mid())
    events.append((stop, 0, 0, arb(0)))
    digest = sha256()
    minima = [arb(1), arb(1)]
    count = 0
    deepest = 0

    def smooth(r):
        return pole * (r / 2).cosh() - arch_cross(r, length, coeff)

    def panel(left, right, f0, f1, p0, p1, depth=0):
        nonlocal count, deepest
        # Smooth term increases. Linear prime sum takes its extrema at endpoints.
        lo = (base + f0 - max(p0.upper(), p1.upper())).lower()
        hi = (base - f1 + min(p0.lower(), p1.lower())).lower()
        if min(lo, hi) > arb((1, -TARGET)):
            count += 1
            deepest = max(deepest, depth)
            minima[0] = min(minima[0], lo)
            minima[1] = min(minima[1], hi)
            digest.update(f"{depth},{dyadic(lo)[0]},{dyadic(hi)[0]}\n".encode())
            return
        require(depth < 30, "unresolved band")
        mid = (left + right) / 2
        fm = smooth(mid)
        pm = (p0 + p1) / 2
        panel(left, mid, f0, fm, p0, pm, depth + 1)
        panel(mid, right, fm, f1, pm, p1, depth + 1)

    left = length
    f0 = pole * (length / 2).cosh() - j0
    p0 = triangle(powers, length, length)[0]
    for right, q, side, change in events:
        require(left < right, "ordered contacts")
        digest.update(f"q={q},{side}\n".encode())
        f1 = smooth(right)
        p1 = p0 + slope * (right - left)
        panel(left, right, f0, f1, p0, p1)
        slope += change
        left, f0, p0 = right, f1, p1
    require(p0.overlaps(triangle(powers, length, stop)[0]), "terminal prime sum")
    return dict(
        knots=len(events) - 1,
        panels=count,
        depth=deepest,
        panel_sha256=digest.hexdigest(),
        even_floor=dyadic(minima[0]),
        odd_floor=dyadic(minima[1]),
    )


def audit():
    """Directed audit independent of any matrix certificate or stored outputs."""
    with ctx.workprec(BITS):
        length = arb(161) / 100
        stop = 12 - length
        powers = prime_powers(arb(12))
        base, pole, j0 = diagonal(length, powers)
        coeff = series(length)
        require(0 < base < 1 and j0 > 0, "rectangle diagonal")
        return dict(
            family="two_disjoint_translates",
            length="161/100",
            half_width_range=["161/100", "6"],
            bits=BITS,
            grid=GRID,
            prime_powers=len(powers),
            self_value=enclosure(base),
            samples=probes(length, powers, coeff, base, pole, j0),
            continuous=sweep(length, stop, powers, coeff, base, pole, j0),
            restricted_only=True,
            global_growth_proved=False,
        )


if __name__ == "__main__":
    import json

    print(json.dumps(audit(), sort_keys=True, indent=2))
