"""Real moments, independent rational S41/S44 checks and a Binet remainder."""

from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from math import comb, factorial

from flint import arb, ctx

from certify import SOURCE, HYBRID_SOURCE, ball, lower, upper, need
from NUMERIA_V186S41 import high_arch
from NUMERIA_V186S44 import inverse_power


@lru_cache(maxsize=None)
def bernoulli(n):
    """Stirling numbers of the second kind, convention B_1 = -1/2."""
    row = [1]
    for _ in range(n):
        row = [0] + [row[k - 1] + k * row[k] for k in range(1, len(row))] + [1]
    return sum(Q((-1) ** k * factorial(k) * s, k + 1) for k, s in enumerate(row))


def moment(k):
    return abs(bernoulli(2 * k)) / (4 * k)


def coefficient(k):
    # Extract the shifted coefficient of t^-2k via B_{2k}(1/4).
    n = 2 * k
    poly = sum(comb(n, j) * bernoulli(j) / 4 ** (n - j) for j in range(n + 1))
    return (-1) ** (k + 1) * 4**k * poly / n


def constants(k):
    """Three disjoint bounds on the terms remaining after order k."""
    need(type(k) is int and 1 <= k <= 20, "unsupported Binet order")
    elementary = (Q(1, 2 * k + 2) + 2) / 4 ** (k + 1)
    shift = sum(
        2 * 4**j * moment(j) * Q(comb(2 * k + 1, 2 * j - 1), 4 ** (k + 1 - j))
        for j in range(1, k + 1)
    )
    lam = Q(k + 1, 3)
    # t^2 / |z^2 + u^2| <= 4 + 8u <= 4 + 4 lam + 4u^2 / lam.
    integral = 2 * 4**k * ((4 + 4 * lam) * moment(k + 1) + 4 * moment(k + 2) / lam)
    return dict(elementary=elementary, shift=shift, integral=integral)


def improved_constant(order=20):
    return sum(constants(order).values())


def expansion(order):
    """Replacement for high_arch.expansion. Only the remainder changes."""
    remainder = improved_constant(order)
    coeff = tuple(coefficient(k) for k in range(1, order + 1))
    original, old = high_arch.expansion(order)
    need(original == coeff and 0 < remainder < old, "inconsistent S41 expansion")
    return coeff, remainder


def legacy_constant(k):
    elementary = (Q(1, 2 * k + 2) + 2) / 4 ** (k + 1)
    shift = sum(2 * 16**j * moment(j) for j in range(1, k + 1))
    integral = 4**k * (
        Q(32 * factorial(2 * k + 1), 6 ** (2 * k + 2))
        + Q(128 * factorial(2 * k + 2), 3 * 6 ** (2 * k + 3))
    )
    return elementary + shift + integral


def eta_zeta(s, terms):
    """Euler transform. Every forward difference used here lies in [0,1]."""
    need(s >= 2 and terms >= 1, "eta domain")
    row = [arb(1) / i**s for i in range(1, terms + 1)]
    eta = arb(0)
    for q in range(terms):
        eta += row[0] * arb((1, -q - 1))
        row = [a - b for a, b in zip(row, row[1:])]
    return (eta + arb((1, -terms - 1), (1, -terms - 1))) / (1 - arb((1, 1 - s)))


def check_moment(k):
    s = 2 * k
    exact = moment(k)
    # The first enclosure does not use gamma(), zeta() or Bernoulli numbers.
    v = factorial(s - 1) * eta_zeta(s, 192) / (2 * arb.pi()) ** s
    w = arb(s).gamma() * arb(s).zeta() / (2 * arb.pi()) ** s
    need(
        v.contains(ball(exact))
        and w.overlaps(ball(exact))
        and v.rad() < ball(exact) * arb((1, -180)),
        "real Binet moment",
    )
    return dict(
        k=k,
        bernoulli=str(bernoulli(s)),
        moment=str(exact),
        gamma_zeta_lo=lower(v)["dyadic"],
        gamma_zeta_hi=upper(v)["dyadic"],
    )


def by_primitives(width, p, h, cut, coeff):
    """Repeated first primitives, independently of the S43 double step."""
    need(0 < h <= cut and cut >= len(coeff), "primitive support")
    weights = [(-(width**2)) ** k * c for k, c in enumerate(coeff, 1)]
    entries = {}
    for n in range(2 * cut + p, 2 * (h + len(coeff)) + p, 2):
        state = {n: Q(1)}
        for i in range(1, 2 * len(coeff) + 1):
            nxt = {}
            for m, r in state.items():
                value = r / (2 * m + 1)
                nxt[m - 1] = nxt.get(m - 1, 0) - value
                nxt[m + 1] = nxt.get(m + 1, 0) + value
            state = nxt
            if i % 2 == 0:
                for m, val in state.items():
                    if m < 2 * h:
                        entries[n, m] = (
                            entries.get((n, m), 0) + val * weights[i // 2 - 1]
                        )
    return {pair: u for pair, u in entries.items() if u}


def check_boundary(width, p, h, cut, coeff):
    k = len(coeff)
    ref = inverse_power.inverse_power_entries(width, p, h, k, cut=cut)
    independent = by_primitives(width, p, h, cut, coeff)
    pairs = {
        (2 * (cut + i) + p, 2 * (h - 1 - l) + p)
        for i in range(k - (cut - h))
        for l in range(k - (cut - h) - i)
    }
    need(ref == independent and set(ref) == pairs, "S44 positions or signs")
    digest = sha256()
    for (n, m), v in sorted(independent.items()):
        # Real ratio, independently evaluated as the quotient of two roots.
        value = ball(v) * arb(2 * n + 1).sqrt() / arb(2 * m + 1).sqrt()
        actual = inverse_power.normalized_entry(n, m, ref[n, m])
        need(
            value.overlaps(actual)
            and not actual.contains(0)
            and actual.rad() < actual.abs_upper() * arb((1, -700)),
            "S44 normalization",
        )
        digest.update(f"{n},{m},{v.numerator:x}/{v.denominator:x}\n".encode("ascii"))
    return dict(
        head=h, cut=cut, parity=p, count=len(pairs), rational_sha256=digest.hexdigest()
    )


def audit():
    """No input from the reference certificate. Verify exact and Arb identities."""
    width = Q(json.loads((SOURCE / HYBRID_SOURCE).read_bytes())["width_exact"])
    with ctx.workprec(768):
        need(
            all(bernoulli(n) == high_arch.bernoulli(n) for n in range(45)),
            "S41 Bernoulli numbers",
        )
        moments = [check_moment(k) for k in range(1, 23)]
        for k in range(1, 21):
            coeff, new = expansion(k)
            old = legacy_constant(k)
            need(old == high_arch.expansion(k)[1], "S41 constant")
        need(coeff[0] == Q(-1, 24), "leading sign")
        boundaries = [
            check_boundary(width, p, h, j, coeff)
            for h, j in ((192, 192), (192, 193), (193, 193))
            for p in (0, 1)
        ]
        return dict(
            bits=768,
            eta_terms=192,
            moments=moments,
            coefficients=list(map(str, coeff)),
            boundary=boundaries,
            order=20,
            old=str(old),
            improved=str(new),
            ratio=str(new / old),
            improved_parts={k: str(v) for k, v in constants(20).items()},
        )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, sort_keys=True))
