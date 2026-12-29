"""Uniform continuation of the Binet estimate by clamped primitives on Q_h."""

from fractions import Fraction as Q
from math import comb
from flint import arb, ctx
from certify import need, b, ball, upper
from binetaudit import coefficient, moment, bernoulli, expansion, high_arch
from NUMERIA_V186S44.angular import directional as base_angular

K = 32


def coefficients(k):
    need(1 <= k <= K, "Binet audit order")
    # Derive independently from displaced even Bernoulli numbers.
    for j in range(2 * k + 5):
        need(bernoulli(j) == high_arch.bernoulli(j), "Bernoulli recurrence")
    coeff = []
    for j in range(1, k + 1):
        x = (-1) ** (j + 1) * (2 - 4**j) * Q(bernoulli(2 * j), 2 * j * 4**j)
        need(x == coefficient(j) and x < 0, "shifted coefficient")
        coeff.append(x)
    lam = Q(k + 1, 3)
    elementary = (Q(1, 2 * k + 2) + 2) / 4 ** (k + 1)
    shift = sum(
        2 * 4**i * moment(i) * Q(comb(2 * k + 1, 2 * i - 1), 4 ** (k + 1 - i))
        for i in range(1, k + 1)
    )
    integ = 2 * 4**k * ((4 + 4 * lam) * moment(k + 1) + 4 * moment(k + 2) / lam)
    return tuple(coeff), elementary + shift + integ


def primitive_bound(width, p, cut, order, ends):
    n = 2 * cut + p
    need(order == 20 and n >= 2 * K + 2 and p in (0, 1), "clamped degree")
    coeff, C = coefficients(K)
    need(
        coefficients(order) == expansion(order)
        and coeff[:order] == expansion(order)[0],
        "validated truncation",
    )
    a = ball(width)
    product = arb(1)
    charges = []
    total = arb(0)
    for i in range(1, 2 * K + 3):
        product *= b(a, n - i + 1)
        if i % 2 == 0 and i > 2 * order:
            scale = -coeff[i // 2 - 1] if i <= 2 * K else C
            value = (ball(scale) * product.sqrt()).upper()
            total += value
            charges.append(dict(power=i, coefficient=str(scale), charge=upper(value)))
    return total.upper(), dict(
        start_degree=n, order=order, extended_order=K, charges=charges
    )


def angular(modes, first, rank):
    need(rank == 20, "angular rank")
    with ctx.workprec(2560):
        return base_angular(modes, first, rank)
