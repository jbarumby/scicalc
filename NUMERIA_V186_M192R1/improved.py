"""S44 panels with independent Binet bound with separate evanescent intervals."""

from math import factorial

from flint import acb, arb
from certify import ball, need, upper
from NUMERIA_V186S31.certify import envelope
from binetaudit import expansion


def digamma(width, p, cut, order, ends):
    coeff, remainder = expansion(order)
    a = ball(width)
    n = 2 * cut + p
    need(ends and ends[0] > 1 and a * ends[-1] < n and p in (0, 1), "frequency range")
    # S44 Poisson estimate below 1.
    df = factorial(2 * n + 1) // (2**n * factorial(n))
    first = 2 * a * (2 * n + 1) / arb.pi() * (a**n / df) ** 2
    ratio = a**4 / ((2 * n + 1) * (2 * n + 3) ** 2 * (2 * n + 5))
    lo = (arb(1) / 4).digamma() + arb(2).log()
    hi = acb(arb(1) / 4, arb(1) / 2).digamma().real + arb(2).log()
    need(
        n >= 2 * order
        and ratio < arb(1) / 2
        and lo.abs_upper() < 10
        and hi.abs_upper() < 10,
        "small frequencies",
    )
    low = 2 * first * ball(sum(map(abs, coeff)) + 11) ** 2 / (2 * n - 4 * order + 1)
    total = low
    intervals = []
    start = 1
    # On [start,end] take the symbol bound at start and the trace bound
    # for [0,end]. Each summand bounds one disjoint frequency integral.
    for end in ends:
        need(end > start, "frequency partition")
        t = arb(end)
        _, _, _, factor, decay = envelope(width, t, p, cut=cut)
        mass = (-factor * (-decay * t).expm1()).upper()
        charge = mass * (ball(remainder) / arb(start) ** (2 * order + 2)) ** 2
        intervals.append(dict(start=start, end=end, squared=upper(charge)))
        total += charge
        start = end
    high = (ball(remainder) / arb(start) ** (2 * order + 2)) ** 2
    return (total + high).sqrt().upper(), dict(
        low=upper(low), panels=intervals, high=upper(high)
    )
