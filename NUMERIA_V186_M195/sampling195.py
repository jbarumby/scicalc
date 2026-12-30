"""Exact Fourier polynomial and directed constants for SAMPLING_REFINEMENT."""

from fractions import Fraction as Q
from math import factorial as fac
from flint import arb, ctx
from certify import ball, need
from assembly import box


def multiply(a, b):
    c = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def audit():
    p = [233659261, 736028722, 2562208275, 595537316, 7089465020]
    need(min(p) > 0, "Gaussian sign")
    q = multiply([1, -1], p)
    coeff = [
        sum(
            q[j] * (-4) ** m * fac(2 * j) / (22**j * fac(j - m) * fac(2 * m))
            for j in range(m, 6)
        )
        for m in range(6)
    ]
    factored = [128 * 11423, 128 * 11005]
    for root in (2, 2, Q(29, 4), Q(29, 4)):
        factored = multiply(factored, [-root, 1])
    need(factored == coeff, "Fourier polynomial")
    with ctx.workprec(512):
        a = Q(11, 2)
        H = (arb.pi() / ball(a)).sqrt() * ball(coeff[0])
        c0 = ball(q[0]) / H
        c1 = (
            sum(
                ball(u * fac(j) / a ** (j + 1))
                * (
                    1
                    - (-ball(a)).exp() * ball(sum(a**k / fac(k) for k in range(j + 1)))
                )
                for j, u in enumerate(q)
            )
            / H
        )
        nu = (3 - c0 - c1) / 2
        beta = 1 / nu
        need(
            c0 > 1
            and c1 > 0
            and (arb(9) / 2 - 9 * c0 / 4 - c1) / 2 > nu
            and 1 / (c0 + 4 * c1 / 9) > arb("0.87") > nu
            and arb("0.83874020") < nu < arb("0.83874021")
            and arb("1.1922643017850255") < beta < arb("1.1922643017850256"),
            "uniform density margins",
        )
        return dict(
            conditional_on_RH=True,
            polynomial=p,
            transform=list(map(str, coeff)),
            c0=box(c0),
            c1=box(c1),
            nu=box(nu),
            threshold=box(beta),
        )
