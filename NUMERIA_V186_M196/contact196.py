"""Two independent support checks and the inherited weighted Schur sweep."""

from fractions import Fraction as Q
from math import isqrt
from flint import arb, ctx
from certify import ball, need
from assembly import box
import cap27, window

WIDTHS = {"171": Q(171, 100), "172": Q(172, 100)}


def support(width):
    need(width in WIDTHS.values(), "M196 support range")
    out = []
    with ctx.workprec(512):
        length = 2 * ball(width)
        need(arb(29).log() < length < arb(32).log(), "M196 prime-power endpoints")
        for r in range(2, 32):
            if any(r % d == 0 for d in range(2, isqrt(r) + 1)):
                continue
            q = r
            while q < 32:
                gap = length - arb(q).log()
                need(gap > 0 or gap < 0, "undecided contact")
                if gap > 0:
                    out.append((q, r))
                q *= r
    return tuple(sorted(out))


def active(width):
    expected = window.BASE_TERMS + ((25, 5), (27, 3), (29, 29))
    if width == WIDTHS["172"]:
        expected += ((31, 31),)
    need(support(width) == expected, "arithmetic support")
    return expected


def cap(width):
    # cap27 supplies the integer sweep, not its old support guard.
    old = cap27.support
    try:
        cap27.support = support
        return cap27.cap(width, active(width))
    finally:
        cap27.support = old


def probes(width):
    with ctx.workprec(768):
        a = ball(width)
        out = []
        for q, r in [(29, 29), (31, 31), (32, 2)]:
            d = arb(q).log()
            w = arb(r).log() / arb(q).sqrt()
            gap = 2 * a - d
            need(gap > 0 or gap < 0, "probe support")
            l = gap / a if gap > 0 else arb(0)
            y = d / a
            out.append(
                dict(
                    q=q,
                    base=r,
                    threshold=box(d / 2),
                    gap=box(gap),
                    weight=box(w),
                    even=box(-w * l),
                    odd=box(w * l * (3 * y * y - l * l) / 4),
                )
            )
        return out
