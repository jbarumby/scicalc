"""Scope all inherited parameters for a single physical M196 sector."""

from contextlib import contextmanager
from fractions import Fraction as Q
from flint import arb, ctx
import head, window, certify, fast_rows, spatial, direct, bridge as b, recovery as m
import improved, primitive194
from certify import need, ball, lower, upper
from assembly import box
from contact196 import WIDTHS, active

# Re-establish the first-band margin of the last successful M195 assembly.
SPLIT = {"171": 1728, "172": 1856}
H = 256
# The old evanescence panel 302 is invalid. It is used only in a comparator.
END = {"171": 299, "172": 297}
PROFILES = dict.fromkeys(("base", "balanced"), (2048, 512, 6656))


@contextmanager
def setup(tag, profile="base"):
    need(profile in PROFILES and tag in WIDTHS, "unknown profile or width")
    width = WIDTHS[tag]
    terms = active(width)
    n = SPLIT[tag]
    r, k, bits = PROFILES[profile]
    cuts = (n, 3000, 6000)
    changes = [
        (window, dict(WIDTHS=WIDTHS, H=H, terms=active)),
        (direct, dict(H=H)),
        (
            m,
            dict(
                digamma=primitive194.primitive_bound,
                H=H,
                J=H,
                S=n,
                R=r,
                LIFT=k,
                STOP=H + r,
                CUTS=cuts,
            ),
        ),
        (certify, dict(directional=primitive194.angular)),
        (
            b,
            dict(
                digamma=improved.digamma,
                SPLIT=n,
                CUTS=cuts,
                ENDS=(100, 170, 206, 230, *range(231, END[tag] + 1)),
                HEAD_BITS=3136,
                CONTACT=1536,
                PROJECTION_BITS=bits,
            ),
        ),
        *[
            (mod, dict(ACTIVE_TERMS=terms))
            for mod in (certify, fast_rows, spatial, head)
        ],
    ]
    undo = []
    try:
        for mod, values in changes:
            for key, value in values.items():
                undo.append((mod, key, getattr(mod, key)))
                setattr(mod, key, value)
        with m.configured():
            b.domain(width, 0)
            yield
    finally:
        for mod, key, value in reversed(undo):
            setattr(mod, key, value)


def band_check(tag, p, cap):
    with ctx.workprec(768):
        width = WIDTHS[tag]
        a = ball(width)
        eps, _ = primitive194.primitive_bound(width, p, H, 20, None)
        common = (
            (2 * arb.pi()).log()
            + ball(Q(cap))
            + b.certify.pole_debit(width, H, p)
            + 2 * b.reserve()
            + m.loss(a, p, eps)
        )

        def d(j):
            return -certify.b(a, 2 * j + p).log() / 2 - common

        i = SPLIT[tag]
        need(d(1472) < 0 and d(i - 64) < ball(Q(3, 25)) < d(i), "first high band")
        need(
            END[tag] * width < 2 * H < (END[tag] + 1) * width <= 302 * width,
            "evanescence",
        )
        return dict(
            initial=box(d(1472)),
            previous=box(d(i - 64)),
            selected=box(d(i)),
            target="3/25",
            initial_cut=1472,
            initial_panel=302,
            panel_end=END[tag],
        )
