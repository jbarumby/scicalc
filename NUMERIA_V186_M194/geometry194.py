"""Fresh widths and moving physical cut. Inherited modules are scoped to a single calculation."""

from fractions import Fraction as Q
from contextlib import contextmanager
from flint import arb, ctx
import head, window, certify, fast_rows, spatial, direct, bridge as b, recovery as m
from certify import need, ball
import cap27, improved, primitive194

WIDTHS = {"162": Q(81, 50), "165": Q(33, 20)}
# exact head, band start, translation tests, log tests, head bits, last panel
PARAMS = {
    "162": (224, 864, 1024, 144, 2816, 275),
    "165": (256, 1088, 1088, 160, 3136, 309),
}


# Alternatives at the same physical half-width. Only the trial space changes.
VARIANTS = {"lift": (1088, 320, 4096), "wide": (1536, 384, 5120)}


def active(width):
    with ctx.workprec(512):
        length = 2 * ball(width)
        need(
            width in WIDTHS.values() and arb(25).log() < length < arb(29).log(),
            "support",
        )
        terms = window.BASE_TERMS + ((25, 5),)
        if arb(27).log() < length:
            terms += ((27, 3),)
        else:
            need(length < arb(27).log(), "27 threshold unresolved")
        need(terms == cap27.support(width), "prime powers")
        return terms


@contextmanager
def setup(tag, variant=None):
    width = WIDTHS[tag]
    terms = active(width)
    h, n, r, k, bits, end = PARAMS[tag]
    projection = 4096
    if variant is not None:
        need(tag == "165" and variant in VARIANTS, "invalid trial space")
        r, k, projection = VARIANTS[variant]
    cuts = (n, 3000, 6000)
    changes = [
        (window, dict(WIDTHS=WIDTHS, H=h, terms=active)),
        (direct, dict(H=h)),
        (
            m,
            dict(
                digamma=primitive194.primitive_bound,
                H=h,
                J=h,
                S=n,
                R=r,
                LIFT=k,
                STOP=h + r,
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
                ENDS=(100, 170, 206, 230, *range(231, end + 1)),
                HEAD_BITS=bits,
                CONTACT=1536,
                PROJECTION_BITS=projection,
            ),
        ),
        *[
            (mod, dict(ACTIVE_TERMS=terms))
            for mod in (certify, fast_rows, spatial, head)
        ],
    ]
    undo = []
    try:
        for mod, changeset in changes:
            for key, value in changeset.items():
                undo.append((mod, key, getattr(mod, key)))
                setattr(mod, key, value)
        with m.configured():
            b.domain(width, 0)
            yield
    finally:
        for mod, key, val in reversed(undo):
            setattr(mod, key, val)
