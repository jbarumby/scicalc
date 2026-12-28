"""Physical head at a rational half-width. Indexing is per parity."""

from contextlib import contextmanager
from fractions import Fraction as Q
from flint import arb, ctx
from certify import need, ball, moments, components, spatial_gram
import certify
import fast_rows
import spatial
import recovery as m
import bridge as b
import head
import widthcap

H = 193
BEFORE = Q(8, 5)
AFTER = Q(161, 100)
ORIGINAL = Q(
    "1.567747107964574845403376415905098059221190157420217870999317688741496622992424149099200547"
)
WIDTHS = {"S37": ORIGINAL, "pre25": BEFORE, "post25": AFTER}
BASE_TERMS = (
    (2, 2),
    (3, 3),
    (4, 2),
    (5, 5),
    (7, 7),
    (8, 2),
    (9, 3),
    (11, 11),
    (13, 13),
    (16, 2),
    (17, 17),
    (19, 19),
    (23, 23),
)


def terms(width):
    with ctx.workprec(512):
        a = ball(width)
        need(arb(23).log() < 2 * a < arb(27).log(), "outside the calibrated support")
        if 2 * a < arb(25).log():
            return BASE_TERMS
        need(2 * a > arb(25).log(), "unresolved contact at 25")
        return BASE_TERMS + ((25, 5),)


def assemble(width, p):
    ctx.prec = b.HEAD_BITS
    need(p in (0, 1) and width in WIDTHS.values(), "head domain")
    powers = terms(width)
    modes = list(range(p, 2 * H + p, 2))
    a = ball(width)
    shifts = [(arb(q).log() / a, arb(r).log() / arb(q).sqrt()) for q, r in powers]
    common, info = moments(width, 2 * modes[-1], reflected=True)
    arch, ar, poles = components(width, modes, p, shifts, common)
    matrix = arch - ar + poles
    print(
        "physical head",
        width,
        p,
        max(x.rad() for x in matrix.entries()).str(8),
        flush=True,
    )
    total, quad = spatial_gram(shifts, modes)
    need(quad["pieces"] == 2 * len(powers) + 1, "contact partition")
    print("contact Gram", width, p, quad, flush=True)
    params = dict(p=p, bits=b.HEAD_BITS, width=str(width), moments=info, quad=quad)
    return params, (matrix, ar, total)


@contextmanager
def geometry(tag):
    """All patched parameters are restored even if an arithmetic check fails."""
    width = WIDTHS[tag]
    active = terms(width)
    need(active == widthcap.support(width), "prime support")
    split, count, logs, last = (
        (600, 864, 96, 242) if tag == "S37" else (768, 1024, 128, 239)
    )
    cuts = (split, 3000, 6000)
    stop = H + count
    changes = [
        (m, dict(S=split, R=count, LIFT=logs, STOP=stop, CUTS=cuts)),
        (b, dict(SPLIT=split, CUTS=cuts, ENDS=(100, 170, 206, 230, last))),
        *[
            (mod, dict(ACTIVE_TERMS=active))
            for mod in (certify, fast_rows, spatial, head)
        ],
    ]
    backup = []
    try:
        for mod, attrs in changes:
            for key, value in attrs.items():
                backup.append((mod, key, getattr(mod, key)))
                setattr(mod, key, value)
        with m.configured():
            b.domain(width, 0)
            yield
    finally:
        for mod, key, value in reversed(backup):
            setattr(mod, key, value)
