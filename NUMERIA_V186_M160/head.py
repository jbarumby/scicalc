"""Physical S37 head and total translation Gram, independent of tail geometry."""

import json
from fractions import Fraction
from flint import arb, arb_mat, ctx
import assembly as base
from certify import J, need, ball, inputs, SOURCE, HYBRID_SOURCE, ACTIVE_TERMS
from cap import improve

H = 160
BITS = 1920
CELLS = 131072


def assemble(p):
    ctx.prec = BITS
    need(p in (0, 1) and J == 600, "parameters")
    base.authenticate(SOURCE)
    width, _ = inputs(SOURCE / "NUMERIA_V186S32/sources/v97-prepared.zip")
    hybrid = json.loads((SOURCE / HYBRID_SOURCE).read_bytes())
    need(Fraction(hybrid["width_exact"]) == width, "width")
    cap0, checks = base.replay_cap(width, hybrid["spatial_schur"])
    need([q for q, _ in ACTIVE_TERMS] == checks["prime_powers"], "prime support")
    modes = list(range(p, 2 * H + p, 2))
    need(
        modes[-1] + 40 < 2 * J
        and not base.inverse_power_entries(width, p, H, 20, cut=J),
        "mixed inverse powers",
    )
    a = ball(width)
    shifts = [(arb(q).log() / a, arb(r).log() / arb(q).sqrt()) for q, r in ACTIVE_TERMS]
    common, info = base.moments(width, 2 * modes[-1], reflected=True)
    arch, ar, poles = base.components(width, modes, p, shifts, common)
    head = arch - ar + poles
    print("head", p, max(x.rad() for x in head.entries()).str(8), flush=True)
    total, quad = base.spatial_gram(shifts, modes)
    print("total", p, max(x.rad() for x in total.entries()).str(8), flush=True)
    cap, recipe = improve(width, hybrid["spatial_schur"]["weights"], CELLS)
    need(0 < cap < cap0, "cap")
    print("cap", p, cap, flush=True)
    return dict(
        p=p, bits=BITS, width=str(width), cap=recipe, moments=info, quad=quad
    ), (head, ar, total)


def canonical(A):
    """Use outward dyadic round-trip for the assembly checkpoint."""
    values = []
    for x in A.entries():
        b = arb(tuple(map(int, x.mid().man_exp())), tuple(map(int, x.rad().man_exp())))
        need(b.contains(x), "narrowed checkpoint")
        values.append(b)
    return arb_mat(A.nrows(), A.ncols(), values)
