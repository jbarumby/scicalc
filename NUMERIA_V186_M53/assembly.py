import json
from fractions import Fraction as F
from flint import arb
from certify import (
    J,
    FAR,
    SOURCE,
    need,
    authenticate,
    inputs,
    HYBRID_SOURCE,
    ACTIVE_TERMS,
    replay_cap,
    inverse_power_entries,
    ball,
    moments,
    components,
    spatial_gram,
    translation_rows,
    directional,
    subset,
    digamma_residue,
    pole_cross,
    pole_debit,
    prefix,
    lower,
    upper,
)
from cap import improve

H = 80


def endpoint(pair):
    m, e = pair
    return arb((int(m), int(e)))


def box(x):
    need(x.is_finite(), "infinite value")
    return dict(lo=lower(x)["dyadic"], hi=upper(x)["dyadic"], display=x.str(16))


def quadratic(v, M):
    return (v.transpose() * prefix(M, v.nrows()) * v)[0, 0] / (v.transpose() * v)[0, 0]


def assemble(p):
    need(p in (0, 1), "parity")
    authenticate(SOURCE)
    width, _ = inputs(SOURCE / "NUMERIA_V186S32/sources/v97-prepared.zip")
    hybrid = json.loads((SOURCE / HYBRID_SOURCE).read_bytes())
    need(F(hybrid["width_exact"]) == width, "width")
    exact_cap, checks = replay_cap(width, hybrid["spatial_schur"])
    need([q for q, _ in ACTIVE_TERMS] == checks["prime_powers"], "prime support")
    need(not inverse_power_entries(width, p, H, 20, cut=J), "nonzero mixed inverse power")
    a = ball(width)
    modes = list(range(p, p + 2 * H, 2))
    shifts = [(arb(q).log() / a, arb(r).log() / arb(q).sqrt()) for q, r in ACTIVE_TERMS]
    common, info = moments(width, 2 * modes[-1], reflected=True)
    arch, ar, poles = components(width, modes, p, shifts, common)
    head = arch - ar + poles
    G, quad = spatial_gram(shifts, modes)
    rows = translation_rows(width, modes, p, FAR)
    need(
        all(ar[i, j].overlaps(rows[i, j]) for i in range(H) for j in range(H)),
        "translation mismatch",
    )
    print("translation overlap", p, H * H, flush=True)
    A = G - rows.transpose() * rows
    L = directional(modes, 2 * FAR + p, 20)
    V = subset(rows, J, FAR)
    roots = [arb(2 * m + 1).sqrt() for m in modes]
    for i in range(J, FAR):
        n = 2 * i + p
        s = arb(2 * n + 1).sqrt()
        for j, m in enumerate(modes):
            V[i - J, j] = s * roots[j] / ((n - m) * (n + m + 1)) - V[i - J, j]
    eps = digamma_residue(width, p, J, 20)
    pole = pole_cross(width, J)
    tailpole = pole_debit(width, J, p)
    newcap, recipe = improve(width, hybrid["spatial_schur"]["weights"])
    need(0 < newcap < exact_cap, "better spatial bound required")
    print("cap", p, recipe["cap"], flush=True)
    return width, head, V, A, L, eps, pole, tailpole, newcap, recipe, quad, info
