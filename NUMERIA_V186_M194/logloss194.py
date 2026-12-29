"""Arb audit of the isolated logarithmic loss on the two original 165 witnesses."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import flint
from flint import arb, arb_mat, ctx

BITS = 384
SHIFT = 176
H, N = 256, 1088
COUNTS = (160, 320, 384)
SOURCES = (
    "8dc5b9946bba6a180d606ecddfc464f283edcfedfcb685f7526e41ce408e1fd6",
    "06ccf5b8ca6bb3ce38420ad9c5e333d4bae3dafb382ff17f89c3ac6a7787f7b5",
)


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def witness(root, p):
    raw = (root / f"165-{p}.json").read_bytes()
    require(sha256(raw).hexdigest() == SOURCES[p], "original negative certificate")
    data = json.loads(raw)
    cert = data["certificate"]
    v = list(map(int, cert["vector"]))
    idx = (16, 18)[p]
    require(
        data["parity"] == p
        and data["head"]["width"] == "33/20"
        and data["cut"] == H
        and data["bands"][0] == N
        and data["log_columns"] == COUNTS[0]
        and cert["status"] == "negative_minorant"
        and cert["index"] == idx
        and len(v) == N
        and not any(v[:idx])
        and v[idx] == 2**384,
        "witness geometry",
    )
    lo, hi = (
        arb((int(m), e))
        for m, e in (cert["rayleigh"]["lo"], cert["rayleigh"]["hi"])
    )
    require(lo <= hi < 0, "minorant sign")
    return v, idx, lo.union(hi)


def metric(width, p, u):
    """Compute S[u], F*Su and F*SF. Only store the largest test square."""
    from geometry194 import b, ball
    from variational import arch_log_pair

    k = max(COUNTS)
    a = ball(width)
    correction = b.higher.correction(a, p, H, N, 6)
    D = arb_mat(k, k)
    h = [arb(0) for _ in range(k)]
    cost = arb(0)
    log2pi = (2 * arb.pi()).log()
    modes = [2 * j + p for j in range(H, N)]
    roots = [arb(2 * m + 1).sqrt() for m in modes]
    for i, m in enumerate(modes):
        for j in range(i + 1):
            if i == j:
                y = arch_log_pair(width, m, m) + b.certify.b(a, m).log() / 2 + log2pi
            else:
                n = modes[j]
                y = roots[i] * roots[j] / ((m - n) * (m + n + 1))
            if i - j <= 6:
                y -= correction[i - j][j]
            if i < k:
                D[i, j] = D[j, i] = y
                if i != j:
                    h[i] += y * u[j]
            if j < k:
                h[j] += y * u[i]
            cost += y * u[i] * u[j] * (1 if i == j else 2)
    return cost, D, h


def dot(x, y):
    return (x.transpose() * y)[0, 0]


def projection(D, h, t, floor):
    """Bound h*D^-1 h from a point proposal and a certified metric floor."""
    product = D * t
    residual = h - product
    lower_trial = 2 * dot(h, t) - dot(t, product)
    debit = (dot(residual, residual) / floor).upper()
    require(debit.is_finite() and debit >= 0, "residual charge")
    return lower_trial.union(lower_trial + debit), debit


def sector(root, p, width):
    from geometry194 import b, direct
    from assembly import box
    from certify import lower, upper

    v, idx, rayleigh = witness(root, p)
    norm = arb(sum(x * x for x in v)).sqrt()
    u = [arb(x) / norm for x in v[H:]]
    cost, D, h = metric(width, p, u)
    floor = arb((1, -SHIFT))
    # This residual certifies the largest metric and hence every leading prefix.
    gram = direct.gram_test(D, floor, reserve=floor)
    require(gram["status"] == "positive", "log test metric")
    previous = cost
    records = []
    for k in COUNTS:
        A = b.block(D, 0, 0, k, k)
        z = arb_mat(k, 1, h[:k])
        # No inverse or numerical accuracy assumption on the proposal.
        t = A.mid().solve(z.mid(), algorithm="approx").mid()
        gain, debit = projection(A, z, t, floor)
        loss = cost - gain
        require(0 < loss < previous and loss.rad() < loss * arb((1, -96)), "log loss")
        if k == COUNTS[0]:
            original = loss
        # r is the original integer tail divided by 2**scale. Evaluate its
        # Schur complement both directly and by a change of trial coordinates.
        scale = max(abs(x).bit_length() for x in v[H + k :])
        require(scale > 0, "empty tail column")
        beta = norm * arb((1, -scale))
        head = arb_mat(k, 1, u[:k])
        part = A * head
        cross = (z - part) * beta
        diagonal = beta**2 * (cost - 2 * dot(head, z) + dot(head, part))
        q, charge = projection(A, cross, ((t - head) * beta).mid(), floor)
        schur = diagonal - q
        require(
            0 < schur < diagonal
            and schur.overlaps(beta**2 * loss)
            and schur.rad() < schur * arb((1, -96)),
            "compressed Schur",
        )
        records.append(
            dict(
                k=k,
                projected=box(gain),
                residual_debit=upper(debit),
                isolated_loss=box(loss),
                gain_over_160=box(original - loss if k != COUNTS[0] else arb(0)),
                compressed=dict(
                    first=H + k,
                    stop=N,
                    denominator_bits=scale,
                    diagonal=box(diagonal),
                    residual_debit=upper(charge),
                    schur=box(schur),
                    isolated_loss=box(arb(0)),
                ),
            )
        )
        previous = loss
    # At d=o=0 the discarded S[u-Ft] is at least the original isolated loss,
    # whatever the trial map actually used. Only the initial k=160 applies.
    polynomial = rayleigh + original
    require(polynomial > 0, "polynomial lower bound")
    return dict(
        parity=p,
        source_sha256=SOURCES[p],
        index=idx,
        metric=dict(
            size=max(COUNTS),
            floor=lower(floor),
            gram_error=gram["gram_error"],
            factor_digest=gram["factor_digest"],
        ),
        log_energy=box(cost),
        tests=records,
        original_minorant=box(rayleigh),
        physical_polynomial_lower=lower(polynomial),
    )


def audit(root):
    """Read the original 165-0/1 records in root with the M194 replay imports."""
    from geometry194 import WIDTHS, setup

    require(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    with setup("165"), ctx.workprec(BITS):
        width = WIDTHS["165"]
        return dict(
            bits=BITS,
            width=str(width),
            cut=H,
            stop=N,
            isolated_log_only=True,
            coupled_gain_certified=False,
            sectors=[sector(Path(root), p, width) for p in (0, 1)],
        )


if __name__ == "__main__":
    import os
    import tempfile
    from replay194 import inputs

    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as folder:
        sys.path[:0] = inputs(Path(folder))["PYTHONPATH"].split(os.pathsep)
        print(json.dumps(audit(here), indent=2, sort_keys=True))
