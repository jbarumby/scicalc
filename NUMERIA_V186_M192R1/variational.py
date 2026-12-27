"""Directed scalar Schur bounds for coordinate 192 in the natural ordering."""

import json
from fractions import Fraction
from pathlib import Path

from flint import arb, arb_mat, ctx
import bridge as b
from certify import lower, upper, need, blocks_positive
from assembly import box
from refine import safe_midpoint
from NUMERIA_V186S37.physical_probes import arch_log_pair

OLD = Path(__file__).resolve().parent.parent / "NUMERIA_V186_M192"
Q = 192
SIZE = 600
SHIFT = (372, 360)


def old_record(p):
    return json.loads((OLD / f"sector-192-{p}.json").read_bytes())


def direction(p):
    nums = list(map(int, old_record(p)["obstruction"]["integer_direction"]))
    need(len(nums) == SIZE and nums[Q] == 2**256, "witness scale")
    return arb_mat(SIZE, 1, [arb((m, -256)) for m in nums])


def quad(M, v):
    return (v.transpose() * M * v)[0, 0]


def dot(x, y):
    return (x.transpose() * y)[0, 0]


def parts(M, index):
    size = M.nrows()
    need(0 <= index < size and size == M.ncols(), "Schur geometry")
    ids = [i for i in range(size) if i != index]
    return (
        arb_mat(size - 1, size - 1, [M[i, j] for i in ids for j in ids]),
        arb_mat(size - 1, 1, [M[i, index] for i in ids]),
        M[index, index],
    )


def certify_floor(A, ell):
    safe, error = safe_midpoint(A)
    pivots = blocks_positive(safe, ell)
    need(ell > 0 and pivots is not None, "unverified complementary floor")
    return dict(ell=lower(ell), radius=upper(error), blocks=pivots)


def residual(A, rhs, c, x, ell):
    """For an exact point x, q - ||b-Ax||^2/ell <= sigma <= q."""
    need(ell > 0 and all(a.is_exact() for a in x.entries()), "residual parameters")
    Ax = A * x
    r = rhs - Ax
    sq = sum((a.abs_upper() ** 2 for a in r.entries()), arb(0)).upper()
    loss = (sq / ell).upper()
    q = c - 2 * dot(rhs, x) + dot(x, Ax)
    lo = (q - loss).lower()
    hi = q.upper()
    need(lo.is_finite() and hi.is_finite() and hi >= lo, "invalid Schur enclosure")
    return (
        lo,
        hi,
        dict(
            trial=box(q),
            norm2_squared_upper=upper(sq),
            residual_debit_upper=upper(loss),
            sigma_lower=lower(lo),
            sigma_upper=upper(hi),
        ),
    )


def diagnose(M, p):
    need(M.nrows() == M.ncols() == SIZE, "minorant dimension")
    with ctx.workprec(3072):
        A, rhs, c = parts(M, Q)
        ell = arb((1, -SHIFT[p]))
        chol = certify_floor(A, ell)
    print("complementary pivots", p, len(chol["blocks"]), flush=True)
    with ctx.workprec(1536):
        v = direction(p)
        x = -arb_mat(SIZE - 1, 1, [v[i, 0] for i in range(SIZE) if i != Q])
        lo0, hi0, old = residual(A, rhs, c, x, ell)
        q0 = quad(M, v)
        need(q0.overlaps(c - 2 * dot(rhs, x) + quad(A, x)), "constrained direction")
        # Midpoint solves propose points only. The original balls check all errors.
        xp = A.mid().solve(rhs.mid()).mid()
        lo1, hi1, new = residual(A, rhs, c, xp, ell)
        lo = max(lo0, lo1)
        hi = min(hi0, hi1)
        need(hi >= lo, "inconsistent residual bounds")
        u = arb_mat(
            SIZE,
            1,
            [-xp[i, 0] for i in range(Q)]
            + [arb(1)]
            + [-xp[i, 0] for i in range(Q, SIZE - 1)],
        )
        q = quad(M, u)
        need(q.overlaps(c - 2 * dot(rhs, xp) + quad(A, xp)), "refined sign")
        status = (
            "positive"
            if lo > 0
            else ("negative_minorant" if hi < 0 else "inconclusive")
        )
        proof = dict(
            index=Q,
            degree=2 * Q + p,
            c=box(c),
            A=chol,
            historical_trial=old,
            refined_trial=new,
            sigma_lower=lower(lo),
            sigma_upper=upper(hi),
            sigma_display=(lo.union(hi)).str(24),
            status=status,
            inverse_quadratic=box(c - lo.union(hi)),
            rayleigh=box(q / dot(u, u)),
        )
        if lo > 0:
            norm = (
                dot(xp, xp).sqrt()
                + arb(tuple(map(int, new["norm2_squared_upper"]["dyadic"]))).sqrt()
                / ell
            ).upper()
            # ||x||^2 + |t|^2 <= 2 ||x + A^{-1} b t||^2 + (1+2 norm^2)|t|^2.
            floor = min(ell / 2, (lo / (1 + 2 * norm**2)).lower())
            proof["inverse_column_norm_upper"] = upper(norm)
            proof["reduced_floor"] = lower(floor)
            with ctx.workprec(3072):
                shift = min(ell / 16, floor / 2)
                proof["full_cholesky"] = certify_floor(M, shift)
                proof["physical_floor"] = lower(min(shift, b.reserve()))
        else:
            need(hi >= 0 or q < 0, "refined negative witness")
        print("Schur", p, proof["sigma_display"], flush=True)
        return proof, u


def breakdown(N, H, Wlow, Vlow, subtract, v):
    """Reconstruct the Woodbury recovery by subtracting the uncorrected matrix."""
    x = b.subset(v, 0, H.nrows())
    u = b.subset(v, H.nrows(), SIZE)
    summands = dict(
        head=quad(H, x),
        low_cross=2 * dot(u, Vlow * x),
        low_diagonal_and_sixth=quad(Wlow, u),
    )
    for name, term in subtract.items():
        summands[name] = -quad(term, x)
    val = quad(N, v)
    recovery = val - sum(summands.values(), arb(0))
    need(recovery > 0, "recovery sign")
    return dict(
        components={name: box(t) for name, t in summands.items()},
        recovery=box(recovery),
        total=box(val),
        norm_squared=box(dot(v, v)),
    )


def log_residual(width, p, start, stop, count):
    """Exact log matrix minus the sixth-order logarithmic minorant on low rows."""
    need(b.higher.J == start and 0 < count <= stop - start, "log geometry")
    a = b.ball(width)
    U = b.higher.correction(a, p, start, stop, 6)
    S = arb_mat(stop - start, count)
    for i in range(stop - start):
        n = 2 * (start + i) + p
        for j in range(count):
            m = 2 * (start + j) + p
            t = arch_log_pair(width, m, n)
            if i == j:
                t += b.certify.b(a, n).log() / 2 + (2 * arb.pi()).log()
            if abs(i - j) <= 6:
                t -= U[abs(i - j)][min(i, j)]
            S[i, j] = t
    return S


def historical(p, params, mats, data, N, stats):
    ref = old_record(p)
    need(ref["head"] == params and ref["accounting"] == stats, "historical accounting")
    diag, u = diagnose(N, p)
    need(diag["status"] == "negative_minorant", "M192 sign")
    with ctx.workprec(1536):
        v = direction(p)
        original = ref["obstruction"]["rayleigh"]
        ray = quad(N, v) / dot(v, v)
        need(
            ray.overlaps(
                arb(tuple(map(int, original["lo"]))).union(
                    arb(tuple(map(int, original["hi"])))
                )
            )
            and ray < 0,
            "historical witness",
        )
        y = arb(1) / 64
        err = arb(tuple(map(int, stats["error"]["dyadic"])))
        # Use the actual debit, rather than its serialized upper endpoint.
        width = Fraction(params["width"])
        with ctx.workprec(b.WORK):
            eps, _ = b.digamma(width, p, Q, 20, b.ENDS)
            pole = b.certify.pole_cross(width, Q)
            charge = (eps + pole) ** 2 / b.reserve()
        need(charge.upper() <= err, "historical error")
        loss = arb_mat(Q, Q)
        for j in range(Q):
            loss[j, j] = charge
        debits = dict(
            high_inverse=b.prefix(data.joint, Q),
            exterior_translation=(1 + y) * data.A / data.f,
            exterior_log=(1 + 1 / y) * data.L / data.f,
            errors=loss,
        )
        accounting = breakdown(N, mats[0], data.Wlow, data.Vlow, debits, v)
        z = b.subset(v, Q, SIZE)
        S = log_residual(width, p, Q, SIZE, SIZE - Q)
        review = dict(
            old_rayleigh=box(ray),
            old_direction=accounting,
            low_log_residual=box(quad(S, z)),
            first_mode_projection=box(
                2 * dot(z, b.block(S, 0, 0, SIZE - Q, 1)) - S[0, 0]
            ),
            returned_reserve_limit=box(b.reserve() * dot(z, z)),
        )
    return dict(head_max=Q, cut=Q, diagnosis=diag, analysis=review)


def replay_historical(p):
    with b.configured():
        params, raw = b.head.assemble(p)
        matrices = [b.head.canonical(m) for m in raw]
        del raw
        data = b.collect(params, matrices)
        N, stats = b.reduce_tail(params, matrices, data)
        return historical(p, params, matrices, data, N, stats)
