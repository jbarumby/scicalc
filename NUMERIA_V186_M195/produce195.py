"""Arb producer for one physical M195 sector. No reference output is read."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import flint
from flint import arb, arb_mat, ctx
import contact195, head, window, recovery as m, bridge as b, direct, powers
from geometry195 import H, WIDTHS, setup, band_check, END
from binetaudit import check_boundary, expansion
from certify import need, upper, lower, ball
from assembly import box
from variational import quad, dot, residual
from compute194 import write

BASE = "f5a53e0bf40bbab05e08a3296c5ba2500b86f52c"
FLAGS = (
    "S30_bridge",
    "full_1050",
    "L2_certified",
    "L3_certified",
    "RH_certified",
    "arbitrary_windows_certified",
)
Y = Q(1, 128)
RESERVE = 49


def assemble(tag, p):
    width = WIDTHS[tag]
    params, raw = window.assemble(width, p)
    _, params["cap"] = contact195.cap(width)
    return params, [head.canonical(A) for A in raw]


def reduced(head_matrix, data):
    """M193 fixed-map functional. Retain the proposed coefficients for diagnostics."""
    k, r, n = m.LIFT, m.R, m.S
    z = H + k
    y = ball(Y)
    need(data.f > 0 and data.joint.ncols() == data.joint.nrows() == z + r, "joint cost")
    G = arb_mat(data.joint)
    alpha = (1 + y) / data.f
    beta = (1 + 1 / y) / data.f
    for i in range(z):
        for j in range(z):
            G[i, j] += beta * data.L[i, j]
    for i in range(H):
        G[i, i] += data.err
        for j in range(H):
            G[i, j] += alpha * data.A[i, j]
    for i in range(k):
        for j in range(k):
            G[H + i, H + j] += data.log[i, j]
    for i in range(r):
        for j in range(r):
            G[z + i, z + j] += data.C[i, j] + alpha * data.E[i, j]
        for j in range(H):
            term = alpha * data.K[i, j]
            G[z + i, j] -= term
            G[j, z + i] -= term
    low = m.vcat_columns(data.log, data.Z)
    # Only trial points. No interval matrix is replaced by this solve in the proof.
    metric = arb_mat(k + r, k + r)
    source = arb_mat(k + r, n)
    for i in range(k + r):
        for j in range(k + r):
            metric[i, j] = G[H + i, H + j].mid()
        for j in range(H):
            source[i, j] = -G[H + i, j].mid()
        for j in range(H, n):
            source[i, j] = low[j - H, i].mid()
    B = metric.solve(source, algorithm="approx").mid()
    del metric, source
    trial = dict(rows=k + r, columns=n, digest=direct.matrix_hash(B))
    print("dyadic trial", k + r, n, flush=True)
    D = arb_mat(z + r, n)
    for i in range(H):
        D[i, i] = 1
    for i in range(k + r):
        for j in range(n):
            D[H + i, j] = B[i, j]
    U = low * B
    del low
    GD = G * D
    del G
    cost = D.transpose() * GD
    del D, GD
    N = b.stack(head_matrix, data.V, data.W) - cost
    del cost
    for i in range(n - H):
        for j in range(n):
            N[H + i, j] += U[i, j]
            N[j, H + i] += U[i, j]
    return N, trial, B


def factor(M, p, s):
    """A failed shifted pivot is not a negative sign. Retry with less shift."""
    tries = []
    for bits, prec in (
        (484 - 12 * p, 1536),
        (536 - 12 * p, 1792),
        (584 - 12 * p, 2048),
    ):
        with ctx.workprec(prec):
            delta = arb((1, -bits))
            try:
                cert = direct.gram_test(M, delta, reserve=s)
                tries.append(dict(bits=bits, precision=prec, status=cert["status"]))
                return cert, tries, delta
            except (ArithmeticError, ZeroDivisionError) as exc:
                tries.append(
                    dict(
                        bits=bits,
                        precision=prec,
                        status="factorization_inconclusive",
                        reason=str(exc),
                    )
                )
    raise ArithmeticError(tries)


def schur(M, i, ell):
    """Isolate i after restricting to [i,n). The complement has floor ell."""
    size = M.nrows() - i - 1
    need(size > 0 and ell > 0, "complement")
    A = b.block(M, i + 1, i + 1, size, size)
    g = b.block(M, i + 1, i, size, 1)
    c = M[i, i]
    with ctx.workprec(1024):
        x = A.mid().solve(g.mid(), algorithm="approx").mid()
    lo, hi, rec = residual(A, g, c, x, ell)
    if not (lo > 0 or hi < 0):
        with ctx.workprec(2048):
            x = A.mid().solve(g.mid(), algorithm="approx").mid()
            lo, hi, rec = residual(A, g, c, x, ell)
    need(lo > 0 or hi < 0, "Schur residual inconclusive")
    return dict(
        index=i,
        complement_size=size,
        ell=lower(ell),
        diagonal=box(c),
        trial_digest=direct.matrix_hash(x),
        **rec
    )


def diagnostic(head_matrix, data, B, M, p, width, cert):
    """Terms evaluated at the same physical coefficients and fixed trial map."""
    v = arb_mat(m.S, 1, list(map(int, cert["vector"])))
    x = b.block(v, 0, 0, H, 1)
    u = b.block(v, H, 0, m.S - H, 1)
    tw = B * v
    t = b.block(tw, 0, 0, m.LIFT, 1)
    w = b.block(tw, m.LIFT, 0, m.R, 1)
    xt = arb_mat(H + m.LIFT, 1, x.entries() + t.entries())
    xtw = arb_mat(H + m.LIFT + m.R, 1, x.entries() + tw.entries())
    norm = dot(v, v)
    y = ball(Y)
    old, new = arb((1, -30)), arb((1, -RESERVE))
    W, _ = powers.recovery(width, p, H, m.S)
    inc = data.err * (old / new - 1)
    L = quad(data.L, xt)
    Z = quad(data.A, x) - 2 * dot(w, data.K * x) + quad(data.E, w)
    costs = dict(
        head=quad(head_matrix, x),
        mixed=2 * dot(u, data.V * x),
        low=quad(data.W, u),
        log_linear=2 * dot(u, data.log * t),
        translation_linear=2 * dot(u, data.Z * w),
        high_bands=-quad(data.joint, xtw),
        log_metric=-quad(b.block(data.log, 0, 0, m.LIFT, m.LIFT), t),
        translation_metric=-quad(data.C, w),
        exterior_translation=-(1 + y) * Z / data.f,
        exterior_log=-(1 + 1 / y) * L / data.f,
        mixed_debit=-data.err * dot(x, x),
        power_recovery=quad(W, u),
        reserve_return=2 * (old - new) * dot(u, u),
        mixed_increment=-inc * dot(x, x),
    )
    q = quad(M, v) / norm
    rebuilt = sum(costs.values(), arb(0)) / norm
    need(q < 0 and rebuilt.overlaps(q), "signed cost reconstruction")
    candidates = [
        (j, (arb((1, j)) * Z + arb((1, -j)) * L) / data.f / norm) for j in range(-18, 5)
    ]
    j, best = min(candidates, key=lambda pair: pair[1].mid())
    return dict(
        components={k: box(w / norm) for k, w in costs.items()},
        sum=box(rebuilt),
        deficit=box(-q),
        index=cert["index"],
        degree=2 * cert["index"] + p,
        young_exponent=j,
        young_gain_fixed_test=box(candidates[11][1] - best),
        physical_negative_inferred=False,
    )


def produce(tag, p, profile, params, mats):
    width = WIDTHS[tag]
    need(
        params["p"] == p
        and Q(params["width"]) == width
        and params["bits"] == b.HEAD_BITS,
        "head",
    )
    bands = band_check(tag, p, params["cap"]["cap"])
    data = m.collect(params, mats)
    stats = data.stats
    active = contact195.active(width)
    need(stats["spatial"]["signed_shifts"] == 2 * len(active), "shift count")
    boundary = check_boundary(width, p, H, H, expansion(20)[0])
    need(
        boundary["count"] == stats["spatial"]["boundary_entries"] == 210,
        "inverse power correction",
    )
    print("assembled", tag, p, flush=True)
    N, trial, B = reduced(mats[0], data)
    with ctx.workprec(1536):
        M, change = powers.refine(
            N, width, p, H, stats, {"status": "unevaluated"}, exponent=RESERVE
        )
        del N
        s = arb((1, -RESERVE))
        cert, attempts, delta = factor(M, p, s)
        i = cert.get("index", 0)
        print("Gram", tag, p, cert["status"], i, flush=True)
        extra = {}
        status = "certified_positive"
        if cert["status"] == "negative_minorant":
            status = "negative_direction_of_minorant"
            extra["diagnostic"] = diagnostic(mats[0], data, B, M, p, width, cert)
        del B, data
        if status != "certified_positive":
            n = m.S - i - 1
            complement = direct.gram_test(
                b.block(M, i + 1, i + 1, n, n), delta, reserve=s
            )
            need(complement["status"] == "positive", "principal complement")
            extra["restriction"] = dict(start=i + 1, certificate=complement)
        sigma = schur(M, i, delta)
        need(
            (int(sigma["sigma_lower"]["dyadic"][0]) > 0)
            == (status == "certified_positive"),
            "Schur sign",
        )
    return dict(
        stage="M195",
        base_commit=BASE,
        tag=tag,
        profile=profile,
        parity=p,
        head=params,
        active=[list(t) for t in active],
        probes=contact195.probes(width),
        cut=H,
        bands=list(m.CUTS),
        band_check=bands,
        translations=m.R,
        log_columns=m.LIFT,
        young=str(Y),
        order=6,
        order_binet=20,
        angular_rank=20,
        bits=[b.HEAD_BITS, b.PROJECTION_BITS, b.CONTACT, b.WORK, 2560, 1536],
        reference_panel_end=END[tag],
        boundary=boundary,
        accounting=stats,
        proposal=trial,
        refinement=change,
        certificate=cert,
        status=status,
        attempts=attempts,
        schur=sigma,
        **extra,
        **dict.fromkeys(FLAGS, False)
    )


if __name__ == "__main__":
    need(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    tag, parity, profile, dest = sys.argv[1:]
    p = int(parity)
    with setup(tag, profile):
        write(produce(tag, p, profile, *assemble(tag, p)), Path(dest))
