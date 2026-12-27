"""Sixth-order baseline with extra tests on the positive logarithmic remainder."""

from contextlib import contextmanager
from fractions import Fraction
from typing import NamedTuple
from flint import arb, arb_mat, ctx

import bridge as b
from certify import ball, need, subset, prefix, upper, lower, blocks_positive
from assembly import box
from binetaudit import expansion
from improved import digamma
from variational import log_residual, direction, quad, dot

H = 193
J = 193
STOP = 1057
R = STOP - J
LIFT = 96
RESERVE_BITS = 30
F = b.FAR
S = b.SPLIT
CUTS = (600, 3000, 6000)


@contextmanager
def configured():
    prev = b.H, b.BASE, b.STOP, b.RESERVE_BITS
    try:
        b.H, b.BASE, b.STOP, b.RESERVE_BITS = H, J, STOP, RESERVE_BITS
        with b.configured():
            yield
    finally:
        b.H, b.BASE, b.STOP, b.RESERVE_BITS = prev


def loss(a, p, eps):
    """Uniform loss on Q_J by the norms of iterated primitives."""
    coeff, _ = expansion(b.ORDER)
    prod = arb(1)
    debit = eps
    for i, value in enumerate(coeff):
        prod *= b.certify.b(a, 2 * J + p - i)
        if value < 0:
            debit += ball(-value) * prod
    return debit.upper()


def vcat_columns(A, B):
    n, r, s = A.nrows(), A.ncols(), B.ncols()
    need(B.nrows() == n, "columns")
    M = arb_mat(n, r + s)
    for i in range(n):
        for j in range(r):
            M[i, j] = A[i, j]
        for j in range(s):
            M[i, r + j] = B[i, j]
    return M


def shifted_low(a, p, common):
    W = arb_mat(S - J, S - J)
    correction = b.higher.correction(a, p, J, S, 6)
    for i in range(S - J):
        for k in range(min(7, S - J - i)):
            W[i, i + k] = W[i + k, i] = correction[k][i]
        W[i, i] += -b.certify.b(a, 2 * (J + i) + p).log() / 2 - common
    return W


class Payload(NamedTuple):
    joint: arb_mat
    C: arb_mat
    A: arb_mat
    E: arb_mat
    K: arb_mat
    L: arb_mat
    V: arb_mat
    Z: arb_mat
    W: arb_mat
    log: arb_mat
    f: arb
    err: arb
    stats: dict


def collect(params, mats):
    p = params["p"]
    width = Fraction(params["width"])
    ctx.prec = b.WORK
    need(
        b.H == b.BASE == H == J
        and b.STOP == STOP
        and b.CUTS == CUTS
        and J + LIFT < S
        and b.RESERVE_BITS == RESERVE_BITS,
        "R1 parameters",
    )
    b.domain(width, p)
    with ctx.workprec(b.PROJECTION_BITS):
        a, c = ball(width), ball(Fraction(params["cap"]["cap"]))
        tp = b.certify.pole_debit(width, J, p)
    modes = list(range(p, 2 * H + p, 2))
    lifts = list(range(2 * J + p, 2 * (J + LIFT) + p, 2))
    P, E, T, info = b.columns(p, width, a, c, mats[2])
    with ctx.workprec(b.CONTACT):
        rows = b.translation_rows(width, modes, p, F)
    b.agree(prefix(rows, H), mats[1])
    b.agree(subset(rows, J, STOP), b.block(P, 0, 0, H, R).transpose())
    A = mats[2] - rows.transpose() * rows
    K = P.transpose() * rows - T
    need(A.trace() > 0 and E.trace() > 0, "Parseval")
    Z = -P
    del P
    for i in range(R):
        Z[J + i, i] += c
    C = subset(Z, J, STOP)
    print("exterior residual", p, E.trace().str(8), flush=True)
    eps, panels = digamma(width, p, J, b.ORDER, b.ENDS)
    legacy_eps, _ = b.digamma(width, p, J, b.ORDER, b.ENDS)
    need(0 < eps < legacy_eps, "Binet improvement")
    rho = b.certify.pole_cross(width, J)
    tail_loss = loss(a, p, eps)
    common = (2 * arb.pi()).log() + c + tp + 2 * b.reserve() + tail_loss

    def floor(j):
        return (-b.certify.b(a, 2 * j + p).log() / 2 - common).lower()

    f = floor(F)
    err = (eps + rho) ** 2 / b.reserve()
    ledger = []
    size = H + LIFT + R
    joint = arb_mat(size, size)
    for lo, hi in zip(CUTS, CUTS[1:]):
        raw, V = b.signed_gram(subset(rows, lo, hi), lo, p, modes)
        extra = b.signed_rows(arb_mat(hi - lo, LIFT), lo, p, lifts)
        full = vcat_columns(V, extra)
        U = b.higher.correction(a, p, lo, hi, 6)
        U[0] = [
            x - b.certify.b(a, 2 * (lo + i) + p).log() / 2 - common
            for i, x in enumerate(U[0])
        ]
        need(f > floor(lo) > 0, "floor")
        gram, pivot = b.extended.weighted_band(full, U, Z, lo)
        joint += gram
        ledger.append(
            dict(
                lo=lo,
                hi=hi,
                floor=lower(floor(lo)),
                pivot=lower(pivot),
                signed_trace=box((V.transpose() * V).trace()),
                raw_trace=box(raw.trace()),
            )
        )
        print("signed band", p, lo, hi, flush=True)
        del raw, V, extra, full, gram, U
    Zlow = subset(Z, J, S)
    del Z
    Vlow = b.signed_rows(subset(rows, J, S), J, p, modes)
    info["boundary_entries"] = b.correct_boundary(Vlow, width, p)
    del rows
    W = shifted_low(a, p, common)
    log = log_residual(width, p, J, S, LIFT)
    L = b.certify.directional(modes + lifts, 2 * F + p, b.ORDER)
    stats = dict(
        ledger=ledger,
        spatial=info,
        residual_translation=box(A.trace()),
        residual_tests=box(E.trace()),
        residual_mixed_squared=box((K.transpose() * K).trace()),
        frequencies=panels,
        legacy_eps=upper(legacy_eps),
        eps=upper(eps),
        rho=upper(rho),
        tail_loss=upper(tail_loss),
        tail_pole=upper(tp),
        reserve=lower(b.reserve()),
        error=upper(err),
        exterior_floor=lower(f),
    )
    return Payload(joint, C, A, E, K, L, Vlow, Zlow, W, log, f, err, stats)


def effective(data, y, nlog, ntrans):
    """Trial coordinate order is log first, translations last."""
    need(y > 0 and 0 <= nlog <= LIFT and 1 <= ntrans <= R, "trial parameters")
    alpha = (1 + y) / data.f
    beta = (1 + 1 / y) / data.f
    ids = list(range(H, H + nlog)) + list(range(H + LIFT, H + LIFT + ntrans))
    r = len(ids)
    M = arb_mat(r, r, [data.joint[i, j] for i in ids for j in ids])
    X = arb_mat(r, H, [data.joint[i, j] for i in ids for j in range(H)])
    Z = arb_mat(S - J, r)
    for i in range(nlog):
        for j in range(nlog):
            M[i, j] += data.log[i, j] + beta * data.L[H + i, H + j]
        for j in range(H):
            X[i, j] += beta * data.L[H + i, j]
        for j in range(S - J):
            Z[j, i] = data.log[j, i]
    for i in range(ntrans):
        for j in range(ntrans):
            M[i + nlog, j + nlog] += data.C[i, j] + alpha * data.E[i, j]
        for j in range(H):
            X[i + nlog, j] -= alpha * data.K[i, j]
        for j in range(S - J):
            Z[j, i + nlog] = data.Z[j, i]
    Y = vcat_columns(X, -Z.transpose())
    high = prefix(data.joint, H)
    debits = dict(
        high_inverse=high,
        exterior_translation=alpha * data.A,
        exterior_log=beta * prefix(data.L, H),
    )
    err = arb_mat(H, H)
    for i in range(H):
        err[i, i] = data.err
    debits["errors"] = err
    return M, Y, debits


def optimize(head, data, y, nlog, ntrans):
    ctx.prec = b.WORK
    M, Y, debits = effective(data, y, nlog, ntrans)
    pivots = blocks_positive(M, arb(0))
    need(pivots is not None, "trial metric")
    G = Y.transpose() * M.solve(Y)
    need(all(x.is_finite() for x in G.entries()), "recovery")
    B = head
    for charge in debits.values():
        B = B - charge
    N = b.stack(B, data.V, data.W) + G
    return N, debits, pivots


def optimum_on_direction(head, data, v, y, nlog, ntrans):
    """Quadratic of the minorant at v. A full metric check covers its principal blocks."""
    M, Y, debits = effective(data, y, nlog, ntrans)
    w = -M.solve(Y * v)
    x = subset(v, 0, H)
    u = subset(v, H, S)
    direct = quad(head, x) + 2 * dot(u, data.V * x) + quad(data.W, u)
    result = direct - sum((quad(t, x) for t in debits.values()), arb(0)) - dot(Y * v, w)
    return result, w


def scan(p, head, data):
    ctx.prec = b.WORK
    y = arb(1) / 64
    v = direction(p)
    x = subset(v, 0, H)
    scores = []
    prev = None
    for nlog, ntrans in [(0, 832), (LIFT, 832), (LIFT, R)]:
        value, w = optimum_on_direction(head, data, v, y, nlog, ntrans)
        print("fixed trial", p, nlog, ntrans, value.str(12), flush=True)
        scores.append(
            dict(
                translation=ntrans,
                log=nlog,
                y_power=-6,
                value=box(value),
                change=None if prev is None else box(value - prev),
            )
        )
        prev = value
    z = subset(w, LIFT, LIFT + R)
    t = arb_mat(H + LIFT, 1, x.entries() + subset(w, 0, LIFT).entries())
    arithmetic = quad(data.A, x) - 2 * dot(z, data.K * x) + quad(data.E, z)
    angular = quad(data.L, t)
    need(arithmetic > 0 and angular > 0, "Young terms")

    def cost(k):
        u = arb((1, k))
        return (u * arithmetic + angular / u) / data.f

    selected = min(range(-20, 11), key=lambda k: cost(k).upper())
    print("Young", p, selected, flush=True)
    return selected, dict(
        trials=scores,
        arithmetic=box(arithmetic),
        angular=box(angular),
        fixed_coefficient_gain=box(cost(-6) - cost(selected)),
        selected=selected,
    )
