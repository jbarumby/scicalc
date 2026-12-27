"""Low Legendre tests and a signed sixth-order bound with a moving tail."""

from contextlib import contextmanager
from fractions import Fraction
from typing import NamedTuple

import certify
import extended
import head
import higher
from flint import arb, arb_mat, ctx
from assembly import box
from certify import ball, need, lower, upper, prefix, subset, blocks_positive
from fast_rows import translation_rows
from hybrid import signed_gram, signed_rows
from NUMERIA_V186S44.inverse_power import normalized_entry
from remainder import digamma
from refine import safe_midpoint
from spatial import projection, spatial_gram

H, BASE, SPLIT, STOP, FAR = 192, 192, 600, 1024, 6000
HEAD_BITS, PROJECTION_BITS, CONTACT, WORK = 2432, 3584, 1152, 768
ENDS = (100, 170, 206, 230, 242)
ORDER = 20
RESERVE_BITS = 16
CUTS = (SPLIT, 3000, FAR)


@contextmanager
def configured():
    before = (
        head.H,
        head.BITS,
        certify.J,
        higher.J,
        ctx.prec,
    )
    try:
        head.H, head.BITS = H, HEAD_BITS
        certify.J = higher.J = BASE
        yield
    finally:
        (
            head.H,
            head.BITS,
            certify.J,
            higher.J,
            ctx.prec,
        ) = before


def domain(width, p):
    need(
        certify.J == higher.J == BASE,
        "inactive tail parameters",
    )
    need(p in (0, 1) and H <= BASE < SPLIT < STOP < FAR, "basis")
    need(
        CUTS[0] == SPLIT
        and CUTS[-1] == FAR
        and all(y - x > 6 for x, y in zip(CUTS, CUTS[1:])),
        "partition",
    )
    n = 2 * BASE + p
    need(1 < ENDS[0] and ball(width) * ENDS[-1] < n, "evanescent region")
    need(2 * ORDER <= n and BASE + ORDER <= SPLIT, "inverse power range")


def correct_boundary(V, width, p):
    entries = certify.inverse_power_entries(width, p, H, ORDER, cut=BASE)
    expected = {
        (2 * (BASE + i) + p, 2 * (H - 1 - l) + p)
        for i in range(ORDER)
        for l in range(ORDER - i)
    }
    need(set(entries) == expected, "mixed powers support")
    for (n, m), coefficient in entries.items():
        V[n // 2 - BASE, m // 2] += normalized_entry(n, m, coefficient)
    return len(entries)


def block(M, i, j, r, s):
    return arb_mat(r, s, [M[t, u] for t in range(i, i + r) for u in range(j, j + s)])


def agree(A, B):
    need(
        A.nrows() == B.nrows()
        and A.ncols() == B.ncols()
        and all(x.overlaps(y) for x, y in zip(A.entries(), B.entries(), strict=True)),
        "independent assembly",
    )


def columns(p, width, a, c, total):
    # Z=(cI-A)U, with U the modes BASE,...,STOP-1. Above FAR, Z=-AU.
    r = STOP - BASE
    with ctx.workprec(PROJECTION_BITS):
        shifts = [
            (arb(q).log() / a, arb(s).log() / arb(q).sqrt())
            for q, s in certify.ACTIVE_TERMS
        ]
        full, info = spatial_gram(shifts, list(range(p, 2 * STOP + p, 2)), WORK)
        agree(prefix(full, H), total)
        G = block(full, BASE, BASE, r, r)
        T = block(full, BASE, 0, r, H)
        del full
        P = projection(width, p, BASE, STOP, FAR, WORK)
    print("projected", p, r, flush=True)
    # P contains the translation rows before adding the identity.
    E = G
    for i in range(0, FAR, 400):
        part = subset(P, i, min(i + 400, FAR))
        E -= part.transpose() * part
    return P, E, T, info


class Data(NamedTuple):
    joint: arb_mat
    C: arb_mat
    A: arb_mat
    E: arb_mat
    K: arb_mat
    L: arb_mat
    f: arb
    Vlow: arb_mat
    Zlow: arb_mat
    Wlow: arb_mat
    ledger: list
    meta: dict


def reserve():
    return arb((1, -RESERVE_BITS))


def low_block(a, p, c, tp):
    # This block may have a negative diagonal before recovery. No inversion here.
    shift = (2 * arb.pi()).log() + c + tp + certify.b(a, 2 * BASE + p).sqrt() / 3
    U = higher.correction(a, p, BASE, SPLIT, 6)
    n = SPLIT - BASE
    W = arb_mat(n, n)
    for i in range(n):
        for k in range(min(7, n - i)):
            W[i, i + k] = W[i + k, i] = U[k][i]
        b = certify.b(a, 2 * (BASE + i) + p)
        W[i, i] += -b.log() / 2 - 2 * b - shift - 2 * reserve()
    return W


def collect(params, matrices):
    p = params["p"]
    width = Fraction(params["width"])
    ctx.prec = WORK
    domain(width, p)
    with ctx.workprec(PROJECTION_BITS):
        a, c = ball(width), ball(Fraction(params["cap"]["cap"]))
        tp = certify.pole_debit(width, BASE, p)
    modes = list(range(p, 2 * H + p, 2))
    r = STOP - BASE
    P, E, T, info = columns(p, width, a, c, matrices[2])
    with ctx.workprec(CONTACT):
        rows = translation_rows(width, modes, p, FAR)
    agree(prefix(rows, H), matrices[1])
    agree(subset(rows, BASE, STOP), block(P, 0, 0, H, r).transpose())
    A = matrices[2] - rows.transpose() * rows
    K = P.transpose() * rows - T
    need(A.trace() > 0 and E.trace() > 0, "residual Grams")
    print("Parseval", p, E.trace().str(8), flush=True)
    Z = -P
    del P
    for i in range(r):
        Z[BASE + i, i] += c
    C = subset(Z, BASE, STOP)
    joint = arb_mat(H + r, H + r)
    ledger = []
    for lo, hi in zip(CUTS, CUTS[1:]):
        raw, V = signed_gram(subset(rows, lo, hi), lo, p, modes)
        floor, U = higher.tail6(a, p, c, tp, lo, hi)
        floor -= 2 * reserve()
        need(floor > 0, "high band floor")
        U[0] = [x - 2 * reserve() for x in U[0]]
        gram, pivot = extended.weighted_band(V, U, Z, lo)
        joint += gram
        ledger.append(
            dict(
                lo=lo,
                hi=hi,
                floor=lower(floor),
                pivot=lower(pivot),
                raw_trace=box(raw.trace()),
                signed_trace=box((V.transpose() * V).trace()),
            )
        )
        print("band", p, lo, hi, flush=True)
        del V, gram, U
    Zlow = subset(Z, BASE, SPLIT)
    del Z
    Vlow = signed_rows(subset(rows, BASE, SPLIT), BASE, p, modes)
    info["boundary_entries"] = correct_boundary(Vlow, width, p)
    del rows
    Wlow = low_block(a, p, c, tp)
    f = certify.band(a, p, c, tp, FAR, FAR + 1, False)[0] - 2 * reserve()
    L = certify.directional(modes, 2 * FAR + p, ORDER)
    return Data(joint, C, A, E, K, L, f, Vlow, Zlow, Wlow, ledger, info)


def stack(A, B, C):
    """Symmetric completion of [[A,B^*],[B,C]]."""
    h, n = A.nrows(), C.nrows()
    need(
        B.nrows() == n and B.ncols() == h and h == A.ncols() and n == C.ncols(),
        "block shape",
    )
    M = arb_mat(h + n, h + n)
    for i in range(h):
        for j in range(h):
            M[i, j] = A[i, j]
    for i in range(n):
        for j in range(h):
            M[h + i, j] = M[j, h + i] = B[i, j]
        for j in range(n):
            M[h + i, h + j] = C[i, j]
    return M


def condense(head_matrix, data, y, err):
    """Eliminate high bands and optimize the R test, retaining low coordinates."""
    joint, C, A, E, K, L, f, V, Z, W, _, _ = data
    h, r, n = head_matrix.nrows(), C.nrows(), W.nrows()
    need(
        f > 0 and y > 0 and err >= 0 and joint.nrows() == joint.ncols() == h + r,
        "debit shape",
    )
    D = prefix(joint, h)
    X = block(joint, h, 0, r, h)
    B = block(joint, h, h, r, r)
    alpha = (1 + y) / f
    penalty = C + alpha * E
    M = B + penalty
    # Supremum over test coefficients includes the signed low part.
    need(blocks_positive(penalty, arb(0)) is not None, "nonpositive penalty")
    need(blocks_positive(M, arb(0)) is not None, "nonpositive test metric")
    Y = arb_mat(r, h + n)
    for i in range(r):
        for j in range(h):
            Y[i, j] = X[i, j] - alpha * K[i, j]
        for j in range(n):
            Y[i, h + j] = -Z[j, i]
    R = Y.transpose() * M.solve(Y)
    need(all(v.is_finite() for v in R.entries()), "nonfinite recovery")
    head_part = head_matrix - D - alpha * A - ((1 + 1 / y) / f) * L
    for i in range(h):
        head_part[i, i] -= err
    return stack(head_part, V, W) + R, box(penalty.trace())


def reduce_tail(params, matrices, data):
    p = params["p"]
    width = Fraction(params["width"])
    ctx.prec = WORK
    domain(width, p)
    eps, panels = digamma(width, p, BASE, ORDER, ENDS)
    pole = certify.pole_cross(width, BASE)
    err = (eps + pole) ** 2 / reserve()
    reduced, trace = condense(matrices[0], data, arb(1) / 64, err)
    stats = dict(
        ledger=data.ledger,
        spatial=data.meta,
        exterior=lower(data.f),
        reserve=lower(reserve()),
        error=upper(err),
        digamma=upper(eps),
        frequencies=panels,
        pole=upper(pole),
        residual_translation=box(data.A.trace()),
        residual_tests=box(data.E.trace()),
        residual_mixed_squared=box((data.K.transpose() * data.K).trace()),
        penalty_trace=trace,
    )
    return reduced, stats


def restrict(M, h, j):
    need(0 < h <= H and BASE <= j <= SPLIT, "scope")
    idx = list(range(h)) + list(range(H + j - BASE, H + SPLIT - BASE))
    return arb_mat(len(idx), len(idx), [M[t, u] for t in idx for u in idx])


def test(M, h, j, bits):
    with ctx.workprec(3072):
        safe, err = safe_midpoint(restrict(M, h, j))
        delta = arb((1, -bits))
        need(0 < delta <= reserve(), "physical shift")
        witness = blocks_positive(safe, delta)
        if witness is None:
            return None
        return dict(
            h=h,
            J=j,
            gap=j - h,
            status="pass",
            physical=lower(delta),
            blocks=witness,
            radius=upper(err),
        )


def obstruction(M):
    """A dyadic test vector for the unshifted, unrestricted minorant."""
    with ctx.workprec(1536):
        need(BASE == H and M.nrows() == M.ncols() == SPLIT, "diagnostic scope")
        A = restrict(M, H, H + 1)
        rhs = arb_mat(SPLIT - 1, 1, [-M[i, H].mid() for i in range(SPLIT) if i != H])
        coords = A.mid().solve(rhs).entries()
        coords.insert(H, arb(1))
        need(all(z.is_finite() for z in coords), "diagnostic solve")
        ints = [int((z.mid() * arb((1, 256))).floor().unique_fmpz()) for z in coords]
        # No inverse accuracy is assumed. Test the exact direction against
        # the original interval matrix, without any positivity shift.
        v = arb_mat(SPLIT, 1, ints)
        ratio = (v.transpose() * M * v)[0, 0] / (v.transpose() * v)[0, 0]
        need(ratio < 0, "no certified negative direction")
        return dict(
            h=H,
            J=H,
            status="negative_minorant",
            rayleigh=box(ratio),
            integer_direction=[str(z) for z in ints],
        )
