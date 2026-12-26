"""M104R2 second Woodbury stage over the distant band [FAR, STOP).

Lineage: M31 -> M45 -> M53 -> M96R -> M104R (all sources pinned by SHA-256).
The first stage treats [J, FAR) with the exact signed rows and the box
Woodbury, and bounds the whole distant band [FAR, inf) by the Young split
(1+y)G_A + (1+1/y)G_L over the global floor f/2.  The second stage restores
the exact treatment one level deeper, with the complete matrix identity:

  T(u, w, v) >= ||Z_b*u + Z_1*w + Z_2*v||^2/c
              + <u, D u> + <w, D_1 w> + <v, D_2 v>
   (u near [J,FAR), w far band [FAR,STOP), v far rest [STOP,inf))

Cauchy-Schwarz absorption of Z_2 into the far-rest floor (same algebra as
M53 section 3, with L -> L_2 and f -> f_2):

  (1/c)||X+z||^2 >= ||X||^2/tau2 - (f_2/2)||v||^2,  X = Z_b*u + Z_1*w
  tau2 = c + 2 L_2/f_2,   Z_2^*Z_2 <= L_2 I  (exterior remainder [STOP,inf))

  =>  T >= [D (+) D_1 (+) (f_2/2)I] + (Z_b (+) Z_1)(Z_b (+) Z_1)^*/tau2

Block-diagonal Loewner step (rigorous: T >= S (+) R with both blocks lower
bounds implies C^*T^-1C <= C_near^* S^-1 C_near + C_rest^* R^-1 C_rest):

  C^*T^-1 C <= (1+nu) [ Gb_joint + (2/f_2)((1+y) G_A2 + (1+1/y) G_L2) ]
             + (1+1/nu) (eps+rho)^2/d I,

  Gb_joint = D + D_1 - (X_n + X_1)^* (tau2 I + B_n + B_1)^-1 (X_n + X_1).

THE JOINT SUBTRACTION IS THE MATHEMATICAL HEART OF THIS REVISION.  With the
block-diagonal weighting D (+) D_1 the Woodbury middle matrix is

  tau2 I + Y^* (D (+) D_1)^-1 Y = tau2 I + B_n + B_1      (r x r)

-- the cross Grams Z_b^*D^-1 Z_1 vanish IDENTICALLY (block-diagonal
weighting), and the coupling enters only through the sums X_n + X_1 and
B_n + B_1.  A scalar check: d_1=d_2=z_1=z_2=tau2=1, v_1=1, v_2=0 gives the
true coupling 2/3, the joint form 1 - 1/(1+2) = 2/3 (exact) and the NAIVE
two-independent-stages form 1/2 -- which UNDERESTIMATES the coupling and is
therefore NOT a valid majorant.  The first draft of this stage used that
naive form; it is refuted and replaced by the joint form above.

  V_1 is the EXACT cross row block on [FAR, STOP): the S37 section 3
logarithmic identity sqrt((2n+1)(2m+1))/((n-m)(n+m+1)) minus the
translation row -- the same authenticated formula the first stage uses on
[J, FAR).  D_1 is the order-4 tail floor band on [FAR, STOP) (M45 section 1
lemma restricted to paths with both endpoints inside the band; the bonds
reaching outside are dropped whole, which is conservative).  Z_1 is the box
family on [FAR, STOP); G_A2 is the Parseval translation Gram on [STOP, inf)
(total spatial Gram minus all rows up to STOP); G_L2 is the S41 angular
majorant from degree 2*STOP+p.

Positivity of the denominators:  D and D_1 are inverted by the banded LDL^*
whose pivots are proven strictly positive interval balls (need(d > 0) inside
weighted_band_lean);  tau2 I + B_n + B_1 is positive because B_n, B_1 are
Gram matrices (PSD) and tau2 > 0, and the production code proves it by
directed block factorization before any solve (same check as M53 "positive
Woodbury denominator").

Double-counting audit (each quantity enters exactly once):
  * box remainder on [STOP, inf): only in L_2 inside tau2;
  * box columns on [J, FAR): only in the near Gram (Z_b -> B_n, X_n);
  * box columns on [FAR, STOP): only in the far Gram (Z_1 -> B_1, X_1);
  * the single tau2 enters ONCE, on the JOINT denominator B_n + B_1 --
    never separately on B_n and B_1 (that would double-count the
    absorption of the same far-rest remainder);
  * far translation Gram: A = A_1 + A_2;  A_1 is inside the exact rows V_1,
    A_2 inside the Parseval residual;
  * log coupling: exact on [J, STOP) (rows V and V_1), majorized only on
    [STOP, inf) (G_L2);
  * the first-stage tau, L, A and G_L are REPLACED, never added: no
    correction already counted in the first stage is reused here.
"""

from flint import arb, arb_mat

from certify import need
from localize96 import weighted_band_lean


def translation_rows_range(width, modes, p, start, stop):
    """The pinned M31 certify.translation_rows restricted to the row block
    [start, stop).  Bit-identical arithmetic to the pinned function on the
    overlapping rows: same primitives (same degree 2*(stop-1)+p+order+1),
    same recurrence, same product, same scale and same accumulation order;
    only the stored row range shrinks, which cuts the dominant M*X cost by
    start/stop.  Verified by an exact ball-identity unit test against the
    pinned function (mid and rad) at small stop."""
    from certify import ACTIVE_TERMS, ball, polys, primitives

    a = ball(width)
    h = len(modes)
    n_rows = stop - start
    z = arb_mat(n_rows, h)
    order = modes[-1]
    roots = [arb(2 * m + 1).sqrt() for m in modes]
    for q, r in ACTIVE_TERMS:
        y = arb(q).log() / a
        coeff = list(polys(-y, order))
        row = primitives(width, q, 2 * (stop - 1) + p + order + 1)
        M = arb_mat(n_rows, order + 1)
        for j in range(order + 1):
            for i in range(n_rows):
                M[i, j] = row[2 * (start + i) + p]
            if j < order:
                row = [row[1]] + [
                    ((n + 1) * row[n + 1] + n * row[n - 1]) / (2 * n + 1)
                    for n in range(1, len(row) - 1)
                ]
        X = arb_mat(
            order + 1,
            h,
            [coeff[m][i] * roots[j] for i in range(order + 1) for j, m in enumerate(modes)],
        )
        product = M * X
        mass = arb(r).log() / arb(q).sqrt()
        for i in range(n_rows):
            scale = mass * arb(4 * (start + i) + 2 * p + 1).sqrt()
            for j in range(h):
                z[i, j] += scale * product[i, j]
    return z


def log_rows(rows_block, p, start, modes):
    """Exact cross rows (S37 sec. 3 log identity minus translations) for the
    mode-index block [start, start + rows_block.nrows()).  Same authenticated
    formula as the M31/M53 near-band assembly, applied verbatim."""
    h = rows_block.ncols()
    out = arb_mat(rows_block.nrows(), h)
    roots = [arb(2 * m + 1).sqrt() for m in modes]
    for i in range(rows_block.nrows()):
        n = 2 * (start + i) + p
        s = arb(2 * n + 1).sqrt()
        for j, m in enumerate(modes):
            out[i, j] = s * roots[j] / ((n - m) * (n + m + 1)) - rows_block[i, j]
    return out


def _primitives(x, last):
    """Copy of M53 localize.primitives (pinned arithmetic; local copy so the
    box row count can grow without touching the pinned module)."""
    x = x.min(arb(1)).max(arb(-1))
    row = [arb(1), x.mid()]
    err = x.rad()
    for k in range(1, last + 1):
        z = ((2 * k + 1) * x * row[k] - k * row[k - 1]) / (k + 1)
        err += z.rad()
        row.append(z.mid())
    rad = ((last + 2) ** 2 * err).upper()
    need(rad < arb((1, -880)), "accuracy of recurrence")
    return [1 - x] + [
        (row[k - 1] - row[k + 1] + arb(0, 2 * rad)) / (2 * k + 1) for k in range(1, last + 1)
    ]


def columns_range(a, p, c, qs, m=3, den=1000, start=0, stop=None):
    """The M53 localize.columns box columns for the row block [start, stop)
    (stop defaults to certify.FAR, reproducing the pinned function exactly).

    Identical checks (support, separation against the translations of the 13
    powers) and identical cell construction; each stored row value depends
    only on its own degree, so rows [start, stop) built here are
    ball-identical (same mid and rad) to the corresponding slice of the
    full [0, stop) build -- verified by the smoke test."""
    from certify import ACTIVE_TERMS, FAR as _FAR

    if stop is None:
        stop = _FAR
    width = arb(1) / den
    shifts = [(arb(0), c)] + [
        (sign * arb(q).log(), -arb(r).log() / arb(q).sqrt())
        for q, r in ACTIVE_TERMS
        for sign in [-1, 1]
    ]
    centers = [abs(arb(q).log() - a) for q in qs]
    need(all(m * width < x < a - m * width for x in centers), "support")
    centers = centers + [-x for x in centers]
    for i, x in enumerate(centers):
        for j, y in enumerate(centers):
            for k, (s, _) in enumerate(shifts):
                if i != j or k:
                    need(abs(x - y + s) > 2 * m * width, "separation")
    size = 2 * m * len(qs)
    deg = range(p, 2 * stop + p, 2)
    scale = [(a * (2 * n + 1) / width).sqrt() for n in deg]
    rows = stop - start
    Z = arb_mat(rows, size)
    for i, x in enumerate(centers[: len(qs)]):

        def endpoint(t):
            values = [arb(0)] * stop
            for s, w in shifts:
                y = t + s
                if y > a:
                    continue
                if y < -a:
                    if not p:
                        values[0] += 2 * w
                    continue
                row = _primitives(y / a, deg[-1])
                values = [v + w * row[n] for v, n in zip(values, deg, strict=True)]
            return values

        left = endpoint(x - m * width)
        for l in range(2 * m):
            right = endpoint(x + (l + 1 - m) * width)
            for k in range(start, stop):
                Z[k - start, i * 2 * m + l] = scale[k] * (left[k] - right[k])
            left = right
    return Z


def gram_blocks(V, Zb, U):
    """Joint Gram of [V | Zb] under the U^{-1} weighting, split into the raw
    Woodbury pieces (no penalty): returns (D, X, B, pivot) with
    D = V^*W^-1V (h x h), X = Zb^*W^-1V (r x h), B = Zb^*W^-1Zb (r x r).
    The pivots are proven strictly positive inside weighted_band_lean."""
    Gram, pivot = weighted_band_lean(V, Zb, U)
    h, r = V.ncols(), Zb.ncols()

    def sub(i, j, k, l):
        return arb_mat(k, l, [Gram[i + s, j + t] for s in range(k) for t in range(l)])

    return sub(0, 0, h, h), sub(h, 0, r, h), sub(h, h, r, r), pivot


def joint_head_block(D, Xn, Bn, D1, X1, B1, tau2):
    """The corrected second-stage head block (h x h):

        Gb_joint = D + D_1 - (X_n + X_1)^* (tau2 I + B_n + B_1)^-1 (X_n + X_1).

    The single tau2 enters ONCE on the JOINT denominator; the positivity of
    tau2 I + B_n + B_1 is proven here by directed block factorization
    before the solve (B_n, B_1 are Gram blocks, hence PSD)."""
    from certify import blocks_positive

    h = D.nrows()
    r = Bn.nrows()
    Dtot = arb_mat(h, h, [D[i, j] + D1[i, j] for i in range(h) for j in range(h)])
    X = arb_mat(r, h, [Xn[i, j] + X1[i, j] for i in range(r) for j in range(h)])
    B = arb_mat(r, r, [Bn[i, j] + B1[i, j] for i in range(r) for j in range(r)])
    for i in range(r):
        B[i, i] += tau2
    need(blocks_positive(B, arb(0)) is not None, "positive joint Woodbury denominator")
    gg = Dtot - X.transpose() * B.solve(X)
    need(all(x.is_finite() for x in gg.entries()), "nonfinite joint head block")
    return gg, (Dtot, X, B)


def second_debit(gg, A2, L2, d, f2, eps, pole):
    """The complete second-stage debt with its component decomposition.

    G = (1+nu)(gg + (1+y)A2/(f2/2) + (1+1/y)L2/(f2/2))
      + (1+1/nu)(eps+pole)^2/d I.
    """
    NU, Y = arb((1, -32)), arb((1, -6))
    parts = dict(
        signed_rows=(1 + NU) * gg,
        far_rest_translation=(1 + NU) * (1 + Y) * A2 / (f2 / 2),
        far_rest_log=(1 + NU) * (1 + 1 / Y) * L2 / (f2 / 2),
    )
    err = (1 + 1 / NU) * (eps + pole) ** 2 / d
    G = parts["signed_rows"] + parts["far_rest_translation"] + parts["far_rest_log"]
    for j in range(G.ncols()):
        G[j, j] += err
    need(all(x.is_finite() for x in G.entries()), "nonfinite second-stage debit")
    return G, parts, err


def two_payment_tau(c, L1, L2, lam1, lam2):
    """The PROVEN additive two-payment absorption constant (the honest
    generalization of the M53 section 3 lemma):

        (1/c)||X + z_1 + z_2||^2 + lam_1||w||^2 + lam_2||v||^2
            >= ||X||^2 / (c + L_1/lam_1 + L_2/lam_2),

    valid for any lam_1, lam_2 > 0 with ||z_1||^2 <= L_1||w||^2 and
    ||z_2||^2 <= L_2||v||^2.  (A sum-of-inverses form 1/(c+L1/lam1) +
    1/(c+L2/lam2) is REFUTED: for X'=1, w'=v'=0.1, L_1=L_2=1, c=1,
    lam_1=lam_2=1 the left side is 0.66 < 1.)  The payments come from the
    annulus floors: lam_1 <= f_1 with the kept floor f_w = f_1 - lam_1,
    lam_2 <= f_2 with f_v = f_2 - lam_2."""
    need(lam1 > 0 and lam2 > 0, "positive absorption payments")
    return c + L1 / lam1 + L2 / lam2


def far_young_matrix(A_w, A2, Lw, L2ang, f_w, f_v):
    """The per-annulus far coupling majorant:

        (1+y)(A_w/f_w + A_2/f_v) + (1+1/y)(L_w/f_w + L_2ang/f_v),

    with f_w, f_v the KEPT annulus floors and L_w a majorant of the
    [FAR,STOP) log rows (L - L2ang if provably PSD, else the full L)."""
    Y = arb((1, -6))
    return (1 + Y) * (A_w / f_w + A2 / f_v) + (1 + 1 / Y) * (Lw / f_w + L2ang / f_v)


def second_debit2(gg, A_w, A2, Lw, L2ang, f_w, f_v, d, eps, pole):
    """The two-payment second-stage debt; component names match the first
    stage (signed_rows / far_translation / far_log / residue_and_pole)."""
    NU, Y = arb((1, -32)), arb((1, -6))
    far = far_young_matrix(A_w, A2, Lw, L2ang, f_w, f_v)
    parts = dict(
        signed_rows=(1 + NU) * gg,
        far_translation=(1 + NU) * (1 + Y) * (A_w / f_w + A2 / f_v),
        far_log=(1 + NU) * (1 + 1 / Y) * (Lw / f_w + L2ang / f_v),
    )
    err = (1 + 1 / NU) * (eps + pole) ** 2 / d
    G = parts["signed_rows"] + far
    for j in range(G.ncols()):
        G[j, j] += err
    need(all(x.is_finite() for x in G.entries()), "nonfinite second-stage debit")
    return G, parts, err
