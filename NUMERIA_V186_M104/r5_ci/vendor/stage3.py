"""M104R3 third-stage mathematics: annular absorption, critical subspaces,
convex minorant envelopes.

Lineage: M31 -> M45 -> M53 -> M96R -> M104R -> M104R2 (all sources pinned by
SHA-256; the M104R2 production certificates are the archived regression
baseline of this revision).  Everything here EXTENDS the audited M104R2
identities; nothing already counted is counted twice.

Three new rigorous objects:

1. THE K-PAYMENT ABSORPTION LEMMA (stage3.k_payment_tau).  The audited
   two-payment lemma (stage2.two_payment_tau, K=2) generalizes verbatim to
   K annuli by induction, each induction step being EXACTLY the
   authenticated M53 section 3 lemma applied with the accumulated
   constant:  for any c > 0, payments lambda_i > 0 and remainder bounds
   ||z_i||^2 <= L_i ||w_i||^2,

       (1/c)||X + z_1 + ... + z_K||^2 + sum_i lambda_i ||w_i||^2
           >= ||X||^2 / (c + sum_i L_i / lambda_i).

   Proof sketch (full detail in PROOF.md): absorb z_K first,
       (1/c)||X' + z_K||^2 + lambda_K||w_K||^2 >= ||X'||^2/(c + L_K/lambda_K)
   with X' = X + z_1 + ... + z_{K-1} (M53 sec. 3 lemma, valid for every
   c > 0 -- its proof only uses c > 0 in the Cauchy-Schwarz weights), then
   recurse.  The constant accumulates additively and the order is
   irrelevant.  The scalar per-annulus repartition is replaced by a
   PER-ANNULUS repartition lambda_i = frac_i * f_i (dyadic fractions), with
   the kept floors f_w,i = f_i - lambda_i paying each annulus's own far
   Young exactly once.  A genuinely matrix-valued payment Lambda_i is
   investigated in PROOF.md section 5 and REJECTED for the far annuli: the
   lemma consumes the payment only through lambda_min(Λ_i) unless a
   matrix bound Z_i^*Z_i <= M_i on the ROW space is available, and the row
   Gram of the box remainder on an infinite band is not computable; the
   exact 64-dim box-space treatment (the joint Woodbury) is available,
   measured, and recorded, but the scalar per-annulus payments with
   subdivision dominate it (measured here and in M104R2).

2. THE CRITICAL-BASIS BLOCK CERTIFIER (stage3.critical_block_certificate).
   Given the deficit matrix H = head - G on a prefix and an authenticated
   exact dyadic basis Q (s rows, s <= 16) with a certified invertible
   congruence extension T = [Q; P] (P the coordinate selection of the
   complement), the congruence T^T H T = [[A, B], [B^T, C]] is decomposed
   and certified:
     * A = Q^T H Q strictly positive (interval Cholesky pivots, floor
       returned), or honestly reported indefinite;
     * A^{-1} by Newton interval refinement with the residual norm
       ||I - A X|| reported (the intervalar residual of the inverse);
     * the Schur complement S = C - B^T A^{-1} B certified positive by the
       pinned blocked factorization (blocks_positive);
     * the coupling norm ||B||_inf and the complement block floor recorded.
   H >= 0 on the prefix FOLLOWS (Schur: H >= 0 iff A > 0 and S >= 0 under
   the invertible congruence).  The decomposition IDENTIFIES and STRENGTHENS;
   when A is proven indefinite the result is recorded as an honest negative
   and no certificate is emitted.

3. THE CONVEX MINORANT ENVELOPE (stage3.envelope_debit).  Every
   construction theta of the M104R2/M104R3 family is a proven minorant of
   the same tail cross coupling:  T_cross <= G(theta).  For dyadic weights
   alpha_j >= 0, sum alpha_j = 1,
       G_env = sum_j alpha_j G(theta_j)
   is again a minorant:  G_env - T_cross = sum_j alpha_j (G(theta_j) -
   T_cross) >= 0 as a conic combination of proven-PSD matrices (Loewner
   order is convex).  NO entrywise maxima and NO mixing of unrelated
   matrix corrections are used; the components decompose linearly.  The
   envelope is tested matrix-wide by the same prefix trials.
"""

from flint import arb, arb_mat

from certify import need, blocks_positive
from NUMERIA_V186S43.block_schur import block as _block


# ---------------------------------------------------------------------------
# 1. K-payment absorption (the annular generalization of M53 sec. 3)
# ---------------------------------------------------------------------------

def k_payment_tau(c, pairs):
    """tau = c + sum_i L_i / lambda_i  (the PROVEN K-payment constant).

    pairs = [(L_1, lam_1), ..., (L_K, lam_K)] with L_i, lam_i > 0 interval
    balls.  Each step of the induction is the authenticated M53 section 3
    lemma with the accumulated constant; see the module docstring and
    PROOF.md section 2.  The K=1 case is the pinned lemma; K=2 is the
    audited stage2.two_payment_tau (this function reproduces it exactly
    for K=2, which the unit test checks)."""
    need(c > 0, "positive base constant")
    tau = arb(c)
    for i, (L, lam) in enumerate(pairs):
        need(L > 0 and lam > 0, "positive payment pair %d" % i)
        tau += L / lam
    return tau


def annular_far_young(pieces, y=arb((1, -6))):
    """The per-annulus far coupling majorant:

        sum_i [(1+y) A_i + (1+1/y) L_i^ang] / f_w,i
      + [(1+y) A_rest + (1+1/y) L_rest^ang] / f_v,

    with f_w,i = f_i - lambda_i the KEPT floors.  Each annulus floor pays
    its own coupling exactly once (no double counting; the audited
    two-annulus case is recovered with one annulus + rest)."""
    need(y > 0, "positive Young factor")
    total = None
    for rec in pieces:
        fw = rec["f_w"]
        need(fw > 0, "positive kept floor")
        mat = (1 + y) * rec["A"] / fw + (1 + 1 / y) * rec["L_ang"] / fw
        total = mat if total is None else total + mat
    return total


def annular_debit(gg, pieces, rest, d, eps, pole, y=arb((1, -6))):
    """The complete K-annulus second-stage debt:

        G = (1+nu) * gg + annular_far_young(pieces, y)
          + (1+1/nu) (eps+pole)^2 / d I,

    where gg is the near Woodbury head block at tau_eff, pieces are the
    [FAR, STOP) annuli records (A, L_ang, f_w each) and rest is the
    [STOP, inf) record.  Component names match the audited first/second
    stages: signed_rows / far_translation / far_log / residue_and_pole."""
    NU = arb((1, -32))
    far_t = None
    far_l = None
    for rec in pieces:
        fw = rec["f_w"]
        t = (1 + NU) * (1 + y) * rec["A"] / fw
        l = (1 + NU) * (1 + 1 / y) * rec["L_ang"] / fw
        far_t = t if far_t is None else far_t + t
        far_l = l if far_l is None else far_l + l
    fr = rest
    t = (1 + NU) * (1 + y) * fr["A"] / fr["f_w"]
    l = (1 + NU) * (1 + 1 / y) * fr["L_ang"] / fr["f_w"]
    far_t = t if far_t is None else far_t + t
    far_l = l if far_l is None else far_l + l
    parts = dict(signed_rows=(1 + NU) * gg, far_translation=far_t, far_log=far_l)
    err = (1 + 1 / NU) * (eps + pole) ** 2 / d
    G = parts["signed_rows"] + far_t + far_l
    for j in range(G.ncols()):
        G[j, j] += err
    need(all(x.is_finite() for x in G.entries()), "nonfinite annular debit")
    return G, parts, err


# ---------------------------------------------------------------------------
# 2. Interval inverse with residual control (for the block certifier)
# ---------------------------------------------------------------------------

def interval_inverse(A, refine=2):
    """Rigorous enclosure of the inverse of an interval matrix A (small s).

    Returns (X, rho) where X is an interval matrix that CONTAINS
    A_inst^{-1} for every instance A_inst in the interval family and rho
    is an interval upper bound of ||I - A_inst X0||_inf.

    Derivation (recorded for the certificate): with X0 = mid(A)^{-1} and
    the interval residual E = I - A X0 (which contains E_inst = I -
    A_inst X0 for every instance), each exact instance satisfies
        A_inst^{-1} = X0 (I - E_inst)^{-1} = X0 sum_{j>=0} E_inst^j,
    and since ||E_inst^j||_inf <= rho^j the series is enclosed entrywise by
        X = X0 + [-h, +h]^{s x s},   h = ||X0||_inf * rho / (1 - rho),
    valid whenever rho < 1.  Optional point-Newton steps
        X0 <- X0 (2I - A X0)
    shrink rho before the enclosure (each step keeps X0 a point matrix,
    so the enclosure argument is unchanged)."""
    s = A.nrows()
    I = _eye(s)
    mid = arb_mat(s, s, [A[i, j].mid() for i in range(s) for j in range(s)])
    X0 = mid.solve(I).mid()
    for _ in range(refine):
        X0 = (X0 * (2 * I - mid * X0)).mid()
    E = I - A * X0
    rho = _inf_norm(E)
    need(rho < 1, "interval inverse residual not below 1")
    # per-row enclosure radius: |A_inst^{-1}[i,j] - X0[i,j]|
    #   <= (sum_k |X0[i,k]|) * rho/(1-rho)   (Neumann series, entrywise)
    X = arb_mat(s, s)
    for i in range(s):
        rowabs = arb(0)
        for k in range(s):
            rowabs += X0[i, k].mid().abs_upper()
        h = (rowabs * rho / (1 - rho)).upper()
        for j in range(s):
            X[i, j] = X0[i, j] + arb(0, h)
    return X, rho


def _eye(s):
    return arb_mat(s, s, [arb(1) if i == j else arb(0)
                          for i in range(s) for j in range(s)])


def _inf_norm(M):
    n, m = M.nrows(), M.ncols()
    best = arb(0)
    for i in range(n):
        row = arb(0)
        for j in range(m):
            row += M[i, j].abs_upper()
        best = row if row > best else best
    return best


def _min_cholesky_pivot(A):
    """Minimum interval Cholesky pivot of a symmetric A; None if not
    provably positive."""
    s = A.nrows()
    L = [[arb(0)] * s for _ in range(s)]
    lo = None
    for j in range(s):
        acc = A[j, j]
        for i in range(j):
            acc = acc - L[j][i] * L[j][i]
        if not acc > 0:
            return None
        L[j][j] = acc.sqrt()
        lo = acc.lower() if lo is None else min(lo, acc.lower())
        for k in range(j + 1, s):
            acc2 = A[k, j]
            for i in range(j):
                acc2 = acc2 - L[k][i] * L[j][i]
            L[k][j] = acc2 / L[j][j]
    return lo


def _abs_up(x):
    return x.abs_upper()


# ---------------------------------------------------------------------------
# 3. Critical-basis block certificate (the congruence decomposition)
# ---------------------------------------------------------------------------

def critical_block_certificate(H, Q, verify_complement=True):
    """Block certificate of H >= 0 through the authenticated dyadic basis Q.

    H: k x k interval matrix (the prefix deficit head - G).
    Q: s x k matrix of EXACT dyadic rows (the critical subspace basis).

    Builds the invertible congruence T = [Q; P] (P selects the complement
    coordinates after the pivot columns of Q), forms
        T^T H T = [[A, B], [B^T, C]],
    and certifies:
      * A strictly positive (interval Cholesky, floor reported) or honestly
        indefinite (returns {"indefinite": True, ...} without a floor);
      * A^{-1} residual (Newton interval inverse);
      * S = C - B^T A^{-1} B certified by blocked factorization;
      * coupling ||B||_inf and the complement diagonal floor.
    When A > 0 and S >= 0 are both proven, H >= 0 holds on the whole prefix
    (congruence invariance + Schur), and the returned record is a complete
    matrix-wide witness for the tested prefix."""
    k = H.nrows()
    s = Q.nrows()
    need(Q.ncols() == k, "basis width mismatch")

    # pivot columns: for each basis row pick its largest-|entry| coordinate,
    # distinct by construction of the orthonormalized identification basis
    pivots = []
    used = set()
    for i in range(s):
        best, bidx = None, None
        for j in range(k):
            if j in used:
                continue
            mag = Q[i, j].abs_upper()
            if best is None or mag > best:
                best, bidx = mag, j
        need(bidx is not None and best > 0, "degenerate basis row %d" % i)
        pivots.append(bidx)
        used.add(bidx)
    comp = [j for j in range(k) if j not in used]

    # invertibility witness of T: the s x s submatrix Q[:, pivots] must be
    # strictly diagonally-bounded away from singularity; certify by
    # interval LU with the min |pivot| recorded
    Qp = arb_mat(s, s, [Q[i, pivots[j]] for i in range(s) for j in range(s)])
    _, inv_res = interval_inverse(Qp, refine=4)
    need(inv_res < arb((1, -4)), "congruence basis ill-conditioned")
    QpGram = Qp.transpose() * Qp
    basis_pivmin = _min_cholesky_pivot(QpGram)
    need(basis_pivmin is not None, "basis pivot matrix not positive")

    # blocks of the congruence (T^T H T): rows Q then rows P
    HQ = Q * H  # s x k
    A = HQ * Q.transpose()
    HP = arb_mat(k - s, k, [H[comp[i], j] for i in range(k - s) for j in range(k)])
    PHQ = HP * Q.transpose()  # (k-s) x s  == (Q^T H P)^T
    B = PHQ.transpose()       # s x (k-s)
    C = arb_mat(k - s, k - s,
                [H[comp[i], comp[j]] for i in range(k - s)
                 for j in range(k - s)])
    rec = dict(dim=s, pivots=pivots,
               basis_inverse_residual=_b(inv_res),
               basis_gram_min_pivot=_b(basis_pivmin))
    a_pivot = _min_cholesky_pivot(A)
    if a_pivot is None:
        rec["indefinite"] = True
        rec["note"] = ("critical block A not provably positive: the "
                       "construction must be strengthened further (honest "
                       "negative; no certificate emitted)")
        rec["A"] = _mat_snapshot(A, 8)
        return rec
    rec["A_min_cholesky_pivot"] = _b(a_pivot)
    X, inv_res2 = interval_inverse(A, refine=4)
    rec["A_inverse_residual"] = _b(inv_res2)
    S = C - B.transpose() * X * B
    rec["coupling_inf_norm"] = _b(_inf_norm(B))
    trace = blocks_positive(S, arb(0))
    if trace is None:
        rec["schur_complement"] = "inconclusive"
        rec["schur_snapshot"] = _mat_snapshot(S, 8)
        return rec
    # directed binary search for the dyadic floor of S
    good = None
    for anchor in (16, 64, 160, 288, 448):
        if blocks_positive(S, arb((1, -anchor))) is not None:
            good = anchor
            break
    if good is None:
        rec["schur_complement"] = "positive_zero_shift_only"
        rec["schur_blocks"] = trace
        rec["floor"] = "0+"
        return rec
    bad = -1
    while good - bad > 1:
        mid = (good + bad) // 2
        if blocks_positive(S, arb((1, -mid))) is None:
            bad = mid
        else:
            good = mid
    rec["schur_complement"] = "positive"
    rec["schur_blocks"] = trace
    rec["floor"] = dict(dyadic=["1", -good])
    rec["certified"] = True
    return rec


def frac_arb(fr):
    """Exact arb value of a (dyadic) Fraction."""
    return arb(fr.numerator) / arb(fr.denominator)


def _b(x):
    from assembly import box
    return box(x)


def _mat_snapshot(M, digits=8):
    return [M[i, j].mid().str(digits) for i in range(min(M.nrows(), 12))
            for j in range(min(M.ncols(), 12))]


# ---------------------------------------------------------------------------
# 4. Convex minorant envelope
# ---------------------------------------------------------------------------

def envelope_debit(debits, weights):
    """Convex combination sum_j w_j * G_j of proven minorants.

    debits: list of (G_j, parts_j, err_j) — each G_j a proven minorant of
    the same cross coupling (M104R2 constructions or M104R3 annular ones).
    weights: dyadic w_j >= 0 with sum = 1 (checked exactly).

    Validity: G_env - T = sum_j w_j (G_j - T) >= 0 (conic combination of
    PSD matrices).  Components decompose linearly; the error term is the
    same convex combination (all constructions share the pinned digamma
    and pole bounds, so err_j coincide; they are still combined
    explicitly)."""
    need(len(debits) == len(weights) and weights, "envelope arity")
    tot = arb(0)
    for w in weights:
        need(w >= 0, "negative envelope weight")
        tot += w
    need(tot == 1, "envelope weights must sum to 1 exactly")
    G = None
    parts_acc = {}
    err = None
    for w, (G_j, parts_j, err_j) in zip(weights, debits):
        G = (w * G_j) if G is None else G + w * G_j
        err = (w * err_j) if err is None else err + w * err_j
        for key, val in parts_j.items():
            parts_acc[key] = (w * val) if key not in parts_acc \
                else parts_acc[key] + w * val
    return G, parts_acc, err


# ---------------------------------------------------------------------------
# 5. Jacobi eigensystem at midpoint precision (identification only)
# ---------------------------------------------------------------------------

def jacobi_smallest(M, s, sweeps=24, workprec=512):
    """The s smallest eigenpairs of a symmetric midpoint matrix M.

    Identification ONLY (no certificate): used to place the critical
    subspace.  Cyclic Jacobi with exact rotations at workprec bits; the
    returned eigenvectors are midpoints, later rounded to exact dyadic
    coordinates and re-evaluated under interval arithmetic."""
    n = M.nrows()
    with __import__("flint").ctx.workprec(workprec):
        A = [[M[i, j].mid() for j in range(n)] for i in range(n)]
        V = [[arb(1) if i == j else arb(0) for j in range(n)] for i in range(n)]
        for _ in range(sweeps):
            off = arb(0)
            for i in range(n):
                for j in range(i + 1, n):
                    off += A[i][j] * A[i][j]
            if off.mid() == 0:
                break
            for p in range(n - 1):
                for q in range(p + 1, n):
                    apq = A[p][q].mid()
                    if apq == 0:
                        continue
                    app, aqq = A[p][p].mid(), A[q][q].mid()
                    theta = ((aqq - app) / (2 * apq)).mid()
                    t = (1 / (theta.abs_upper() + (theta * theta + 1).sqrt())).mid()
                    if theta < 0:
                        t = -t
                    c = (1 / (t * t + 1).sqrt()).mid()
                    cs = (c * t).mid()
                    for i in range(n):
                        aip, aiq = A[i][p].mid(), A[i][q].mid()
                        A[i][p] = (c * aip - cs * aiq).mid()
                        A[i][q] = (cs * aip + c * aiq).mid()
                    for j in range(n):
                        apj, aqj = A[p][j].mid(), A[q][j].mid()
                        A[p][j] = (c * apj - cs * aqj).mid()
                        A[q][j] = (cs * apj + c * aqj).mid()
                    for i in range(n):
                        vip, viq = V[i][p].mid(), V[i][q].mid()
                        V[i][p] = (c * vip - cs * viq).mid()
                        V[i][q] = (cs * vip + c * viq).mid()
        eigs = []
        for i in range(n):
            eigs.append((A[i][i].mid(), [V[r][i].mid() for r in range(n)]))
        eigs.sort(key=lambda ev: float(ev[0]))
        return eigs[:s]
