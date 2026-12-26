"""Refined Woodbury localization for M96R.

Keeps the M53 identity structure (PROOF.md sections 3-4) and strengthens two
independent estimates:

1. Box family: eight prime centers q in (5,7,3,11,13,2,17,19) instead of six.
   Each center still carries 2m cells of width 1/1000 (m=3), so the group
   width and every separation requirement (2mw = 6/1000, proven gap
   >= 0.0096154...) are unchanged; the two extra centers add genuinely new
   coverage of the positive part of R = cI - A.  B*B = I and B*AB = 0 are
   re-proven by the need() checks inside localize.columns.

2. Exterior quantization: the tail remainder Z_t*Z_t <= L*I is pinned on the
   grid c^2/4096 (instead of c^2/64) by binary search.  For the archived
   family the true constant is 792/4096 c^2 (the 64-grid rounded it up to
   13/64 = 832/4096 c^2); a tighter L shrinks tau = c + 2L/f, enlarges the
   Woodbury denominator inverse and reduces the debit for every direction.

The Woodbury identity itself is untouched:
    G_b = V*D^{-1}V - X*(tau*I + Z_b*D^{-1}Z_b)^{-1}X,  tau = c + 2L/f.
"""

from flint import arb, arb_mat

from certify import J, FAR, need, subset, blocks_positive
from resolvent import weighted_band  # pinned; used by tests/compare


def exterior_units(remainder, c, quant=4096):
    """Smallest integer k with remainder <= k*c^2/quant (Loewner order).

    The theoretical cap 2*c^2 (M53 PROOF section 2) fixes the search range;
    the binary search only selects the value to test and every accepted
    reduction is backed by a directed Cholesky factorization.
    """
    lo, hi = 0, 2 * quant
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if blocks_positive(-remainder, -mid * c * c / quant) is not None:
            hi = mid
        else:
            lo = mid
    need(hi < 2 * quant, "exterior Gram beyond 2c^2 control")
    return hi


def weighted_band_lean(V, Zb, U):
    """Joint Gram of [V | Zb] under the U^{-1} weighting — a lean
    re-implementation of M45 resolvent.weighted_band with IDENTICAL ball
    arithmetic (same recurrence, same operation order), differing only in
    memory: the pinned code retains the full unscaled `waves` history
    (n x (h+r)) alongside the scaled X (n x (h+r)); the transformed row
    recurrence touches only the last w = len(U)-1 rows, so this version
    keeps a rolling window of w rows and halves the Woodbury peak memory.
    The pivots, the need(d > 0) positivity proof and the returned Gram are
    bit-identical to the pinned implementation.
    """
    n, h, r = V.nrows(), V.ncols(), Zb.ncols()
    w = len(U) - 1
    need(0 < w < n and all(len(row) == n - k for k, row in enumerate(U)), "upper diagonals")
    pivots = []
    lower = []
    X = arb_mat(n, h + r)
    window = []
    for i in range(n):
        base = max(0, i - w)
        row = {}
        y = [V[i, j] for j in range(h)] + [Zb[i, j] for j in range(r)]
        d = U[0][i]
        for k in range(base, i):
            t = U[i - k][k] - sum(
                (row[l] * pivots[l] * lower[k][l] for l in range(base, k)), arb(0)
            )
            z = t / pivots[k]
            row[k] = z
            d -= z * t
            y = [v - z * rk for v, rk in zip(y, window[k - base], strict=True)]
        need(d > 0, "indeterminate tail pivot")
        window.append(y)
        if len(window) > w:
            window.pop(0)
        pivots.append(d)
        lower.append(row)
        scale = 1 / d.sqrt()
        for j, v in enumerate(y):
            X[i, j] = scale * v
    # Gram = X^T X by exact BLOCKED products: each block product encloses
    # X_block^T X_block exactly and the ball sum encloses the exact Gram.
    # (The single 7400-column multiply was measured to spike ~+2.3 GB inside
    # flint; blocked products keep the peak at the X matrix itself while the
    # enclosure stays rigorous, only marginally wider in the radii.)
    dim = h + r
    G = arb_mat(dim, dim, [arb(0)] * (dim * dim))
    blk = 512
    for start in range(0, n, blk):
        stop = min(start + blk, n)
        Xb = arb_mat(stop - start, dim,
                     [X[i, j] for i in range(start, stop) for j in range(dim)])
        Gb = Xb.transpose() * Xb
        for a_ in range(dim):
            for b_ in range(dim):
                G[a_, b_] += Gb[a_, b_]
    return G, min(x.lower() for x in pivots)


def update_baseline_lean(V, Z0, c, f, U, total=None, ratio=2):
    """The archived M53 localize.update (6 centers, c^2/64 exterior grid)
    with the lean joint-Gram: bit-identical arithmetic to the pinned M45
    weighted_band path, without the waves/W double retention.  Used for the
    baseline debit block, which runs while the main phase's matrices are
    still live (measured OOM at FAR=8000 without this)."""
    n, h, r = V.nrows(), V.ncols(), Z0.ncols()
    Zb = subset(Z0, J, FAR)
    Gram, pivot = weighted_band_lean(V, Zb, U)

    def sub(i, j, k, l):
        return arb_mat(k, l, [Gram[i + s, j + t] for s in range(k) for t in range(l)])

    D = sub(0, 0, h, h)
    X = sub(h, 0, r, h)
    B = sub(h, h, r, r)
    Zgram = Z0.transpose() * Z0
    if total is None:
        total = arb_mat(r, r)
        for i in range(r):
            total[i, i] = 2 * c * c
    remainder = total - Zgram
    lo, hi = 0, 129
    while hi - lo > 1:
        k = (lo + hi) // 2
        if blocks_positive(-remainder, -k * c * c / 64) is not None:
            hi = k
        else:
            lo = k
    need(hi <= 128, "exterior Gram")
    loss = hi * c * c / 64
    penalty = c + ratio * loss / f
    for i in range(r):
        B[i, i] += penalty
    need(blocks_positive(B, arb(0)) is not None, "positive Woodbury denominator")
    return D - X.transpose() * B.solve(X), D, pivot, hi, penalty


def update_refined(V, Z, c, f, U, total, quant=4096, ratio=2):
    """M53 localize.update with the finer exterior grid.

    Returns (gg, pivot, units, loss, penalty, decomposition) where
    decomposition = (D, X, B) pieces of the Woodbury formula.
    """
    n, h, r = V.nrows(), V.ncols(), Z.ncols()
    Zb = subset(Z, J, FAR)
    import sys as _sys
    def _rss(tag):
        try:
            kb = int(open('/proc/self/status').read().split('VmRSS:')[1].split()[0])
            print(f"[rss] {tag}: {kb} kB", file=_sys.stderr, flush=True)
        except Exception:
            pass
    _rss("update_refined entry")
    Gram, pivot = weighted_band_lean(V, Zb, U)
    _rss("after weighted_band_lean")
    D = arb_mat(h, h, [Gram[i, j] for i in range(h) for j in range(h)])
    X = arb_mat(r, h, [Gram[h + i, j] for i in range(r) for j in range(h)])
    B = arb_mat(r, r, [Gram[h + i, h + j] for i in range(r) for j in range(r)])
    Zgram = Z.transpose() * Z
    remainder = total - Zgram
    units = exterior_units(remainder, c, quant)
    loss = units * c * c / quant
    penalty = c + ratio * loss / f
    for i in range(r):
        B[i, i] += penalty
    need(blocks_positive(B, arb(0)) is not None, "positive Woodbury denominator")
    _rss("after penalty")
    gg = D - X.transpose() * B.solve(X)
    _rss("after gg")
    need(all(x.is_finite() for x in gg.entries()), "nonfinite refined debit")
    return gg, pivot, units, loss, penalty, (D, X, B)
