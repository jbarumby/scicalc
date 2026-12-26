"""Strengthened prefix certifiers for M96R.

Three escalation levels, all matrix-wide (they certify positivity for every
linear combination, never for a single witness vector):

1. blocked_cholesky — the S43 recursive blocked LDL/Cholesky floor
   (NUMERIA_V186S43.block_schur.certified_floor), unchanged.
2. dyadic_diagonal_congruence — exact power-of-two diagonal congruence
   N = D M D with D = diag(2^k_i), k_i chosen from the midpoint diagonal so
   that (DMD)_ii lies in [1/4, 1].  For LDL^T without permutation the pivots
   transform exactly as pivot_i(N) = 2^{2 k_i} pivot_i(M) and the interval
   radii transform identically; decidability is therefore INVARIANT under
   this congruence (measured and unit-tested).  The level is kept as a
   sound reserve with per-pivot shifted thresholds and because it never
   rounds: every scaling factor is a power of two.
3. dyadic_gershgorin_congruence — the S41/S43 directed congruence
   (critical() midpoint triangular proposal + Gershgorin), unchanged.

The operative lever that certified the odd 96 prefix is the arithmetic
precision (2048 bits), which shrinks the archimedean assembly radii that
dominate the head matrix.  The returned floor is always a rigorous dyadic
lower bound for the smallest eigenvalue of M restricted to the tested
prefix.  No approval condition is weakened: a certificate is emitted only
when strict positivity of every interval pivot has been proven at the
stated shift.
"""

from flint import arb, arb_mat

from NUMERIA_V186S43.block_schur import block, blocks_positive, certified_floor
from NUMERIA_V186S43.physical import congruence_floor


def _half_exponent(value):
    """Exact dyadic 2^k with 2^{2k} * mid(value) in [1/4, 4]."""
    need_exact = value.is_exact() and value > 0
    if not need_exact:
        raise ArithmeticError("midpoint diagonal not a positive exact dyadic")
    m, e = value.man_exp()
    # mid(value) = m * 2^e with m > 0 integer; log2 = e + log2(m)
    top = e + int(m).bit_length() - 1  # ceil(log2(mid))
    return -((top + 1) // 2)  # floor(-log2(mid)/2)


def scaled_floor(M, chunk=16):
    """Certify M >= delta*I via exact dyadic diagonal congruence."""
    n = M.nrows()
    exponents = []
    for i in range(n):
        try:
            exponents.append(_half_exponent(M[i, i].mid()))
        except ArithmeticError:
            return None
    D = [arb((1, k)) for k in exponents]
    N = arb_mat(n, n)
    for i in range(n):
        for j in range(n):
            N[i, j] = M[i, j] * D[i] * D[j]
    # adaptive lower anchor: any strictly positive pivot scale must be found
    good = None
    for anchor in (8, 64, 512, 2048):
        if blocks_positive(N, arb((1, -anchor))) is not None:
            good = anchor
            break
    if good is None:
        return None
    bad = -1
    while good - bad > 1:
        mid = (good + bad) // 2
        if blocks_positive(N, arb((1, -mid))) is None:
            bad = mid
        else:
            good = mid
    delta = arb((1, -good))
    kmax = max(exponents)
    floor = delta * arb((1, -2 * kmax))
    if not floor > 0:
        return None
    trace = blocks_positive(N, delta)
    return floor, {
        "method": "dyadic_diagonal_congruence",
        "scaling_exponents": exponents,
        "max_exponent": kmax,
        "scaled_shift": {"dyadic": ["1", -good]},
        "blocks": trace,
        "note": "pivot_i(N) = 2^(2 k_i) pivot_i(M); M >= delta*2^(-2 max k_i)*I",
    }


def certified_floor96(M):
    """Best of the three escalation levels; returns (floor, trace, method)."""
    plain = certified_floor(M)
    if plain is not None:
        floor, trace = plain
        return floor, trace, "blocked_cholesky"
    scaled = scaled_floor(M)
    if scaled is not None:
        floor, trace = scaled
        return floor, trace, "dyadic_diagonal_congruence"
    congr = congruence_floor(M)
    if congr is not None:
        floor, trace = congr
        return floor, trace, "dyadic_gershgorin_congruence"
    return None
