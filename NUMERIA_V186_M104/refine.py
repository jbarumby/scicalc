"""Remove interval dependency in Schur factorization via a row norm bound."""

from flint import arb, ctx
from certify import prefix, row_norm, lower, upper, certified_floor, need


def safe_midpoint(M):
    # The exact symmetric matrix belongs to both M and M^T.
    A = M.mid()
    for i in range(A.nrows()):
        for j in range(i):
            A[j, i] = A[i, j]
    error = row_norm(M - A)
    for i in range(A.nrows()):
        A[i, i] -= error
    return A, error


def refined(head, debt, d, h):
    G = prefix(debt, h)
    with ctx.workprec(3072):
        A, error = safe_midpoint(prefix(head, h) - G)
        test = certified_floor(A)
        if test is None:
            return dict(h=h, status="inconclusive", radius=upper(error))
        delta, witness = test
        physical = min(delta, d) / (1 + (row_norm(G) / d).sqrt()) ** 2
        need(physical > 0, "physical bound")
        return dict(
            h=h,
            status="pass",
            Schur=lower(delta),
            physical=lower(physical),
            blocks=witness,
            radius=upper(error),
        )
