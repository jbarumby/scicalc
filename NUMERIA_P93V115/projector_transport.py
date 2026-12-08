"""Interval projector transport for a fixed exceptional direction space.

The function works on a finite coordinate enclosure of a common Hilbert space.
It does not manufacture missing V97 coefficients; callers must supply them with
certified tail control before using its result as a NUMERIA certificate.
"""
from __future__ import annotations

from fractions import Fraction
from flint import arb, arb_mat, ctx

BITS = 768
ETA = Fraction(1, 16)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sym_intersection(A: arb_mat) -> arb_mat:
    require(A.nrows() == A.ncols(), "matrix must be square")
    n = A.nrows()
    out = arb_mat(n, n)
    for i in range(n):
        out[i, i] = A[i, i]
        for j in range(i):
            v = A[i, j].intersection(A[j, i])
            require(v.is_finite(), f"matrix not symmetric at ({i},{j})")
            out[i, j] = out[j, i] = v
    return out


def row_floor(A: arb_mat):
    A = sym_intersection(A)
    values = []
    for i in range(A.nrows()):
        x = A[i, i].lower()
        for j in range(A.ncols()):
            if i != j:
                x -= abs(A[i, j]).upper()
        values.append(x.lower())
    return min(values)


def transported_projector(U: arb_mat, cut: int) -> dict:
    """Project onto span(e_0..e_{cut-1}, columns(U)) in a common space.

    With Q_cut=I-P_cut, the formula is
      Pi_cut = P_cut + Q_cut U (U* Q_cut U)^-1 U* Q_cut.
    It is an orthogonal projector whenever the residual Gram is invertible.
    The nestedness theorem for fixed U is independent of this numerical
    construction: the ranges are P_cut H + range(U).
    """
    n, r = U.nrows(), U.ncols()
    require(0 < cut < n and r > 0, "invalid projector dimensions")
    require(all(x.is_finite() for x in U.entries()), "non-finite U enclosure")
    with ctx.workprec(BITS):
        A = arb_mat(n-cut, r, [U[i+cut, j] for i in range(n-cut) for j in range(r)])
        G = sym_intersection(A.transpose() * A)
        floor = row_floor(G)
        require(floor > 0, "residual directions are not certified independent")
        Ginv = G.solve(arb_mat([[arb(1 if i == j else 0) for j in range(r)] for i in range(r)]))
        tail = A * Ginv * A.transpose()
        Pi = arb_mat(n, n)
        for i in range(cut):
            Pi[i, i] = 1
        for i in range(n-cut):
            for j in range(n-cut):
                Pi[i+cut, j+cut] = tail[i, j]
        Pi = sym_intersection(Pi)
        return {"projector": Pi, "residual_gram": G, "residual_floor": floor,
                "cut": cut, "ambient_dimension": n, "rank_directions": r,
                "eta_exact": "1/16",
                "scope": "finite-coordinate enclosure; omitted Hilbert tail must be certified separately"}


def debit_difference(D: arb_mat, Pi_small: arb_mat, Pi_large: arb_mat,
                     eta: Fraction = ETA) -> arb_mat:
    """Return eta^-1 D*(Pi_large-Pi_small)D for a self-adjoint D.

    For nested orthogonal projectors this is the exact Loewner difference
    R_small-R_large. The caller still has to certify D symmetry and positivity
    of the resulting interval matrix with a suitable PSD test.
    """
    require(eta == ETA, "V115 keeps eta fixed at 1/16")
    require(D.nrows() == D.ncols() == Pi_small.nrows() == Pi_large.nrows(),
            "operator/projector dimension mismatch")
    require(all(x.is_finite() for M in (D, Pi_small, Pi_large) for x in M.entries()),
            "non-finite interval matrix")
    with ctx.workprec(BITS):
        D = sym_intersection(D)
        difference = sym_intersection(Pi_large - Pi_small)
        return sym_intersection((D.transpose() * difference * D) * 16)


def exact_nesting_theorem(cut_small: int, cut_large: int,
                          dimensions: int) -> bool:
    """Check only the theorem's index preconditions; no data certification."""
    require(0 <= cut_small <= cut_large < dimensions, "cuts are not ordered")
    return True
