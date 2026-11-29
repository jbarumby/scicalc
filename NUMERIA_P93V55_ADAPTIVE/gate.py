"""Directed residual enclosure and the r-dimensional Schur test."""

from flint import arb, arb_mat

from NUMERIA_P93V40.directional_join import _gershgorin, _preconditioner, _symmetric
from NUMERIA_P93V40.prefix import _head_digest
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V40.transfer import dyadic


def decode(pair):
    m, e = pair
    return arb((int(m), e))


def _norm_squared(matrix):
    squares = (abs(matrix[i, j]).upper()**2
               for i in range(matrix.nrows()) for j in range(matrix.ncols()))
    return sum(squares, arb(0)).upper()


def gate(head, columns, weight):
    n, rank = head.nrows(), columns.ncols()
    if (n < 1 or head.ncols() != n or columns.nrows() != n
            or not 0 <= rank <= n or not weight > 0):
        raise ValueError("incompatible residual head, columns or debit")
    head = _symmetric(head)
    result = {"rank": rank, "dimension": n, "residual_head_sha256": _head_digest(head)}
    r, pivot = _preconditioner(head)
    if r is None:
        return {**result, "status": "inconclusive_midpoint_pivot", "first_pivot": pivot}
    g = _symmetric(r.transpose()*(head*r))
    a = _gershgorin(g)
    result["scaled_head_floor_lower_dyadic"] = dyadic(a)
    if not a > 0:
        return {**result, "status": "inconclusive_residual_head"}
    absolute = (a/_norm_squared(r)).lower()
    result["residual_head_floor_lower_dyadic"] = dyadic(absolute)
    if not rank:
        return {**result, "status": "certified", "reduced_gate_floor_lower_dyadic": None,
                "residual_frobenius_squared_upper_dyadic": dyadic(arb(0)),
                "whole_head_floor_lower_dyadic": dyadic(absolute)}
    f = r.transpose()*columns
    x = g.mid().solve(f.mid()).mid()
    gx = g*x
    error = f-gx
    q = _symmetric(x.transpose()*f + f.transpose()*x - x.transpose()*gx
                   +(error.transpose()*error)*(1/a))
    small = arb_mat(rank, rank)
    for i in range(rank):
        small[i, i] = 1
    small = _symmetric(small-q*weight)
    beta = _gershgorin(small)
    if beta > 0:
        beta_pair = dyadic(beta)
        certificate = {"status": "certified", "method": "direct_gershgorin"}
    else:
        certificate = certify_by_congruence(small, [rank], 0, absolute_bound=True)
        if certificate["status"] == "certified":
            beta_pair = certificate["prefixes"][-1]["absolute_margin_lower_dyadic"]
    result.update({
        "residual_frobenius_squared_upper_dyadic": dyadic(_norm_squared(error)),
        "small_gate": certificate,
    })
    if certificate["status"] != "certified":
        return {**result, "status": "inconclusive_reduced_gate"}
    return {
        **result, "status": "certified", "reduced_gate_floor_lower_dyadic": beta_pair,
        "whole_head_floor_lower_dyadic": dyadic((absolute*min(arb(1), decode(beta_pair))).lower()),
    }
