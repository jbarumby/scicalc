"""Certify the Schur join of two consecutive Arb blocks by a verified residual."""

from flint import arb, arb_mat

from .precondition import _point_factor, certify_by_congruence, prove_negative
from .transfer import dyadic


def _symmetric(matrix):
    result = arb_mat(matrix)
    for i in range(matrix.nrows()):
        for j in range(i):
            value = result[i, j].intersection(result[j, i])
            result[i, j] = result[j, i] = value
    return result


def _block(matrix, rows, columns):
    return arb_mat([[matrix[i, j] for j in columns] for i in rows])


def _preconditioner(head):
    order = head.nrows()
    lower, scaling, obstruction = _point_factor(head, arb(0))
    if obstruction is not None:
        return None, obstruction + 1
    inverse = lower.transpose().inv().mid()
    r = arb_mat(order, order, [(inverse[i, j] * scaling[j]).mid() if i <= j else 0
                               for i in range(order) for j in range(order)])
    if not all(r[i, i].is_exact() and not r[i, i].is_zero() for i in range(order)):
        raise ArithmeticError("singular dyadic head congruence")
    return r, None


def _gershgorin(matrix):
    return min((matrix[i, i] - sum((abs(matrix[i, j]).upper()
                                    for j in range(matrix.ncols()) if j != i), arb(0))
                ).lower() for i in range(matrix.nrows()))


def directional_join(matrix, split):
    """Verify A>0 and a lower enclosure for D - B^T A^-1 B.

    The midpoint solve is a dyadic proposal only. Its residual is enclosed
    in the coordinates in which the leading block has a verified lower bound.
    """
    order = matrix.nrows()
    if order != matrix.ncols() or not 0 < split < order:
        raise ValueError("require a square block and a nontrivial split")
    if not all(x.is_finite() for x in matrix.entries()):
        raise ValueError("nonfinite input block")
    leading, trailing = range(split), range(split, order)
    a = _symmetric(_block(matrix, leading, leading))
    b = _block(matrix, leading, trailing)
    b_mirror = _block(matrix, trailing, leading).transpose()
    b = arb_mat([[b[i, j].intersection(b_mirror[i, j]) for j in range(order-split)]
                 for i in leading])
    d = _symmetric(_block(matrix, trailing, trailing))
    r, obstruction = _preconditioner(a)
    if r is None:
        return {"status": "inconclusive_leading_proposal", "leading_pivot": obstruction}
    scaled_head = _symmetric(r.transpose() * a * r)
    floor = _gershgorin(scaled_head)
    if not floor > 0:
        return {"status": "inconclusive_leading_bounds", "leading_lower_dyadic": dyadic(floor)}
    scaled_cross = r.transpose() * b
    proposal = scaled_head.mid().solve(scaled_cross.mid()).mid()
    rhs = scaled_head * proposal
    residual = scaled_cross - rhs
    congruence_block = _symmetric(
        d - (proposal.transpose() * scaled_cross + scaled_cross.transpose() * proposal)
        + proposal.transpose() * rhs,
    )
    schur_lower = _symmetric(
        congruence_block - (residual.transpose() * residual) * (1 / floor),
    )
    tail_size = order - split
    checked = certify_by_congruence(schur_lower, [tail_size], 0, absolute_bound=True)
    record = {
        "status": "certified" if checked["status"] == "certified" else "inconclusive_schur",
        "leading_lower_dyadic": dyadic(floor),
        "residual_frobenius_squared_upper_dyadic":
            dyadic(sum((abs(x).upper()**2 for x in residual.entries()), arb(0)).upper()),
        "schur_lower_operator": checked,
    }
    rayleigh = checked.get("rayleigh_check", {})
    if rayleigh.get("witness_dyadic"):
        tail = arb_mat(tail_size, 1, [arb((int(m), e)) for m, e in rayleigh["witness_dyadic"]])
        head = (-(r * (proposal * tail))).mid()
        picture = arb_mat(order, 1, head.entries() + tail.entries())
        lifted = prove_negative(_symmetric(matrix), picture)
        record["joined_rayleigh_check"] = lifted
        if lifted["proven_negative"]:
            record["status"] = "negative_direction"
    return record
