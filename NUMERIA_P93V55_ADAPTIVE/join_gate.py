"""Certify a rank-zero extension from a verified leading spectral floor."""

from flint import arb_mat

from NUMERIA_P93V40.directional_join import _symmetric
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V40.prefix import _head_digest
from NUMERIA_P93V40.transfer import dyadic

from .gate import _norm_squared, decode


def _block(matrix, row_start, rows, col_start, cols):
    block = arb_mat(rows, cols)
    for i in range(rows):
        for j in range(cols):
            block[i, j] = matrix[row_start+i, col_start+j]
    return block


def shifted_schur(head, inherited, leading_floor_dyadic):
    """Verify positivity using a proven floor for this exact leading block."""
    n = head.nrows()
    if head.ncols() != n or not 0 < inherited < n:
        raise ValueError("the cut must split a square head into two nonempty blocks")
    floor = decode(leading_floor_dyadic)
    if not floor.is_exact() or not floor > 0:
        raise ValueError("the inherited floor must be an exact positive dyadic")
    h = floor*decode((1, -1))
    if not h.is_exact() or not h > 0:
        raise ArithmeticError("the shifted floor must be exact and positive")
    size = n-inherited
    leading = _block(head, 0, inherited, 0, inherited)
    cross = _block(head, 0, inherited, inherited, size)
    tail = _block(head, inherited, size, inherited, size)
    for i in range(inherited):
        leading[i, i] -= h
    for i in range(size):
        tail[i, i] -= h
    base = {
        "rank": 0, "dimension": n, "method": "shifted_schur_extension",
        "leading_modes": inherited, "leading_floor_lower_dyadic": leading_floor_dyadic,
        "shift_dyadic": dyadic(h),
    }
    try:
        # The solve proposes an exact point X. Its residual is verified below.
        proposal = leading.mid().solve(cross.mid(), algorithm="approx").mid()
    except ZeroDivisionError:
        return {**base, "status": "inconclusive_shifted_schur_proposal"}
    if not all(proposal[i, j].is_finite() and proposal[i, j].is_exact()
               for i in range(inherited) for j in range(size)):
        return {**base, "status": "inconclusive_shifted_schur_proposal"}
    error = cross-leading*proposal
    # X^T B + E^T X = X^T B + B^T X - X^T (A-hI) X.
    schur = _symmetric(tail-proposal.transpose()*cross-error.transpose()*proposal
                       -(error.transpose()*error)*(1/(floor-h)))
    tested = certify_by_congruence(schur, [size], 0)
    result = {**base, "small_gate": tested,
              "approximation_residual_frobenius_squared_upper_dyadic": dyadic(_norm_squared(error))}
    if tested["status"] != "certified":
        return {**result, "status": "inconclusive_shifted_schur"}
    return {**result, "status": "certified", "residual_head_sha256": _head_digest(head),
            "whole_head_floor_lower_dyadic": dyadic(h)}
