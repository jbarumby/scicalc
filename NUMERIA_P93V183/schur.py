"""Directed Schur arithmetic for V183, independent of archive admission."""

from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
import json

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat


BITS = 768
HISTORIC_SHIFT = F(23,8192)
CANDIDATE_SHIFT = F(47,16384)
HISTORIC_RESERVE = CANDIDATE_SHIFT-HISTORIC_SHIFT


@dataclass(frozen=True)
class Blocks:
    leading: arb_mat
    cross: arb_mat
    trailing: arb_mat


def require(condition, message):
    if not condition:
        raise ValueError(message)


def _checked_bits(bits):
    require(type(bits) is int and 64<=bits<=BITS, 'arithmetic precision must be between 64 and 768 bits')
    return bits


def _ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def _identity(n):
    matrix = arb_mat(n,n)
    for i in range(n):
        matrix[i,i] = 1
    return matrix


def _dyadic(x):
    m,e = x.man_exp()
    return [str(m),int(e)]


def lattice_matrix(entries, fractional_bits=BITS, *, bits=BITS):
    """Read V182-style integer endpoint pairs on a common dyadic lattice."""
    require(type(fractional_bits) is int and 0<=fractional_bits<=BITS and entries
            and entries[0] and all(len(row)==len(entries[0]) for row in entries), 'lattice matrix shape')
    rows = []
    with ctx.workprec(_checked_bits(bits)):
        for row in entries:
            current = []
            for lo,hi in row:
                require(type(lo) in (int,str) and type(hi) in (int,str), 'integer endpoints')
                left,right = int(lo),int(hi)
                require(left<=right, 'reversed lattice interval')
                current.append(arb((left,-fractional_bits)).union(arb((right,-fractional_bits))))
            rows.append(current)
        return arb_mat(rows)


def _sym(matrix):
    n = matrix.nrows()
    require(n>0 and matrix.ncols()==n and all(x.is_finite() for x in matrix.entries()), 'finite symmetric block')
    out = arb_mat(matrix)
    for i in range(n):
        for j in range(i):
            require(matrix[i,j].overlaps(matrix[j,i]), 'incompatible symmetric intervals')
            out[i,j] = out[j,i] = matrix[i,j].intersection(matrix[j,i])
    return out


def _validated(blocks):
    a,d = _sym(blocks.leading),_sym(blocks.trailing)
    c = blocks.cross
    require(c.nrows()==a.nrows() and c.ncols()==d.nrows() and all(x.is_finite() for x in c.entries()), 'cross block dimensions')
    return Blocks(a,c,d)


def _rational(value):
    if isinstance(value,arb):
        m,e = value.man_exp()
        return fmpq(m*2**e) if e>=0 else fmpq(m,2**-e)
    x = F(value)
    return fmpq(x.numerator,x.denominator)


def _check_r(r, n):
    if isinstance(r,arb_mat):
        require(r.nrows()==r.ncols()==n and all(x.is_finite() and x.is_exact() for x in r.entries()),
                'R must be a matching exact dyadic square matrix')
        rows = [[r[i,j] for j in range(n)] for i in range(n)]
    else:
        require(len(r)==n and all(len(row)==n and all(type(x) in (int,str,F) for x in row) for row in r),
                'R must have matching exact rational entries')
        rows = [[F(x) for x in row] for row in r]
        r = arb_mat([[_ball(x) for x in row] for row in rows])
    if all(rows[i][j]==0 for i in range(n) for j in range(i)) or all(
            rows[i][j]==0 for i in range(n) for j in range(i+1,n)):
        require(all(rows[i][i]!=0 for i in range(n)), 'singular exact R')
    else:
        require(fmpq_mat([[_rational(x) for x in row] for row in rows]).det()!=0, 'singular exact R')
    return r


def congruence(blocks, r, *, cross_is_primed=False, metric=None, bits=BITS):
    """Use invertible diag(R,I), optionally consuming C=R^T B.

    The output metric is positive definite when the input metric is positive
    definite. The omitted input metric means the original coordinate identity.
    Exact input coefficients are retained and matrix products round outward.
    """
    with ctx.workprec(_checked_bits(bits)):
        return _congruence(blocks,r,cross_is_primed,metric)


def _congruence(blocks, r, cross_is_primed, metric):
    h = _validated(blocks)
    n,m = h.cross.nrows(),h.cross.ncols()
    r = _check_r(r,n)
    original_metric = Blocks(_identity(n),arb_mat(n,m),_identity(m)) if metric is None else _validated(metric)
    require(original_metric.cross.nrows()==n and original_metric.cross.ncols()==m, 'original metric dimensions')
    adjoint = r.transpose()
    return (
        Blocks(_sym(adjoint*h.leading*r),h.cross if cross_is_primed else adjoint*h.cross,h.trailing),
        Blocks(_sym(adjoint*original_metric.leading*r),adjoint*original_metric.cross,original_metric.trailing),
    )


def legacy_shifted_slack(s, d, gamma0, gamma1, shift=CANDIDATE_SHIFT):
    """Exact consequence of the V120/V122 spectral comparison premises."""
    s,d,gamma0,gamma1,shift = map(F,(s,d,gamma0,gamma1,shift))
    require(0<s<=d and gamma0>0 and 0<=shift<gamma1, 'historical shifted Schur premises')
    multiplier = max(F(0),gamma0/(gamma1-shift)-1)
    return s-shift-multiplier*(d-s)


def _gershgorin(a):
    return min((a[i,i]-sum((abs(a[i,j]).upper() for j in range(a.nrows()) if j!=i),arb(0))).lower()
               for i in range(a.nrows()))


def _frobenius(a):
    return sum((abs(x).upper()**2 for x in a.entries()),arb(0)).sqrt().upper()


def _absolute_row_bound(a):
    return max(sum((abs(a[i,j]).upper() for j in range(a.ncols())),arb(0)).upper()
               for i in range(a.nrows()))


def comparison_bound(candidate, reference, *, bits=BITS):
    """Bound a signed candidate/reference difference in the same coordinates."""
    with ctx.workprec(_checked_bits(bits)):
        x,y = _validated(candidate),_validated(reference)
        require(x.cross.nrows()==y.cross.nrows() and x.cross.ncols()==y.cross.ncols(),
                'candidate/reference dimensions')
        a,c,d = x.leading-y.leading,x.cross-y.cross,x.trailing-y.trailing
        a_norm,d_norm = _absolute_row_bound(a),_absolute_row_bound(d)
        c_norm = min(_frobenius(c),(_absolute_row_bound(c)*_absolute_row_bound(c.transpose())).sqrt().upper())
        error = (max(a_norm,d_norm)+c_norm).upper()
        return {'leading_norm_upper_dyadic':_dyadic(a_norm),'cross_norm_upper_dyadic':_dyadic(c_norm),
                'trailing_norm_upper_dyadic':_dyadic(d_norm),'coordinate_operator_error_upper_dyadic':_dyadic(error),
                'strictly_within_historical_reserve':bool(error<_ball(HISTORIC_RESERVE))}


def _positive_floor(a):
    row = _gershgorin(a)
    if row>0:
        return row,'Gershgorin'
    # A positive directed Cholesky applies simultaneously to all symmetric
    # point matrices in the box. Its inverse gives an absolute lower floor.
    n = a.nrows()
    lower = arb_mat(n,n)
    for i in range(n):
        pivot = a[i,i]-sum((lower[i,k]**2 for k in range(i)),arb(0))
        if not pivot>0:
            return None,'unresolved interval Cholesky pivot'
        lower[i,i] = pivot.sqrt()
        for j in range(i+1,n):
            lower[j,i] = (a[j,i]-sum((lower[i,k]*lower[j,k] for k in range(i)),arb(0)))/lower[i,i]
    try:
        inverse = lower.solve(_identity(n))
    except (ZeroDivisionError,ValueError):
        return None,'unresolved interval Cholesky solve'
    norm = _frobenius(inverse)
    bound = (1/norm**2).lower()
    if not bound.is_finite() or not bound>0:
        return None,'unresolved Cholesky norm floor'
    return bound,'directed Cholesky and inverse Frobenius bound'


def _proposal_hash(y):
    rows = [[_dyadic(y[i,j]) for j in range(y.ncols())] for i in range(y.nrows())]
    return sha256(json.dumps(rows,separators=(',',':')).encode('ascii')).hexdigest()


def _shifted(blocks, shift, debit, metric):
    h = _validated(blocks)
    n,m = h.cross.nrows(),h.cross.ncols()
    gram = Blocks(_identity(n),arb_mat(n,m),_identity(m)) if metric is None else _validated(metric)
    require(gram.cross.nrows()==n and gram.cross.ncols()==m, 'shift metric dimensions')
    t,e = _ball(shift),_ball(debit)
    return Blocks(_sym(h.leading-t*gram.leading-e*_identity(n)), h.cross-t*gram.cross,
                  _sym(h.trailing-t*gram.trailing-e*_identity(m)))


def certify_shifted(blocks, shift, *, metric=None, debit=F(0), y=None, bits=BITS):
    """Check H−shift·G−debit·I via a directed residual Schur bound.

    The common debit is an operator-norm loss in the supplied coordinates.
    The result concerns only the enclosed input. Archive identity and
    complete one-time debit accounting belong to the calling stage. With G
    supplied this is a form inequality. A physical spectral floor requires
    a separately admissible positive definite physical metric and basis.
    """
    shift,debit = F(shift),F(debit)
    require(shift>=0 and debit>=0, 'nonnegative shift and debit')
    report = {'shift_exact':str(shift),'coordinate_debit_exact':str(debit),'bits':bits,
              'metric':'supplied' if metric is not None else 'coordinate identity',
              'status':'inconclusive','stage':'shifted leading block'}
    with ctx.workprec(_checked_bits(bits)):
        shifted = _shifted(blocks,shift,debit,metric)
        a,c,d = shifted.leading,shifted.cross,shifted.trailing
        floor,method = _positive_floor(a)
        report['leading_method'] = method
        if floor is None:
            return report
        report.update({'leading_floor_lower_dyadic':_dyadic(floor),'stage':'fixed dyadic solve'})
        if y is None:
            try:
                y = a.mid().solve(c.mid()).mid()
            except (ZeroDivisionError,ValueError):
                return report
        require(y.nrows()==c.nrows() and y.ncols()==c.ncols()
                and all(x.is_finite() and x.is_exact() and x.bits()<=bits for x in y.entries()),
                'matching fixed dyadic Y at declared precision')
        ay = a*y
        residual = c-ay
        cross = c.transpose()*y
        schur = _sym(d-cross-cross.transpose()+y.transpose()*ay-(residual.transpose()*residual)/floor)
        residual_norm = _frobenius(residual)
        schur_floor,schur_method = _positive_floor(schur)
        report.update({'stage':'shifted residual Schur','dyadic_y_sha256':_proposal_hash(y),
                       'residual_norm_upper_dyadic':_dyadic(residual_norm),'schur_method':schur_method})
        if schur_floor is None:
            return report
        # ||A^-1 C|| ≤ ||Y||+||residual||/floor. Completing the square then
        # gives an additional Euclidean floor above the requested shift.
        coupling = (_frobenius(y)+residual_norm/floor).upper()
        extra = (min(floor,schur_floor)/(1+coupling)**2).lower()
        if not extra>0:
            return report
        report.update({'status':'certified','stage':'complete',
                       'shifted_schur_floor_lower_dyadic':_dyadic(schur_floor),
                       'extra_coordinate_slack_lower_dyadic':_dyadic(extra)})
        return report
