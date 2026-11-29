"""Directed small Schur gate for H-w C C^T; no inverse assumed exact."""
from flint import arb,arb_mat
from NUMERIA_P93V40.directional_join import _symmetric,_preconditioner,_gershgorin
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V40.transfer import dyadic

def rank_gate(H,C,w):
    n,r=H.nrows(),C.ncols()
    if n!=H.ncols() or C.nrows()!=n or not 0<r<=n or not w>0:
        raise ValueError('invalid low rank update')
    H=_symmetric(H)
    if not all(v.is_finite() for v in H.entries()+C.entries()):
        raise ValueError('nonfinite inputs')
    R,pivot=_preconditioner(H)
    if R is None:
        return {'status':'inconclusive_base_proposal','pivot':pivot}
    if not all(R[i,j].is_exact() and (i<=j or R[i,j].is_zero()) for i in range(n) for j in range(n)):
        raise ArithmeticError('nonexact triangular proposal')
    G=_symmetric(R.transpose()*(H*R))
    alpha=_gershgorin(G)
    if not alpha>0:
        return {'status':'inconclusive_base_bounds','base_lower_dyadic':dyadic(alpha)}
    F=R.transpose()*C
    X=G.mid().solve(F.mid()).mid()
    if not all(v.is_exact() for v in X.entries()):
        raise ArithmeticError('solve proposal must be exact')
    GX=G*X
    E=F-GX
    Q=_symmetric(X.transpose()*F+F.transpose()*X-X.transpose()*GX+(E.transpose()*E)*(1/alpha))
    small=arb_mat(r,r)
    for i in range(r):small[i,i]=1
    small=_symmetric(small-Q*w)
    checked=certify_by_congruence(small,[r],0,absolute_bound=True)
    return {'status':'certified' if checked['status']=='certified' else 'inconclusive_rank_gate',
            'rank':r,'base_dimension':n,'base_scaled_floor_lower_dyadic':dyadic(alpha),
            'residual_frobenius_squared_upper_dyadic':dyadic(sum((abs(e).upper()**2 for e in E.entries()),arb(0)).upper()),
            'small_gate':checked}
