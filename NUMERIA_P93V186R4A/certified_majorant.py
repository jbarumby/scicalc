"""V186-R4A: exact spectral bound and automatic factor-coordinate certificate."""
import json, sys
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
try:
    import verify_weighted_schur as r3
except ModuleNotFoundError:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'NUMERIA_P93V186R3'))
    import verify_weighted_schur as r3
from verify_physical_transfer import need, q, matrix, symmetric, subtract, ab, scale
import verify_schur_transfer as r2


def ceil_dyadic(x, bits):
    y = x * (1 << bits)
    return F(-(-y.numerator // y.denominator), 1 << bits)


def gram_lower(L, bits=256):
    """Guaranteed lambda_min(LL^T) lower bound, not an LDL pivot."""
    n = len(L)
    need(n > 0 and all(len(row)==i+1 and row[i]==1 for i,row in enumerate(L)), 'unit lower factor required')
    b, c = [F(0)]*n, [F(0)]*n
    for i in range(n):
        b[i] = ceil_dyadic(1+sum(abs(L[i][j])*b[j] for j in range(i)), bits)
    for i in range(n-1,-1,-1):
        c[i] = ceil_dyadic(1+sum(abs(L[j][i])*c[j] for j in range(i+1,n)), bits)
    return 1/(max(b)*max(c))


def midpoint_ldl(P):
    n=len(P); L=[]; d=[]
    for i in range(n):
        row=[]
        for j in range(i):
            row.append(((P[i][j][0]+P[i][j][1])/2-sum(row[k]*d[k]*L[j][k] for k in range(j)))/d[j])
        v=(P[i][i][0]+P[i][i][1])/2-sum(row[k]**2*d[k] for k in range(i))
        if v<=0: return None
        row.append(F(1)); L.append(row); d.append(v)
    return L


def forward(L, A):
    Y=[]
    for i,row in enumerate(A):
        Y.append([subtract(v,r2.total(r2.mul((L[i][k],L[i][k]),Y[k][j]) for k in range(i) if L[i][k])) for j,v in enumerate(row)])
    return Y


def weights(P,L):
    # W = L^-1 P L^-T, no inverse formed.
    W=symmetric(r2.transpose(forward(L,r2.transpose(forward(L,P)))))
    lo=[]; hi=[]
    for i,row in enumerate(W):
        r=sum(ab(v) for j,v in enumerate(row) if j!=i)
        lo.append(row[i][0]-r); hi.append(row[i][1]+r)
    return lo,hi,W


def gate(raw):
    n,m=len(raw['A']),len(raw['G']); delta=q(raw['delta']); h=q(raw['h'])
    need(h>0 and delta>=0,'invalid floor/debit')
    A=symmetric(matrix(raw['A'],n,n)); G=symmetric(matrix(raw['G'],m,m))
    B=symmetric(matrix(raw['B'],m,m)); C=matrix(raw['C'],n,m)
    need(len(raw['X'])==n and all(len(row)==m for row in raw['X']),'X shape')
    for row in raw['X']:
        for v in row: q(v)
    P=[[subtract((delta,delta) if i==j else r2.ZERO,A[i][j]) for j in range(n)] for i in range(n)]
    Q=[[subtract(scale(delta,G[i][j]),B[i][j]) for j in range(m)] for i in range(m)]
    flags=dict(historical_assembly_authenticated=False,head650_release=False,crossing_certified=False,RH_certified=False)
    out=dict(result_class='inconclusive',conditional_gate=False,conditional_positive=False,**flags)
    if not r2.positive(G)[0]: return dict(out,reason='metric_not_certified')
    L=midpoint_ldl(P)
    if L is None: return dict(out,reason='midpoint_not_spd')
    d,u,W=weights(P,L)
    if min(d)<=0: return dict(out,reason='factor_coordinate_lower_nonpositive')
    witness=dict(raw,d=list(map(str,d)),L_strict_lower=[[[j,str(v)] for j,v in enumerate(row[:-1]) if v] for row in L])
    # Independent R3 residual check in original coordinates; it can be inconclusive.
    out.update(r3.gate(witness)); out.update(flags)
    out.update(d=witness['d'],L_strict_lower=witness['L_strict_lower'],X=raw['X'],dual_weights=list(map(str,u)),factor_coordinate_bound=True)
    if out['conditional_gate']:
        out['result_class']='conditional'; return out
    # Upper Schur bound diagonal: Q - C^T Du^-1 C, Du=L diag(u)L^T >= P>0.
    # A negative diagonal upper endpoint suffices to refute this transfer inequality.
    Y=forward(L,C)
    for j in range(m):
        v=Q[j][j][1]-sum(r2.square(Y[i][j])[0]/u[i] for i in range(n))
        if v<0:
            out.update(result_class='refuted',reason='dual_upper_schur_negative_diagonal',dual_index=j,dual_schur_upper=str(v)); return out
    out['result_class']='inconclusive'; return out


if __name__=='__main__':
    raw=Path(sys.argv[1]).read_bytes(); out=gate(json.loads(raw)); out['input_sha256']=sha256(raw).hexdigest(); print(json.dumps(out,indent=2,sort_keys=True))
