"""V186-R2: exact interval residual-Schur certificate; real symmetric inputs.
Conditional on authenticated common metric, operator difference and prior floor.
"""
import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

try:
    from verify_physical_transfer import need, q, matrix, symmetric, lower, subtract, scale, pt
except ModuleNotFoundError:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'NUMERIA_P93V186R1'))
    from verify_physical_transfer import need, q, matrix, symmetric, lower, subtract, scale, pt

ZERO = (F(0), F(0))

def add(a,b):
    return (a[0]+b[0],a[1]+b[1])

def mul(a,b):
    v = [x*y for x in a for y in b]
    return min(v),max(v)

def square(a):
    lo,hi=a
    return (F(0) if lo<=0<=hi else min(lo*lo,hi*hi),max(lo*lo,hi*hi))

def divpos(a,b):
    need(b[0]>0,'nonpositive divisor')
    return mul(a,(1/b[1],1/b[0]))

def total(v):
    lo=hi=F(0)
    for a,b in v:
        lo+=a; hi+=b
    return lo,hi

def transpose(a):
    return list(map(list,zip(*a)))

def product(a,b):
    return [[total(mul(x,y) for x,y in zip(row,col,strict=True))
             for col in transpose(b)] for row in a]

def diff(a,b):
    return [[subtract(x,y) for x,y in zip(r,s,strict=True)] for r,s in zip(a,b,strict=True)]

def shifted(a,s):
    return [[subtract(v,(s,s)) if i==j else v for j,v in enumerate(row)] for i,row in enumerate(a)]

def ldl(a):
    """Universal strict SPD test by interval elimination, no pivoting."""
    a=[row[:] for row in symmetric([row[:] for row in a])]
    piv=[]
    for k in range(len(a)):
        d=a[k][k]
        if d[0]<=0:
            return False,piv,d[0]
        piv.append(d[0])
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                u=square(a[i][k]) if i==j else mul(a[i][k],a[j][k])
                a[i][j]=a[j][i]=subtract(a[i][j],divpos(u,d))
    return True,piv,None

def positive(a):
    g=lower(a)
    if g>0: return True,'gershgorin',g
    ok,piv,bad=ldl(a)
    return ok,'interval_ldl',min(piv) if ok else bad

def gram(z):
    cols=transpose(z)
    return [[total(square(a) if i==j else mul(a,b) for a,b in zip(x,y,strict=True))
             for j,y in enumerate(cols)] for i,x in enumerate(cols)]

def gate(raw):
    n,m=len(raw['A']),len(raw['G'])
    A=symmetric(matrix(raw['A'],n,n)); B=symmetric(matrix(raw['B'],m,m))
    G=symmetric(matrix(raw['G'],m,m)); C=matrix(raw['C'],n,m)
    h,delta,p=map(q,(raw['h'],raw['delta'],raw['p']))
    need(h>0 and delta>=0 and p>0,'invalid h, delta, or p')
    need(len(raw['X'])==n and all(len(row)==m for row in raw['X']),'X shape')
    X=[[(q(v),q(v)) for v in row] for row in raw['X']]
    P=[[subtract((delta,delta) if i==j else ZERO,A[i][j]) for j in range(n)] for i in range(n)]
    Q=[[subtract(scale(delta,G[i][j]),B[i][j]) for j in range(m)] for i in range(m)]
    g_ok,g_method,g_diag=positive(G)
    if lower(P)>=p:
        p_ok,p_method,p_diag=True,'gershgorin',lower(P)
    else:
        p_ok,p_method,p_diag=positive(shifted(P,p))
    out=dict(metric_positive=g_ok,metric_method=g_method,metric_diagnostic=str(g_diag),
             head_floor_certified=p_ok,head_method=p_method,head_diagnostic=str(p_diag),
             requested_p=str(p),conditional_gate=False,conditional_positive=False,
             transferred_floor_candidate=str(h-delta),historical_assembly_authenticated=False,
             head650_release=False,crossing_certified=False,RH_certified=False)
    if not (g_ok and p_ok): return out
    Z=diff(C,product(P,X))
    # S=Q-X^T C-Z^T X, exact symmetric expression; retain interval inclusion.
    S=symmetric(diff(diff(Q,product(transpose(X),C)),product(transpose(Z),X)))
    K=symmetric(diff(S,[[scale(1/p,v) for v in row] for row in gram(Z)]))
    k_lower=lower(K)
    if k_lower>=0: ok,method,diag=True,'gershgorin',k_lower
    else: ok,method,diag=positive(K)
    out.update(conditional_gate=ok,conditional_positive=ok and h>delta,
               schur_method=method,schur_diagnostic=str(diag),
               residual_exact_zero=all(v==ZERO for row in Z for v in row),
               schur_enclosure=[[[str(a),str(b)] for a,b in row] for row in K])
    return out


def example(P,Q,C,X,p='1',G=None,h='2',delta='1'):
    n,m=len(P),len(Q); d=F(delta)
    if G is None: G=[[int(i==j) for j in range(m)] for i in range(m)]
    return dict(A=[[pt(d*int(i==j)-F(P[i][j])) for j in range(n)] for i in range(n)],
                B=[[pt(d*F(G[i][j])-F(Q[i][j])) for j in range(m)] for i in range(m)],
                C=[[pt(v) for v in row] for row in C],G=[[pt(v) for v in row] for row in G],
                X=[[str(v) for v in row] for row in X],p=p,h=h,delta=delta)


def selftest():
    from verify_physical_transfer import gate as scalar
    checks=[]
    def check(ok,name):
        need(ok,name); checks.append(name)
    a=example([[1,0],[0,100]],[[2,0],[0,2]],[[1,0],[0,10]],[[1,0],[0,F(1,10)]])
    r=gate(a)
    check(not scalar(a)['conditional_gate'] and r['conditional_positive'],'anisotropic improvement')
    check(r['residual_exact_zero'] and r['schur_enclosure']==[[['1','1'],['0','0']],[['0','0'],['1','1']]],'exact Schur matrix')
    check(gate(example([[2]],[[2]],[[1]],[[0]]))['conditional_positive'],'nonzero residual accepted')
    check(not gate(example([[1]],[[0]],[[1]],[[1]]))['conditional_gate'],'indefinite rejected with exact X')
    check(not gate(example([[1]],[[0]],[[1]],[[100]]))['conditional_gate'],'indefinite rejected with bad X')
    check(not gate(example([[1]],[[3]],[[1]],[[1]],p='2'))['head_floor_certified'],'false head floor rejected')
    check(not gate(example([[1]],[[3]],[[1]],[[1]],G=[[0]]))['metric_positive'],'singular G rejected')
    b=example([[1,2],[2,5]],[[2]],[[0],[0]],[[0],[0]],p='1/10')
    check(gate(b)['head_method']=='interval_ldl' and gate(b)['conditional_positive'],'head LDL fallback')
    b=example([[1]],[[1,2],[2,5]],[[0,0]],[[0,0]])
    check(gate(b)['schur_method']=='interval_ldl' and gate(b)['conditional_positive'],'Schur LDL fallback')
    b=example([[1]],[[1]],[[1]],[[1]])
    check(gate(b)['conditional_gate'],'semidefinite boundary by Gershgorin')
    b['h']='1'; check(not gate(b)['conditional_positive'],'zero transferred floor not positive')
    b=example([[2]],[[2]],[[1]],[[F(1,2)]])
    b['C']=[[['9/10','11/10']]]
    check(gate(b)['conditional_positive'] and not gate(b)['residual_exact_zero'],'nonpoint intervals')
    b['C']=[[['-3','3']]]; check(not gate(b)['conditional_gate'],'wide interval rejected')
    b=example([[1]],[[1]],[[0]],[[0]]); b['X']=[[0.5]]
    try: gate(b)
    except ValueError: check(True,'float witness rejected')
    else: raise ValueError('float witness accepted')
    b=example([[1]],[[1]],[[0]],[[0]]); b['X']=[]
    try: gate(b)
    except ValueError: check(True,'wrong witness shape rejected')
    else: raise ValueError('wrong witness shape accepted')
    b=example([[1,0],[0,1]],[[1]],[[0],[0]],[[0],[0]]); b['A'][0][1]=['1','1']
    try: gate(b)
    except ValueError: check(True,'inconsistent symmetry rejected')
    else: raise ValueError('inconsistent symmetry accepted')
    for name in checks: print('PASS:',name)
    print(f'{len(checks)}/{len(checks)} exact rational regression checks passed; historical assembly not certified')

if __name__=='__main__':
    if len(sys.argv)==2 and sys.argv[1]=='--selftest': selftest()
    elif len(sys.argv)==2:
        raw=Path(sys.argv[1]).read_bytes(); result=gate(json.loads(raw))
        result['input_sha256']=sha256(raw).hexdigest()
        print(json.dumps(result,sort_keys=True,indent=2))
    else: raise SystemExit('usage: verify_schur_transfer.py --selftest | input.json')
