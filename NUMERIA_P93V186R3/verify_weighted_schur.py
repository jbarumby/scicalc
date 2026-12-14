"""V186-R3: exact factored Loewner majorant for inverse residuals (real symmetric)."""
import json, sys
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
try:
    import verify_schur_transfer as r2
except ModuleNotFoundError:
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'NUMERIA_P93V186R2'))
    import verify_schur_transfer as r2
from verify_physical_transfer import need,q,matrix,symmetric,lower,subtract,scale
ZERO=r2.ZERO

def point(x): return (x,x)

def mm(a,b):
    """Interval product, skipping only exactly zero factors."""
    out=[[ZERO]*len(b[0]) for _ in a]
    for i,row in enumerate(a):
        for k,x in enumerate(row):
            if x==ZERO: continue
            for j,y in enumerate(b[k]):
                if y!=ZERO: out[i][j]=r2.add(out[i][j],r2.mul(x,y))
    return out

def psd(a):
    g=lower(a)
    return (True,'gershgorin',g) if g>=0 else r2.positive(a)

def gate(raw):
    n,m=len(raw['A']),len(raw['G'])
    A=symmetric(matrix(raw['A'],n,n)); B=symmetric(matrix(raw['B'],m,m))
    G=symmetric(matrix(raw['G'],m,m)); C=matrix(raw['C'],n,m)
    h,delta=map(q,(raw['h'],raw['delta']))
    need(h>0 and delta>=0,'invalid floor/debit')
    need(len(raw['X'])==n and all(len(row)==m for row in raw['X']),'X shape')
    X=[[point(q(v)) for v in row] for row in raw['X']]
    d=list(map(q,raw['d'])); need(len(d)==n and all(v>0 for v in d),'positive D weights required')
    # Optional exact unit lower triangular factor in sparse rows: [column,value].
    rows=raw.get('L_strict_lower',[[] for _ in range(n)])
    need(len(rows)==n,'L shape'); L=[]
    for i,row in enumerate(rows):
        entries={}
        for j,v in row:
            need(type(j)==int and 0<=j<i and j not in entries,'invalid L index')
            entries[j]=q(v)
        entries[i]=F(1); L.append({j:v for j,v in entries.items() if v})
    P=[[subtract(point(delta) if i==j else ZERO,A[i][j]) for j in range(n)] for i in range(n)]
    Q=[[subtract(scale(delta,G[i][j]),B[i][j]) for j in range(m)] for i in range(m)]
    # D=L diag(d) L^T, computed exactly by sparse row inner products.
    V=[]
    for i in range(n):
        row=[]
        for j in range(n):
            x,y=(L[i],L[j]) if len(L[i])<=len(L[j]) else (L[j],L[i])
            dij=sum((v*d[k]*y[k] for k,v in x.items() if k in y),F(0))
            row.append(subtract(P[i][j],point(dij)))
        V.append(row)
    g_ok,g_method,g_diag=r2.positive(G)
    d_ok,d_method,d_diag=psd(V)
    out=dict(metric_positive=g_ok,metric_method=g_method,metric_diagnostic=str(g_diag),
             majorant_certified=d_ok,majorant_method=d_method,majorant_diagnostic=str(d_diag),
             conditional_gate=False,conditional_positive=False,transferred_floor_candidate=str(h-delta),
             historical_assembly_authenticated=False,head650_release=False,crossing_certified=False,RH_certified=False)
    if not(g_ok and d_ok): return out
    Z=r2.diff(C,mm(P,X))
    Y=[]
    for i,row in enumerate(Z):
        Y.append([subtract(v,r2.total(r2.mul(point(w),Y[k][j]) for k,w in L[i].items() if k<i)) for j,v in enumerate(row)])
    # Y=L^-1 Z. Weighted Gram is enclosed directly; diagonal squares exploit sign.
    H=[[r2.total(scale(1/d[k],r2.square(Y[k][i]) if i==j else r2.mul(Y[k][i],Y[k][j]))
                 for k in range(n) if Y[k][i]!=ZERO and Y[k][j]!=ZERO) for j in range(m)] for i in range(m)]
    S=symmetric(r2.diff(r2.diff(Q,mm(r2.transpose(X),C)),mm(r2.transpose(Z),X)))
    K=symmetric(r2.diff(S,H)); ok,method,diag=psd(K)
    out.update(conditional_gate=ok,conditional_positive=ok and h>delta,schur_method=method,
               schur_diagnostic=str(diag),schur_enclosure=[[[str(a),str(b)] for a,b in row] for row in K],
               residual_weighted_gram=[[[str(a),str(b)] for a,b in row] for row in H])
    return out

def example(P,Q,C,X,d,L=None,**kw):
    a=r2.example(P,Q,C,X,**kw); a['d']=list(map(str,d))
    if L is not None: a['L_strict_lower']=L
    return a

def selftest():
    from itertools import product,combinations
    import random
    checks=[]
    def ck(b,name): need(b,name); checks.append(name)
    a=example([[1,0],[0,100]],[[2]],[[0],[10]],[[0],[0]],[1,100])
    ck(not r2.gate(a)['conditional_gate'] and gate(a)['conditional_positive'],'same X: scalar fails, weighted passes')
    ck(gate(a)['schur_enclosure']==[[['1','1']]],'weighted Schur exactly 1')
    a=example([[1,2],[2,5]],[[2]],[[1],[2]],[[0],[0]],[1,1],[[],[[0,'2']]],p='1/10')
    ck(gate(a)['conditional_positive'] and gate(a)['schur_enclosure']==[[['1','1']]],'non-diagonal factored exact D')
    a['d']=['2','1']; ck(not gate(a)['majorant_certified'],'false majorant rejected')
    a=example([[2]],[[2]],[[1]],[[0]],[1]); a['C']=[[['9/10','11/10']]]
    ck(gate(a)['conditional_positive'],'interval residual passes')
    a['C']=[[['-3','3']]]; ck(not gate(a)['conditional_gate'],'wide residual inconclusive')
    a=example([[1]],[[0]],[[1]],[[1]],[1]); ck(not gate(a)['conditional_gate'],'indefinite rejected')
    a=example([[1]],[[1]],[[1]],[[0]],[1]); ck(gate(a)['conditional_gate'],'semidefinite boundary')
    a['h']='1'; ck(not gate(a)['conditional_positive'],'zero transferred floor')
    a=example([[1]],[[1]],[[0]],[[0]],[1],G=[[0]]); ck(not gate(a)['metric_positive'],'singular G rejected')
    for field,value in [('d',['0']),('d',[1.0]),('L_strict_lower',[[[0,'1']]]),('X',[[0.0]])]:
        a=example([[1]],[[1]],[[0]],[[0]],[1]); a[field]=value
        try: gate(a)
        except ValueError: ck(True,'reject invalid '+field)
        else: raise ValueError('accepted invalid '+field)
    # 2x2 head plus scalar Schur: independent exact inverse formula.
    rng=random.Random(18603); accepted=0
    for _ in range(256):
        u,v,w=rng.randint(1,8),rng.randint(-3,3),rng.randint(1,8)
        P=[[u,u*v],[u*v,u*v*v+w]]; c=[rng.randint(-5,5),rng.randint(-5,5)]; Q=rng.randint(-2,30)
        X=[[rng.randint(-2,2)],[rng.randint(-2,2)]]
        a=example(P,[[Q]],[[c[0]],[c[1]]],X,[u,w],[[],[[0,str(v)]]])
        z=gate(a); exact=F(Q)-F(P[1][1]*c[0]**2-2*P[0][1]*c[0]*c[1]+P[0][0]*c[1]**2,u*w)
        need(z['conditional_gate']==(exact>=0),'point disagreement')
        accepted+=z['conditional_gate']
    ck(True,f'256 independent exact inverse comparisons, {accepted} accepted')
    for name in checks: print('PASS:',name)
    print(f'{len(checks)}/{len(checks)} checks; no historical certification')

if __name__=='__main__':
    if len(sys.argv)==2 and sys.argv[1]=='--selftest': selftest()
    elif len(sys.argv)==2:
        raw=Path(sys.argv[1]).read_bytes(); out=gate(json.loads(raw)); out['input_sha256']=sha256(raw).hexdigest(); print(json.dumps(out,sort_keys=True,indent=2))
    else: raise SystemExit('usage: verify_weighted_schur.py --selftest | input.json')
