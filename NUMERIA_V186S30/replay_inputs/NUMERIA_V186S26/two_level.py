"""Two-level exact Schur: revalidate old W on current prefix, then eliminate.
A,B,D use 2^-768 intervals; W integer coefficients scaled by 2^-40.
No spectral or operator claim beyond the supplied finite interval matrix.
"""
import argparse,hashlib,json
from pathlib import Path
from fractions import Fraction as F
S=1<<768; V=1<<40
PINS20=['d0cbbca60db8a7e9050d132b1369fd49c7a856c0e1db0fd96b84bb4a4f216a94','dbd5a35f447133dabf0b961f8da1deaa5a501d5ed2201d696d3f2c8c10c6116f']
PINS24=['ad2db3419c7d4ed5ba75e67bce79cba2a9368a33e270b531b267766c93f6ba18','5bc4b06224ad3d04588cd1fe0b9ec94170e6d3874256a9a30551f5b2684110b6']
def need(ok,msg):
    if not ok:raise ArithmeticError(msg)
def digest(b):return hashlib.sha256(b).hexdigest()
def tr(A):return list(zip(*A))
def validK(K):
    n=len(K);need(n>0 and all(len(r)==n for r in K),'matrix shape');need(all(len(x)==2 and all(type(v) is int for v in x) and x[0]<=x[1] for r in K for x in r),'intervals');need(all(K[i][j]==K[j][i] for i in range(n) for j in range(i)),'symmetry')
def validW(W,n):
    need(len(W)==n and all(len(r)==n for r in W),'W shape');need(all(type(v) is int for r in W for v in r) and all(W[i][i]!=0 and all(W[i][j]==0 for j in range(i+1,n)) for i in range(n)),'W triangular invertibility')
def left(W,K):
    cols=tr(K);out=[]
    for row in W:
        nz=[(k,v) for k,v in enumerate(row) if v];line=[]
        for col in cols:
            l=u=0
            for k,v in nz:
                a,b=col[k];x,y=v*a,v*b;l+=min(x,y);u+=max(x,y)
            line.append((l,u))
        out.append(line)
    return out
def row_floor(K,W):
    validK(K);validW(W,len(K));Z=left(W,tr(left(W,K)))
    return min(Z[i][i][0]-sum(max(abs(a),abs(b)) for j,(a,b) in enumerate(r) if i!=j) for i,r in enumerate(Z))
def gram(Y):
    cols=tr(Y);n=len(cols);G=[[None]*n for _ in range(n)]
    for i,x in enumerate(cols):
        for j in range(i+1):
            l=u=0
            for (a,b),(c,d) in zip(x,cols[j],strict=True):
                if i==j:l+=0 if a<=0<=b else min(a*a,b*b);u+=max(a*a,b*b)
                else:
                    t=(a*c,a*d,b*c,b*d);l+=min(t);u+=max(t)
            G[i][j]=G[j][i]=(l,u)
    return G
def reduce(K,W):
    validK(K);n=len(W);need(0<n<len(K),'split');validW(W,n)
    A=[r[:n] for r in K[:n]];B=[r[n:] for r in K[:n]];D=[r[n:] for r in K[n:]]
    g=row_floor(A,W);need(g>0,'old witness fails on current prefix')
    G=gram(left(W,B));m=len(D)
    # With g scaled by 2^-848 and Y by 2^-808, the factor S cancels:
    # (Y*Y/g) in 2^-768 lattice is precisely G/g.
    R=[[(D[i][j][0]-(-(-G[i][j][1]//g)), D[i][j][1]-G[i][j][0]//g) for j in range(m)] for i in range(m)]
    validK(R);return R,g

def propose(K):
    import numpy as np
    X=np.array([[float(F(a+b,2*S)) for a,b in r] for r in K]);L=np.linalg.cholesky(X);W=np.linalg.solve(L,np.eye(len(K)))
    return [[int(round(W[i,j]*V)) if j<=i else 0 for j in range(len(K))] for i in range(len(K))]
def replay(root,out):
    out.mkdir(parents=True,exist_ok=True)
    for p in (0,1):
        f=root/f'NUMERIA_V186S20/WITNESS_P{p}.json';a=f.read_bytes();need(digest(a)==PINS20[p],'old pin');old=json.loads(a)
        f=root/f'NUMERIA_V186S24/WITNESS_P{p}.json';a=f.read_bytes();need(digest(a)==PINS24[p],'new pin');cur=json.loads(a)
        need(old['parity']==cur['parity']==p and old['theta']==cur['theta']=='9/10' and old['h_exact']==cur['h_exact'] and old['K_bits']==cur['K_bits']==768 and old['W_bits']==cur['W_bits']==40,'witness context')
        K=cur['K'];n=len(old['W']);need(n==75 and len(K)==150,'historical dimensions');need(all(max(K[i][j][0],old['K'][i][j][0])<=min(K[i][j][1],old['K'][i][j][1]) for i in range(n) for j in range(n)),'old prefix overlap')
        R,g=reduce(K,old['W']);W=propose(R);r=row_floor(R,W);need(r>0,'new witness fails')
        d={'schema':'NUMERIA.V186S26.TWO_LEVEL_REPLAY.1','parity':p,'prior_sha256':PINS20[p],'matrix_sha256':PINS24[p],'split':[75,75],'theta':'9/10','h_exact':cur['h_exact'],'head_floor_exact':str(F(g,S*V*V)),'schur_floor_exact':str(F(r,S*V*V)),'K_bits':768,'W_bits':40,'R':R,'W':W,'N1000_certified':False,'operator_identity_certified':False,'RH_certified':False}
        b=(json.dumps(d,sort_keys=True,separators=(',',':'))+'\n').encode();(out/f'TWO_LEVEL_P{p}.json').write_bytes(b);print(p,float(F(g,S*V*V)),float(F(r,S*V*V)),digest(b),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('out',type=Path);a=p.parse_args();replay(a.root,a.out)
