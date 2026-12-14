"""Independent exact PSD checks on synthetic point/interval examples."""
import itertools
import random
from fractions import Fraction as F
from verify_schur_transfer import example, gate, need

def det(a):
    n=len(a)
    if n==0: return F(1)
    return sum((-1)**j*a[0][j]*det([row[:j]+row[j+1:] for row in a[1:]]) for j in range(n))

def psd(a):
    return all(det([[a[i][j] for j in ix] for i in ix])>=0
               for k in range(1,len(a)+1) for ix in itertools.combinations(range(len(a)),k))

def block(P,Q,C):
    return [list(map(F,row+c)) for row,c in zip(P,C)] + [list(map(F,[C[i][j] for i in range(len(P))]+row)) for j,row in enumerate(Q)]

rng=random.Random(18602)
accepted=0
for t in range(256):
    P=[[rng.randint(1,10),0],[0,rng.randint(1,10)]]
    Q=[[rng.randint(-2,10),rng.randint(-3,3)],[0,rng.randint(-2,10)]]; Q[1][0]=Q[0][1]
    C=[[rng.randint(-4,4) for j in range(2)] for i in range(2)]
    X=[[F(C[i][j],P[i][i]) for j in range(2)] for i in range(2)]
    result=gate(example(P,Q,C,X,p=str(min(P[0][0],P[1][1]))))
    if result['conditional_gate']:
        need(psd(block(P,Q,C)),f'unsound point {t}'); accepted+=1
print(f'256 exact point cases; {accepted} accepted; 0 false positives')
# Four independent uncertain cross entries, all 16 corners. PSD is convex in C.
P=[[2,0],[0,4]]; Q=[[5,0],[0,5]]; C=[[1,1],[1,1]]
a=example(P,Q,C,[[F(1,2),F(1,2)],[F(1,4),F(1,4)]],p='2')
a['C']=[[['9/10','11/10'] for _ in range(2)] for _ in range(2)]
need(gate(a)['conditional_gate'],'interval gate unexpectedly inconclusive')
for vals in itertools.product([F(9,10),F(11,10)],repeat=4):
    need(psd(block(P,Q,[list(vals[:2]),list(vals[2:])])),'bad interval corner')
print('16 interval corners checked by all principal minors; 0 false positives')
