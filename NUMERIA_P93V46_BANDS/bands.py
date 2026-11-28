"""Rational bounds for seven bands, with outward rounding only."""
from fractions import Fraction as F
from math import factorial
import json
A_UP=F(1386294361119891,10**15)
A_LO=F(1386294361119890,10**15)
WIDTH=F('69314718055994530941723212145817656807550013436025525412068000949339362197/50000000000000000000000000000000000000000000000000000000000000000000000000')
EDGES=(0,500,1000,2000,3000,4000,4250,4500)
# The first four very small bounds are rounded up to keep denominators manageable.
CANDIDATES={
    3137:(F(111,1000),tuple(map(F,('18.049','8.941','4.294','2.639','1.662','1.433','1.131'))),(F(1,10**1000),)*4+(F(1,10**218),F(1,10**82),F(9,10**5)),F(36,100000)),
    3150:(F(1183,10000),tuple(map(F,('18.124','8.979','4.313','2.653','1.677','1.450','1.162'))),(F(1,10**1000),)*4+(F(1,10**229),F(1,10**90),F(8,10**8)),F(4,10**7)),
}
WEIGHTS=(F(1,1024),)*6+(1-6*F(1,1024)-2*F(1,9),F(1,9),F(1,9))

def check(ok,msg):
    if not ok: raise ArithmeticError(msg)

def up(x,bits=192):
    if not x: return F(0)
    check(x>0,'nonnegative bound expected')
    e=x.numerator.bit_length()-x.denominator.bit_length()-bits
    q=F(2)**e
    y=x/q
    return (-(-y.numerator//y.denominator))*q

def expup(x):
    check(x>=0,'nonnegative exponent expected')
    k=0
    while x>1: x/=2; k+=1
    # On [0,1], omitted terms after degree 32 have ratio <=1/34.
    v=up(sum((x**j/factorial(j) for j in range(33)),F(0)) + x**33/factorial(33)*F(34,33))
    for _ in range(k): v=up(v*v)
    return v

def band_bound(n,p,l,r,rho):
    check(0<=l<r<=4500 and rho>1 and p in (0,1),'invalid band')
    d=rho-1/rho
    b=F(1) if not l else min(F(1),F(22,7)/(4*A_LO*l*d))
    return 2*rho**(-4*n-2*p)*expup(A_UP*r*d)*b/(d*(1-rho**-4))

def candidate(N):
    MU,RHO,G,old_g=CANDIDATES[N]
    check(A_LO<WIDTH<A_UP,'width enclosure')
    check(sum(WEIGHTS)==1 and min(WEIGHTS)>0,'weights')
    rows=[]
    for i,(l,r,rho,g) in enumerate(zip(EDGES,EDGES[1:],RHO,G)):
        check(band_bound(N,0,l,r,rho)<g,f'band {i} failed')
        coeff=19**2*g/WEIGHTS[i]/MU
        rows.append(dict(left=l,right=r,rho=str(rho),g_upper=str(g),young_weight=str(WEIGHTS[i]),schur_gram_coefficient_upper=str(coeff)))
    unweighted=9*19**2*G[-1]/MU
    weighted=19**2*G[-1]/WEIGHTS[6]/MU
    check(all(19**2*g/w/MU<=weighted for g,w in zip(G,WEIGHTS)), 'dominant band')
    return dict(inner_split=N,outer_split=3309,tail_floor=str(MU),bands=rows,pole_weight=str(WEIGHTS[7]),edge_weight=str(WEIGHTS[8]),max_weighted_gram_coefficient=str(weighted),max_unweighted_gram_coefficient=str(unweighted),max_uniform_old_coefficient=str(9*19**2*old_g/MU),weighted_to_unweighted_ratio=str(weighted/unweighted))

def run():
    return dict(schema='NUMERIA.P93V46.BANDS.1',scope='rational band concentration bounds; inner floor inherited from V45; no matrix positivity assertion',candidates=[candidate(n) for n in CANDIDATES],crossing_certified=False)
if __name__=='__main__': print(json.dumps(run(),indent=2))
