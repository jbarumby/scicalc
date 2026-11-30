"""Directed integer trace bounds, conditional on the historical Bessel lemma."""
from fractions import Fraction as F
from functools import lru_cache
import json
from NUMERIA_P93V57.budget import A, AL, W, up, check
BITS=16384
S=1<<BITS
PI_LO=F(157,50)
def ceildiv(a,b):return -(-a//b)
@lru_cache(None)
def bessel_upper(n,x):
    a,b=x.numerator,x.denominator
    pl=ph=S
    for j in range(1,n+1):
        den=b*(2*j+1)
        pl=pl*a//den;ph=ceildiv(ph*a,den)
    tl=th=S;sl=sh=S
    for k in range(1,30000):
        den=2*b*b*k*(2*n+2*k+1)
        tl=tl*a*a//den;th=ceildiv(th*a*a,den)
        if k%2:sl-=th;sh-=tl
        else:sl+=tl;sh+=th
        nxt=2*b*b*(k+1)*(2*n+2*(k+1)+1)
        if 2*a*a<nxt and th<=4:
            rem=ceildiv(th*a*a,nxt);sl-=rem;sh+=rem;break
    else:raise ArithmeticError('series failed')
    check(0<sl<=sh,'positive enclosure')
    return F(ceildiv(ph*sh,1<<(2*BITS-160)),1<<160),k

def trace(n,l,r,q):
    d=2*n;x=A*r
    check(0<q<1 and x<d and (2*d+3)/x-q>=1/q,'ratio invariant')
    check(F(2*d+3,2*d+1)*q*q<1,'odd dominated')
    j,terms=bessel_upper(d,x);z=q**4
    norm=(2*d+1)/(1-z)+4*z/(1-z)**2
    rate=2*AL*(d/x-q)
    check(rate>0,'derivative rate')
    g=up(2*A/PI_LO*j*j*norm*min(F(r-l),1/rate))
    return g,terms

def ratio(n,r):
    for k in range(1,1000):
        q=F(k,1000);d=2*n;x=A*r
        if x<d and (2*d+3)/x-q>=1/q and F(2*d+3,2*d+1)*q*q<1:return q
    raise ArithmeticError('no ratio')

def run():
    rows=[]
    for n in (3190,3195,3200,3205,3210,3220,3230):
        q=ratio(n,4500);g,k=trace(n,0,4500,q)
        passed=F(51,100)-19*g-F(1,10**64)>F(1,2)
        rows.append(dict(N=n,q=str(q),g_upper=str(g),g_display=float(g),series_terms=k,floor_half=passed,last_band_coefficient_display=float(19**2*g/(W[6]*F(1,2)))))
    return dict(schema='NUMERIA.P93V59.TRACE.1',scope='conditional on V58 spectral/localization and historical Bessel proof; no head certificate',rows=rows,crossing_certified=False)
if __name__=='__main__':print(json.dumps(run(),indent=2))
