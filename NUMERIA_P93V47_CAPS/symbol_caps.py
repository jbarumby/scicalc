"""Exact rational caps for the corrected spectral multiplier; no floating-point proof."""
from fractions import Fraction as F
import json

EDGES=(0,500,1000,2000,3000,4000,4250,4500)
CAPS=tuple(map(F,('19','10.8','11.5','11.9','12.2','12.2','12.3')))

def check(ok,msg):
    if not ok: raise ArithmeticError(msg)

def log_unit(x,terms=32):
    check(1<=x<=2,'log unit')
    y=(x-1)/(x+1)
    s=2*sum((y**(2*k+1)/ (2*k+1) for k in range(terms)),F(0))
    return s,s+2*y**(2*terms+1)/((2*terms+1)*(1-y*y))

def logs(x):
    x=F(x); check(x>0,'log argument'); k=0
    while x>2: x/=2; k+=1
    while x<1: x*=2; k-=1
    l,h=log_unit(x); a,b=log_unit(F(2))
    return (l+k*a,h+k*b) if k>=0 else (l+k*b,h+k*a)

def run():
    lo,hi=F(1414213,10**6),F(1414214,10**6)
    check(lo*lo<2<hi*hi,'sqrt2')
    check(6*hi+4+1/lo<14,'derivative')
    for i in range(2001):
        x=F(i-1000,1000)
        v=min(2*lo*x**3,2*hi*x**3)+2*x*x+min(-x/lo,-x/hi)-1
        check(v-F(14,2000)>=-F(6,5),'cubic grid')
    l2=logs(2)[1]; l3=logs(3)[1]
    roots={5:F(2236067,10**6),7:F(2645751,10**6),11:F(3316624,10**6),13:F(3605551,10**6)}
    for p,r in roots.items(): check(r*r<p,'sqrt lower')
    singles=sum((2*logs(p)[1]/r for p,r in roots.items()),F(0))
    neg=F(6,5)*l2+F(11,12)*l3+singles
    check(neg<F(153,20),'prime lower floor')
    outer=9*8*18**2*F(3,10**71)
    check(outer<F(1,1000),'outer correction')
    rows=[]
    for i,(l,r,cap) in enumerate(zip(EDGES,EDGES[1:],CAPS)):
        if not l:
            check(18+outer<cap,'first band')
        else:
            low=logs(F(l)/(2*F(22,7)))[0]-2-F(2,l*l)-F(1,3*l)-10
            high=logs(F(r)/(2*F(157,50)))[1]-2+F(1,3*l)+F(1,8*l*l)+F(153,20)
            check(max(-low,high)+outer<cap,'band cap')
        rows.append({'left':l,'right':r,'cap':str(cap),'relative_squared_to_19':str(cap*cap/361)})
    return {'schema':'NUMERIA.P93V47.SYMBOL_CAPS.1','scope':'rational cap for band multiplier; historical analytical bounds required','prime_sum_lower':'-153/20','bands':rows,'crossing_certified':False}

if __name__=='__main__': print(json.dumps(run(),indent=2))
