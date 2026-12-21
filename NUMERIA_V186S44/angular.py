"""Directional angular Gram with shared directed Hurwitz values."""
from fractions import Fraction as F
from math import comb

from flint import arb,arb_mat
from NUMERIA_V186S31.certify import ball
from NUMERIA_V186S41.angular import moment_upper_matrix


def moments(first,degree,terms):
    scale=first*(first+1)
    sums=[arb(0)]*(degree+1)
    for n in range(first,first+2*terms,2):
        lam=n*(n+1)
        weight=arb(2*n+1)/(lam*lam)
        ratio=arb(scale)/lam
        for j in range(degree+1):
            sums[j]+=weight
            weight*=ratio
    stop=first+2*terms
    last=stop*(stop+1)
    left,right=arb(first)/2,arb(first+1)/2
    paired=[arb(h+1).zeta(left)+(-1)**h*arb(h+1).zeta(right) for h in range(1,degree+2)]
    values=[]
    for j,b in enumerate(sums):
        p=j+1
        power=scale**j
        lo=F(power,2*p*last**p)
        hi=lo+F((2*stop+1)*power,last**(p+1))
        coarse=(b+ball(lo)).lower().union((b+ball(hi)).upper())
        analytic=arb(0)
        for h in range(1,p+1):
            c=(-1)**(p-h)*comb(2*p-h-1,p-h)
            analytic+=ball(F(h*c,p*2**(h+1)))*paired[h-1]
        analytic*=power
        if not analytic.overlaps(coarse):
            raise ArithmeticError("Hurwitz and rational moment bounds disagree")
        value=coarse.intersection(analytic)
        if not value.is_finite() or not value>0:
            raise ArithmeticError("invalid directed Hankel moment")
        values.append(value)
    return values,scale


def directional(modes,first,rank,eta=F(1,64),terms=128):
    if not (first>=1 and rank>=1 and terms>=1 and eta>0 and len(set(modes))==len(modes)
            and modes and all(0<=m<first and m%2==first%2 for m in modes)):
        raise ValueError("angular separation and positive Hankel parameters required")
    vals,scale=moments(first,2*rank,terms)
    ratios=[F(m*(m+1),scale) for m in modes]
    den=ball((1-max(ratios))**2)
    n=len(modes)
    V=arb_mat(n,rank,[arb(2*m+1).sqrt()*ball(x**j) for m,x in zip(modes,ratios,strict=True)
                      for j in range(rank)])
    y=ball(eta)
    G=(1+y)*(V*moment_upper_matrix(vals,rank)*V.transpose())
    trace_factor=min(vals[-1].upper(),vals[0].upper())*sum(2*m+1 for m in modes)
    for j,x in enumerate(ratios):
        diag=(trace_factor*ball(x**(2*rank))/den).upper()
        G[j,j]+=(1+1/y)*diag
    return G
