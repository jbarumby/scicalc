"""Shared analytic moments and exact contact convolution."""
from math import comb

from flint import arb,arb_mat,arb_series,ctx,fmpz
from NUMERIA_V186S31.certify import ball,upper
from NUMERIA_V186S37.physical_probes import normalization,polynomial,poles_vector
from NUMERIA_V186S42.correlation import weighted_taylor


def moments(width,last,reflected=False):
    a=ball(width)
    expected=arb((1,-ctx.prec+48))
    b=3*a/2
    if not 0<b<arb.pi():
        raise ArithmeticError("Taylor contour reaches a nonremovable pole")
    bound=(2*(5*a/4).exp()*b/b.sin()).upper()
    q=arb(2)/3
    n=32
    while not bound*q**n/(1-q)<expected:
        n+=32
    remainder=(bound*q**n/(1-q)).upper()
    old_cap=ctx.cap
    try:
        ctx.cap=n
        z=arb_series([a,-a if reflected else a],prec=n)
        model=4*z*(-z/2).exp()/(1-(-2*z).exp())
        coeff=[model[k] for k in range(n)]
    finally:
        ctx.cap=old_cap
    if not all(c.is_finite() for c in coeff):
        raise ArithmeticError("nonfinite analytic moments")
    forward=[sum((c/(k+j+1) for k,c in enumerate(coeff)),arb(0)) for j in range(last+1)]
    backward=[(-1)**k*c/(k+1) for k,c in enumerate(coeff)]
    result=[]
    for j in range(last+1):
        v=sum((comb(j,r)*forward[r] for r in range(j+1)),arb(0))
        value=(v+sum(backward,arb(0)))*arb((1,-j-1))
        result.append(value+arb(0,(remainder/(j+1)).upper()))
        if j!=last:
            backward=[c*(j+1)/(k+j+2) for k,c in enumerate(backward)]
    return tuple(result),{"terms":n,"cauchy_radius":"3/2","reflected":reflected,
                          "uniform_remainder_upper":upper(remainder)}


def components(width,modes,p,shifts,reflected):
    if any(m%2!=p for m in modes) or len(reflected)<=2*modes[-1]:
        raise ValueError("mixed parities or missing moments")
    a=ball(width)
    accum=[]
    inv_factorial_twice=[]
    total=arb(0)
    fact=fmpz(1)
    for j,x in enumerate(reflected,1):
        total+=x
        accum.append(total)
        fact*=j
        inv_factorial_twice.append(arb(2)/arb(fact))
    z=[(1-y/2,c) for y,c in shifts]
    v=[poles_vector(a,m) for m in modes]
    edge=(-a).exp()
    diag=(arb(1)/4).digamma()-arb.pi().log()+2*(edge.atan()+edge.atanh())
    n=len(modes)
    A,R,P=(arb_mat(n,n) for _ in range(3))
    for i,m in enumerate(modes):
        for j in range(i,n):
            k=modes[j]
            product=weighted_taylor(m)*weighted_taylor(k)
            b=[arb(c)*d for c,d in zip(product,inv_factorial_twice)]
            scale=normalization(m,k)
            arch=sum((c*x for c,x in zip(b,accum)),arb(0))
            A[i,j]=A[j,i]=int(i==j)*diag+(-1)**p*scale*arch/2
            R[i,j]=R[j,i]=(-1)**p*2*scale*sum(w*t*polynomial(b,t) for t,w in z)
            P[i,j]=P[j,i]=2*(-1)**p*v[i]*v[j]
    return A,R,P
