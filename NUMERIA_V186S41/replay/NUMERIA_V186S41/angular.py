"""Directed angular Sylvester and Hankel bounds on a single parity."""
from fractions import Fraction as F
from math import comb

from flint import arb, arb_mat, fmpq


def need(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(x):
    r=F(x)
    return arb(fmpq(r.numerator,r.denominator))


def endpoint(x):
    need(x.is_exact() and x.is_finite(), "expected finite dyadic endpoint")
    a,b=x.man_exp()
    return [str(a),int(b)]


def enclosure(x):
    return {"lo":endpoint(x.lower()),"hi":endpoint(x.upper())}


def moments(first,degree,terms=128,*,sharp=True):
    """Return normalized moments, rational-tail records, and the scale lambda."""
    need(first>=1 and degree>=0 and terms>=1,"moment domain")
    scale=first*(first+1)
    sums=[arb(0) for _ in range(degree+1)]
    for n in range(first,first+2*terms,2):
        lam=n*(n+1)
        weight=arb(2*n+1)/(lam*lam)
        ratio=arb(scale)/lam
        for j in range(degree+1):
            sums[j]+=weight
            weight*=ratio
    stop=first+2*terms
    last=stop*(stop+1)
    result=[]
    trace=[]
    for j,b in enumerate(sums):
        p=j+1
        lo=F(scale**j,2*p*last**p)
        hi=lo+F((2*stop+1)*scale**j,last**(p+1))
        coarse=(b+ball(lo)).lower().union((b+ball(hi)).upper())
        # Rational partial fractions of [x(x+1)]^(-p), differentiated.
        if sharp:
            analytic=arb(0)
            for h in range(1,p+1):
                c=(-1)**(p-h)*comb(2*p-h-1,p-h)
                a=arb(h+1).zeta(arb(first)/2)
                z=arb(h+1).zeta(arb(first+1)/2)
                analytic+=ball(F(h*c,p*2**(h+1)))*(a+(-1)**h*z)
            analytic*=scale**j
            need(analytic.overlaps(coarse),"Hurwitz and rational tail bounds disagree")
            fine=coarse.intersection(analytic)
        else:
            fine=coarse
        need(fine.is_finite() and fine>0,"positive finite moment")
        result.append(fine)
        trace.append({"order":j,"first_omitted":stop,"parity":first%2,
                      "tail_lower_exact":str(lo),"tail_upper_exact":str(hi),
                      "rational_enclosure":enclosure(coarse),"certified":enclosure(fine)})
    return result,trace,scale


def moment_upper_matrix(values,rank):
    """Point Hankel midpoint plus an explicit Loewner rounding envelope."""
    g=arb_mat(rank,rank,[values[i+j].mid() for i in range(rank) for j in range(rank)])
    for i in range(rank):
        radius=sum((values[i+j].rad() for j in range(rank)),arb(0))
        g[i,i]=(g[i,i]+radius).upper()
    return g


def loewner(modes,first,rank=6,eta=F(1,64),terms=128):
    """Return isotropic and directional Gram majorants on the head."""
    need(rank>=1 and eta>0 and len(modes)>0,"positive rank and Young factor")
    need(len(set(modes))==len(modes) and all(type(m) is int and 0<=m<first and
         m%2==first%2 for m in modes),"strict separation and parity")
    vals,records,scale=moments(first,2*rank,terms)
    ratios=[F(m*(m+1),scale) for m in modes]
    q=max(ratios)
    count=len(modes)
    V=arb_mat(count,rank,[(arb(2*m+1)).sqrt()*ball(x**j)
                          for m,x in zip(modes,ratios,strict=True) for j in range(rank)])
    upper_gamma=moment_upper_matrix(vals,rank)
    eta_ball=ball(eta)
    truncated=(1+eta_ball)*(V*upper_gamma*V.transpose())
    den=ball((1-q)**2)
    square_v=sum(2*m+1 for m in modes)
    scalar=(vals[0].upper()*square_v*ball(q**(2*rank))/den).upper()
    moment=min(vals[-1].upper(),vals[0].upper())
    diag=[(moment*square_v*ball(x**(2*rank))/den).upper() for x in ratios]
    weight=1+1/eta_ball
    scalar_gram=truncated+arb_mat(count,count,[weight*scalar if i==j else arb(0)
                                             for i in range(count) for j in range(count)])
    anisotropic_gram=truncated+arb_mat(count,count,[weight*diag[i] if i==j else arb(0)
                                                  for i in range(count) for j in range(count)])
    meta={"rank":rank,"head_degrees":list(modes),"first_tail_degree":first,
          "normalizing_scale_exact":str(scale),"eta_exact":str(eta),"q_exact":str(q),
          "U_norm_squared":enclosure(vals[0]),"scalar_residual_squared_upper":endpoint(scalar),
          "directional_residual_squared_upper":[endpoint(x) for x in diag],
          "normalized_moments":records,
          "normalized_Hankel_point_Loewner_upper":[[endpoint(upper_gamma[i,j]) for j in range(rank)]
                                                   for i in range(rank)]}
    return scalar_gram,anisotropic_gram,meta


def gauss_pair(values):
    """Two-node Gaussian rule for moments through degree three."""
    u,v,w,z=values[:4]
    det=u*w-v*v
    need(det>0,"positive two-by-two moment determinant")
    b=(v*z-w*w)/det
    a=(v*w-u*z)/det
    disc=a*a-4*b
    need(disc>0,"distinct real Gaussian roots")
    x=(-a-disc.sqrt())/2
    y=(-a+disc.sqrt())/2
    need(0<x<y<1,"Gaussian roots in the spectral interval")
    wx=(u*y-v)/(y-x)
    wy=(v-u*x)/(y-x)
    need(wx>0 and wy>0,"positive Gaussian weights")
    for j,mu in enumerate(values[:4]):
        need((wx*x**j+wy*y**j).overlaps(mu),"Gaussian moment reconstruction")
    return {"moment_degree_exact_through":3,
            "monic_coefficients":[enclosure(b),enclosure(a)],
            "nodes":[enclosure(x),enclosure(y)],"weights":[enclosure(wx),enclosure(wy)]}
