"""Exact-polynomial assembly and a directed three-band tail majorant."""
from fractions import Fraction as F
from functools import lru_cache

from flint import acb,arb,arb_mat,arb_poly,ctx
from NUMERIA_V186S31.certify import ball,envelope,lower,upper
from NUMERIA_V186S37.physical_probes import normalization,poles_vector,polynomial,N
from NUMERIA_V186S37.pilot_congruence import endpoint
from NUMERIA_V186S37.weighted_probes import primitive_prefix,tail_floors
from NUMERIA_V186S32.spatial_tail import arch_binet
from NUMERIA_V186S42.correlation import correlation


def bands(width,p,d):
    near,far,meta=tail_floors(width,p,d,1024,2500)
    ztotal=endpoint(meta["extra_spectral_height_lower"])
    old_g=endpoint(meta["far_low_frequency_concentration_upper"])
    f=1800
    residue=arb(f)
    *_,mass,rate=envelope(width,residue,p,cut=N+512)
    g=(mass*-(-rate*residue).expm1()).upper()
    z=(arch_binet(f)-arch_binet(1338)).lower()
    theta=arb(1)/64
    if not(0<z<ztotal and g<=old_g):
        raise ArithmeticError("cannot preserve the old outer far floor")
    gain=(z*(1+theta-(1+1/theta)*g)).lower()
    mid=(near+gain).lower()
    if not near<mid<far:
        raise ArithmeticError("invalid three-band floors")
    return near,mid,far,{"frequencies":[1800,2500],"middle_start_degree":2*(N+512)+p,
                        "far_start_degree":2*(N+1024)+p,"old_near":lower(near),
                        "new_middle":lower(mid),"unchanged_far":lower(far),"trace_at_1800":upper(g),
                        "trace_at_2500":upper(old_g),"extra_height_lower":lower(z),
                        "middle_floor_gain_lower":lower(mid-near),
                        "inverse_middle_gain_lower":lower(1/near-1/mid)}


def polys(x,last):
    cur=arb_poly([arb(1)])
    yield cur
    if last:
        prev=cur
        cur=arb_poly([x,arb(1)])
        coordinate=cur
        yield cur
        for n in range(1,last):
            prev,cur=cur,((2*n+1)*coordinate*cur-n*prev)*(arb(1)/(n+1))
            yield cur


def narrow_primitive(width,q,last):
    """Use the historical recurrence with a tighter endpoint tolerance."""
    for bits in (3072,4096,6144,8192):
        with ctx.workprec(bits):
            x=arb(q).log()/ball(width)-1
            P=[arb(1),x]
            for k in range(1,last+2):
                P.append(((2*k+1)*x*P[-1]-k*P[-2])/(k+1))
            if all(z.is_finite() and z.rad()<arb((1,-768)) for z in P):
                return [1-x]+[(P[k-1]-P[k+1])/(2*k+1) for k in range(1,last+1)],bits
    raise ArithmeticError("cannot narrow the real Legendre primitive")

def spatial_rows(width,terms,modes,p,last):
    degrees=list(range(p,last+1,2))
    a=ball(width)
    k=len(modes)
    z=arb_mat(len(degrees),k)
    prec={}
    order=modes[-1]
    denom=[arb(2*m+1).sqrt() for m in modes]
    for q,r in terms:
        y=arb(q).log()/a
        primitive=narrow_primitive if len(modes)>32 else primitive_prefix
        initial,bits=primitive(width,q,degrees[-1]+order+1)
        prec[q]=bits
        mass=arb(r).log()/arb(q).sqrt()
        pp=list(polys(-y,order))
        M=arb_mat(len(degrees),order+1)
        row=initial
        for j in range(order+1):
            for i,n in enumerate(degrees):
                M[i,j]=row[n]
            if j<order:
                row=[row[1]]+[((n+1)*row[n+1]+n*row[n-1])/(2*n+1) for n in range(1,len(row)-1)]
        X=arb_mat(order+1,k,[pp[m][i]*denom[j] for i in range(order+1) for j,m in enumerate(modes)])
        product=M*X
        for i,n in enumerate(degrees):
            scale=mass*arb(2*n+1).sqrt()
            for j in range(k):
                z[i,j]+=scale*product[i,j]
    return degrees,z,prec


@lru_cache(maxsize=4)
def gauss_nodes(order,bits):
    nodes=[arb.legendre_p_root(order,j,weight=True) for j in range(order)]
    if not all(-1<x<1 and w>0 for x,w in nodes):
        raise ArithmeticError("invalid exact-polynomial quadrature")
    if not all(nodes[i][0]>nodes[i+1][0] for i in range(order-1)):
        raise ArithmeticError("unordered quadrature nodes")
    return nodes


def spatial_gram(shifts,modes):
    pairs=[(-arb(1),1-y,y,c) for y,c in shifts]+[(-1+y,arb(1),-y,c) for y,c in shifts]
    cuts=sorted([arb(-1),arb(1)]+[v for y,c in shifts for v in (1-y,y-1)],key=lambda x:x.mid())
    if not all(a<b for a,b in zip(cuts,cuts[1:])):
        raise ArithmeticError("contact intervals not separated")
    last=modes[-1]
    order=last+1
    rule=gauss_nodes(order,ctx.prec)
    norm=[(arb(2*m+1)/2).sqrt() for m in modes]
    G=arb_mat(len(modes),len(modes))
    pieces=0
    shifted=[list(polys(y,last)) for _,_,y,_ in pairs]
    for a,b in zip(cuts,cuts[1:]):
        mid=(a+b)/2
        half=(b-a)/2
        active=[]
        for i,(left,right,_,c) in enumerate(pairs):
            if left<mid<right:
                active.append((i,c))
            elif not (mid<left or right<mid):
                raise ArithmeticError("uncertain support on a contact interval")
        coefficients=[sum((shifted[i][m]*c for i,c in active),arb_poly([]))*scale
                      for m,scale in zip(modes,norm,strict=True)]
        sample=[]
        for t,w in rule:
            x=mid+half*t
            scale=(half*w).sqrt()
            sample.extend(poly(x)*scale for poly in coefficients)
        A=arb_mat(order,len(modes),sample)
        G+=A.transpose()*A
        pieces+=1
    return G,{"polynomial_degree":2*last,"exact_Gauss_Legendre_order":order,"pieces":pieces}


@lru_cache(maxsize=8)
def arch_moments(width,last,bits):
    a=ball(width)
    tol=arb((1,-bits+30))
    result=[]
    for j in range(last+1):
        def f(s,_analytic):
            z=2*a*s
            return 2*s**j*(z/2).exp()/(acb(0,1)*z).sinc()
        entry=acb.integral(f,0,1,abs_tol=tol,rel_tol=tol).real
        if not entry.is_finite():
            raise ArithmeticError("nonfinite common archimedean moment")
        result.append(entry)
    return tuple(result)


def components(width,modes,p,shifts,common):
    a=ball(width)
    k=len(modes)
    H,A,P=(arb_mat(k,k) for _ in range(3))
    pole=[poles_vector(a,n) for n in modes]
    edge=(-a).exp()
    diag=(arb(1)/4).digamma()-arb.pi().log()+2*(edge.atanh()+edge.atan())
    for i,m in enumerate(modes):
        for j in range(i,k):
            n=modes[j]
            c=correlation(m,n)
            norm=normalization(m,n)
            if c[0]!=F(2*int(m==n),2*m+1):
                raise ArithmeticError("head normalization")
            H[i,j]=H[j,i]=int(m==n)*diag-norm*sum(
                (ball(t*2**k)*common[k] for k,t in enumerate(c[1:])),arb(0))
            A[i,j]=A[j,i]=2*norm*sum(w*polynomial([ball(v) for v in c],y) for y,w in shifts)
            P[i,j]=P[j,i]=2*(-1)**p*pole[i]*pole[j]
    return H,A,P
