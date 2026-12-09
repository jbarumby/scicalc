"""Exact rational fixed-point Bessel recurrences, using V125 energy/ratio lemmas."""
from math import isqrt
from mpfr_interval import I,S,B,ceildiv
from bessel import require,point,mid,rad,interval_sin,UNIT

def point_bessels(xint,degree):
    require(type(xint) is int and xint>0 and type(degree) is int and degree>=0,'positive point, degree')
    x=point(xint);inv=1/x;j0=interval_sin(x)*inv
    if degree==0:return [j0]
    last=min(degree,xint//S);values=[j0]
    if last>=1:
        j1=(j0-x.cos())*inv;values.append(j1)
        prev,cur=mid(j0),mid(j1);err=rad(j0,prev)+rad(j1,cur);centers=[]
        for n in range(1,last):
            num=(2*n+1)*cur*S
            lo=num//xint-prev;hi=ceildiv(num,xint)-prev
            prev,cur=cur,(lo+hi)//2;err+=max(cur-lo,hi-cur);centers.append(cur)
        sq=2*xint*S;root=isqrt(sq);root+=root*root<sq
        radius=ceildiv(err*root,S)
        values.extend(I(c-radius,c+radius) for c in centers)
    if last<degree:
        cutoff=max(degree,ceildiv(2*xint,S))+(B+2)//3
        lo,hi=0,S;reverse=[];S2=S*S;num=S2*xint
        for k in range(cutoff,last,-1):
            den=(2*k+1)*S2;dlo=den-hi*xint;dhi=den-lo*xint
            require(dlo>0,'positive denominator')
            lo,hi=max(0,num//dhi),min(S,ceildiv(num,dlo))
            require(lo<=hi,'ratio intersection')
            if k<=degree:reverse.append(I(lo,hi))
        for r in reversed(reverse):values.append(values[-1]*r)
    require(len(values)==degree+1,'degree coverage')
    return values

def bessels(x,degree):
    require(x.l>0,'positive argument interval');m=mid(x);r=ceildiv(rad(x,m),2)
    return [I(max(-S,a.l-r),min(S,a.u+r)) for a in point_bessels(m,degree)]
