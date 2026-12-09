"""Shared parity kernel and exact interval dot products on the fixed lattice."""
from mpfr_interval import I,S,PI,ceildiv

def dot(a,b):
    lo=hi=0
    for x,y in zip(a,b,strict=True):
        v=(x.l*y.l,x.l*y.u,x.u*y.l,x.u*y.u)
        lo+=min(v);hi+=max(v)
    return I(lo//S,ceildiv(hi,S))

def prepared_groups(a,groups):
    c=a*a/PI
    return [([(s,c*s,js,ks) for s,js,ks in rows],ws,ee) for rows,ws,ee in groups]

def raw_responses(t,jt,kt,groups,norm,needed):
    raw={p:[] for p in needed}
    for rows,ws,ee in groups:
        vals={p:[] for p in needed}
        for s,c,js,ks in rows:
            if s.l<=t.u:raise ArithmeticError('separated frequencies')
            v=js*kt;w=ks*jt
            minus=(v-w)/(t-s);plus=(v+w)/(t+s);factor=c*t
            for p in needed:
                vals[p].append(factor*(minus+plus if p==0 else minus-plus))
        for p in needed:
            raw[p].extend(dot(wv,vals[p]).widen(norm*e) for wv,e in zip(ws,ee,strict=True))
    return raw

def solve(L,b):
    y=[]
    for i,r in enumerate(b):y.append((r-dot(L[i][:i],y))/L[i][i])
    return y
