"""Exact rational reconstruction of the authenticated V123 rule.
The canonical rows and panel schedule digests were calculated from the
original GL144 JSON (SHA 492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5).
Arb proposes; integer signs, rational derivative bounds and degree prove roots.
"""
from fractions import Fraction as F
from math import comb
import hashlib
import json
N=144
S=1<<768
ROWS_SHA='18d1e6b90541d7bc70e545a41b4bf30ca89392024df8d01983264319f18795c8'
PANELS_SHA='3e8b9fe980436e7e6be240c44f91d89cb0cdcbf8672ffcd0b98a94c475f06539'
RULE_SHA='492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5'
def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)
def digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def coeff():
    return [(-1)**k*comb(N,k)*comb(2*N-2*k,N) for k in range(N//2+1)]
def sign(a,b,c):
    z=a*a;q=b*b;v=c[0];power=q
    for x in c[1:]:
        v=v*z+x*power;power*=q
    return (v>0)-(v<0)
def derivative(a,b,c):
    z=a*a;q=b*b;v=N*c[0];power=q
    for k,x in enumerate(c[1:-1],1):
        v=v*z+(N-2*k)*x*power;power*=q
    return F(a*v,(1<<N)*b**(N-1))
def floor(x):
    return x.numerator*S//x.denominator
def ceil(x):
    return -floor(-x)
def certify(lowers):
    require(len(lowers)==N//2,'root count')
    c=coeff();out=[]
    dd=F(sum(abs(x)*(N-2*k)*(N-2*k-1) for k,x in enumerate(c[:-1])),1<<N)
    for i,l in enumerate(lowers):
        h=l+1
        require(0<l<h<S and (i==0 or lowers[i-1]+1<l),'disjoint brackets')
        sl,sh=sign(l,S,c),sign(h,S,c)
        require(sl*sh==-1,'root sign separation')
        d=abs(derivative(2*l+1,2*S,c));e=dd/(2*S)
        require(d>e,'nonzero derivative')
        dl,du=d-e,d+e
        wl=2/((1-F(l,S)**2)*du**2)
        wh=2/((1-F(h,S)**2)*dl**2)
        w=(floor(wl),ceil(wh))
        require(0<w[0]<=w[1],'positive weight')
        out.append({'x':[str(l),str(h)],'w':list(map(str,w)),'signs':[sl,sh]})
    require(digest(out)==ROWS_SHA,'authenticated V123 rows differ')
    return out
def mul(x,y):
    require(min(*x,*y)>=0,'nonnegative product')
    return x[0]*y[0]//S,-(-(x[1]*y[1])//S)
def verify_moments(rows):
    x=[tuple(map(int,r['x'])) for r in rows];w=[tuple(map(int,r['w'])) for r in rows]
    x2=[mul(z,z) for z in x];powers=[(S,S)]*len(rows);worst=0
    for k in range(N):
        terms=[mul(a,b) for a,b in zip(w,powers,strict=True)]
        lo=2*sum(a for a,b in terms);hi=2*sum(b for a,b in terms)
        require(lo*(2*k+1)<=2*S<=hi*(2*k+1),'even moment')
        worst=max(worst,hi-lo)
        powers=[mul(a,b) for a,b in zip(powers,x2,strict=True)]
    return worst
def schedule():
    cuts=sorted({*(F(i,4) for i in range(65)),*range(16,4500,16),0,500,1000,2000,3000,4000,4250,4500})
    bands=(0,500,1000,2000,3000,4000,4250,4500)
    out=[[str(l),str(r),next(j for j,(a,b) in enumerate(zip(bands,bands[1:])) if a<=l<r<=b)] for l,r in zip(cuts,cuts[1:])]
    require(len(out)==349 and digest(out)==PANELS_SHA,'authenticated V123 schedule differs')
    return out
def dyadic(x):
    m,e=x.man_exp()
    return int(m)*F(2)**int(e)
def bound_nodes():
    from flint import arb,ctx
    from NUMERIA_P93V185B import recompute_increment as parent
    with ctx.workprec(1024):
        proposal=[arb.legendre_p_root(N,i,weight=True)[0] for i in range(N)]
        lowers=sorted(floor(dyadic(x.mid())) for x in proposal if x>0)
    rows=certify(lowers)
    worst=verify_moments(rows);sched=schedule()
    old=[]
    for r in rows:
        x=parent.lattice(r['x']);w=parent.lattice(r['w'])
        old.extend([(-x,w),(x,w)])
    old.sort(key=lambda z:z[0].mid())
    fresh=sorted([arb.legendre_p_root(N,i,weight=True) for i in range(N)],key=lambda z:z[0].mid())
    require(all(w>0 for _,w in fresh) and sum((w for _,w in fresh),arb(0)).contains(2),'GL weight checks')
    for i,((x,w),(a,b)) in enumerate(zip(fresh,old,strict=True)):
        require(x.overlaps(a) and w.overlaps(b),'GL exact root/weight compatible')
        require(all(not x.overlaps(y) for j,(y,_) in enumerate(old) if j!=i),'GL root uniqueness in archived brackets')
    report={'rule_document_sha256':RULE_SHA,'canonical_rows_sha256':ROWS_SHA,'canonical_schedule_sha256':PANELS_SHA,
            'root_count':144,'moments_checked':288,'panel_count':len(sched),'max_moment_width_exact':str(F(worst,S)),
            'fresh_arb_nodes_matched':144,'fresh_arb_weights_matched':144,'GL144_source_binding':True}
    return fresh,report
