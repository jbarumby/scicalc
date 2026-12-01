"""Fixed-point phase envelope; only weight proposals use floating point."""
from fractions import Fraction as F
import argparse,json
import numpy as np
from NUMERIA_P93V68.localize import read,groups,check,S,CAP,SHA
A0=F(1416606672028108,10**15); A1=A0+F(1,10**15)
P0=F(3141592653589793,10**15); P1=P0+F(1,10**15)
B=2**36; U=1024
WIDTH=F('283321334405621608024953461787312653558820301258574478729723773788229257580098128091209487/200000000000000000000000000000000000000000000000000000000000000000000000000000000000000000')
def ceil(x):return -(-x.numerator//x.denominator)
def atan(q,n):return sum((F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n)),F(0))
def constants():
    pl=16*atan(5,16)-4*atan(239,17);ph=16*atan(5,17)-4*atan(239,16)
    check(P0<pl<ph<P1 and P0>F(333,106),'pi enclosure')
    check(A0<WIDTH<A1,'exact width enclosure')
    a=int(A0*B/32);ae=ceil(A1*B/32)-a
    p=int(P0*B);pe=ceil(P1*B)-p
    check(96000004*(a+ae)<2**63//4,'phase arithmetic range')
    lut=[]
    for j in range(2049):
        x=F(j,U);v=min(F(1),x-x**3/6+x**5/120) if x<=F(3,2) else F(1)
        lut.append(ceil(S*v))
    return a,ae,p,pe,np.array(lut,dtype=np.int64)
def phase_cap(d,w,c):
    a,ae,p,pe,lut=c
    z=2*d+w;v=z*a;k=(v+p//2)//p
    err=z*ae+k*pe+w*(a+ae)
    y=np.abs(v-k*p)+err
    unit=B//U;idx=np.minimum(2048,(y+unit-1)//unit)
    return (16*lut[idx]+np.maximum(d,1)-1)//np.maximum(d,1)
def verify(gr,iterations=100):
    l,r,m,k=np.array(gr,dtype=np.int64).T;n=len(l);c=constants();widths=r-l
    check(l.min()>=72000 and r.max()<=24000000 and widths.max()<=2,'group domain')
    near=[]
    for j in range(33):
        x=F(1416606,10**6)*F(j,16)
        near.append(ceil(S*F(1417,1000)*max(F(50,157),1-x*x/6+x**4/120)))
    near=np.array(near,dtype=np.int64)
    ker=np.empty((n,n),dtype=np.int32)
    for i in range(0,n,128):
        sl=slice(i,min(i+128,n));w=widths[sl,None]+widths[None,:]
        gap=np.maximum(0,np.maximum(l[sl,None]-r[None,:],l[None,:]-r[sl,None]));d=np.maximum(1,gap)
        old=np.minimum(CAP,(16*S+d-1)//d)
        old=np.where(gap<=32,np.minimum(old,near[np.minimum(32,gap)]),old)
        first=np.where(gap>0,np.minimum(old,phase_cap(gap,w,c)),old)
        su=l[sl,None]+l[None,:]
        second=np.minimum((16*S+su-1)//su,phase_cap(su,w,c))
        ker[sl]=first+second
    mat=ker.astype(np.float64)*(m*k/(k-1))[None,:];v=np.ones(n)
    for _ in range(iterations):
        v=mat@v;v/=v.max()
    del mat
    wi=np.maximum(1,np.rint(v*2**28)).astype(np.int64).tolist()
    vec=np.array([int(mi)*int(ki)*(13//(int(ki)-1))*int(wj) for mi,ki,wj in zip(m,k,wi)],dtype=object)
    sums=[]
    for i in range(0,n,128):sums.extend((ker[i:i+128].astype(object)@vec).tolist())
    val=max(F(106*int(t),333*S*16000000*13*wj) for t,wj in zip(sums,wi))
    return val,wi
def run(table,chunks=(2,1)):
    p=read(table);rows=[]
    for chunk in chunks:
        check(chunk in (1,2),'supported chunk')
        gr=groups(p,chunk);val,w=verify(gr)
        rows.append({'chunk':chunk,'groups':len(gr),'c_exact':str(val),'c_display':float(val),'weights':w})
    return {'schema':'NUMERIA.P93V69.PHASE.1','table_sha256':SHA,'width_exact':str(WIDTH),'scope':'conditional on certified table and localization lemma; unchanged Young factors; no head or crossing certificate','rows':rows,'crossing_certified':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table');p.add_argument('--chunks',nargs='+',type=int,default=[2,1]);a=p.parse_args();print(json.dumps(run(a.table,a.chunks),indent=2))
