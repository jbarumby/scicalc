"""Signed local Fourier kernels, Poincare remainder, and exact block Schur test."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial,isqrt
from pathlib import Path
import json,argparse
import numpy as np
from scipy.linalg import eigvalsh
from NUMERIA_P93V69.phase import constants,phase_cap,S,CAP,A0,A1,P0,P1,WIDTH,SHA
from NUMERIA_P93V68.localize import groups,read,check
FIX=2**48; MS=2**20; KS=2**28

def ceil(x):return -(-x.numerator//x.denominator)
def interval(l,h):return (int(l*FIX//1),ceil(h*FIX))
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def muldiv(a,b,d):
    check(d[0]>0,'positive interval divisor')
    vals=[F(x*y,z) for x in a for y in b for z in d]
    lo,hi=min(vals),max(vals)
    return lo.numerator//lo.denominator,ceil(hi)

def ldlt(M):
    M=[list(row) for row in M];n=len(M);pivot=None
    for k in range(n):
        d=M[k][k];check(d[0]>0,'nonpositive interval pivot')
        pivot=d[0] if pivot is None else min(pivot,d[0])
        for i in range(k+1,n):
            for j in range(i,n):
                M[j][i]=sub(M[j][i],muldiv(M[j][k],M[i][k],d))
    return pivot

@lru_cache(None)
def sinc_kernel(q16):
    if q16==0:return interval(A0/P1,A1/P0)
    x=F(q16,16);ac=(A0+A1)/2;pc=(P0+P1)/2
    k=(ac*x/pc+F(1,2))//1
    z=ac*x-k*pc
    check(abs(z)<F(8,5),'reduced signed angle')
    v=sum(((-1)**j*z**(2*j+1)/factorial(2*j+1) for j in range(13)),F(0))*(-1)**int(k%2)
    err=abs(x)*(A1-A0)/2+k*(P1-P0)/2+F(8,5)**27/factorial(27)
    rr=[y/(p*x) for y in (v-err,v+err) for p in (P0,P1)]
    return interval(min(rr),max(rr))

def signed(q,s,p):
    a,b=sinc_kernel(q),sinc_kernel(s)
    return (a[0]+b[0],a[1]+b[1]) if p==1 else sub(a,b)

def run(table):
    c=constants();gr=groups(read(table),1);l,r,m,k=np.array(gr,dtype=np.int64).T;n=len(l)
    starts=np.r_[0,np.flatnonzero(l[1:]-r[:-1]>32)+1];ends=np.r_[starts[1:],n];nb=len(starts)
    check(nb==1484 and max(ends-starts)==18,'block geometry')
    masses=[F(int(mi)*int(ki),16000000*(int(ki)-1)) for mi,ki in zip(m,k)]
    mm=np.array([ceil(x*MS) for x in masses],dtype=np.int64)
    check(mm.max()<2**20,'mass range')
    near=[]
    for j in range(33):
        x=F(1416606,10**6)*F(j,16)
        near.append(ceil(S*F(1417,1000)*max(F(50,157),1-x*x/6+x**4/120)))
    near=np.array(near,dtype=np.int64)
    B=np.zeros((nb,nb),dtype=np.int64);diags=[];min_pivot=None
    for bi,(ll,rr) in enumerate(zip(starts,ends)):
        sl=slice(ll,rr);gap=np.maximum(0,np.maximum(l[sl,None]-r[None,:],l[None,:]-r[sl,None]));d=np.maximum(1,gap)
        old=np.minimum(CAP,(16*S+d-1)//d);old=np.where(gap<=32,np.minimum(old,near[np.minimum(32,gap)]),old)
        first=np.where(gap>0,np.minimum(old,phase_cap(gap,2,c)),old)
        su=l[sl,None]+l[None,:];second=np.minimum((16*S+su-1)//su,phase_cap(su,2,c));ker=first+second
        ker[:,ll:rr]=0
        check(ker.max()<=2**20,'cross kernel range')
        # Exact split product: ceil(ker^2 * mi * mj / 2^24), units 2^-56.
        v=ker*ker*mm[sl,None]
        hi,lo=v>>24,v&((1<<24)-1)
        check(int(hi.max())*int(mm.max())+2**20<2**63,'integer overflow guard')
        v=hi*mm[None,:]+((lo*mm[None,:]+2**24-1)>>24)
        check(int(v.max())*18*18<2**63,'block sum guard')
        sumq=np.add.reduceat(v.sum(axis=0),starts)
        B[bi]=[isqrt(int(q))+(isqrt(int(q))**2<int(q)) for q in sumq]
        # Local Fourier evaluation at midpoint: approximate only to propose a cap.
        t=(l[sl]+.5)/16;mass=np.array([float(x) for x in masses[ll:rr]])
        a=float((A0+A1)/2);u=t[:,None]-t[None,:];s=t[:,None]+t[None,:]
        K=a/np.pi*np.sinc(a*u/np.pi);L=a/np.pi*np.sinc(a*s/np.pi)
        variance=max(masses[ll:rr])*A1*A1/(16*P0*P0)
        approx=max(eigvalsh((K+p*L)*np.sqrt(mass[:,None]*mass[None,:]),subset_by_index=[len(t)-1,len(t)-1])[0] for p in (1,-1))
        cap=F(int(np.ceil((approx+float(variance))*100000))+1,100000)
        check(cap>variance,'variance allowance')
        for p in (1,-1):
            M=[]
            for i in range(ll,rr):
                row=[]
                for j in range(ll,rr):
                    e=signed(abs(int(l[i])-int(l[j])),int(l[i])+int(l[j])+1,p)
                    v=sub((0,0),e)
                    if i==j:
                        di=(cap-variance)/masses[i];a0,a1=interval(di,di);v=(v[0]+a0,v[1]+a1)
                    row.append(v)
                M.append(row)
            pivot=ldlt(M);min_pivot=pivot if min_pivot is None else min(min_pivot,pivot)
        diags.append(cap)
    B=np.maximum(B,B.T)
    M=B.astype(float)*(106/333)/KS
    np.fill_diagonal(M,[float(x) for x in diags]);v=np.ones(nb)
    for _ in range(600):v=M@v;v/=v.max()
    weights=np.maximum(1,np.rint(v*2**52)).astype(np.int64).tolist()
    sums=B.astype(object)@np.array(weights,dtype=object)
    bounds=[d+F(106*int(s),333*KS*w) for d,s,w in zip(diags,sums,weights)]
    val=max(bounds);check(val<F(143,100),'target c<1.43')
    return {'schema':'NUMERIA.P93V70.SIGNED_BLOCKS.1','scope':'conditional localization bound, no head or crossing certificate','table_sha256':SHA,'blocks':nb,'largest_block':int(max(ends-starts)),'cell_count':n,'c_exact':str(val),'c_display':float(val),'cap':'143/100','max_local_cap':str(max(diags)),'minimum_interval_pivot':str(F(min_pivot,FIX)),'weights':weights,'local_caps':[str(d) for d in diags],'crossing_certified':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table');a=p.parse_args();print(json.dumps(run(Path(a.table)),indent=2))
