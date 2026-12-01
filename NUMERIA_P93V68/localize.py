"""Refined partition of the deficit Schur kernel, preserving original Young factors."""
from fractions import Fraction as F
import csv,hashlib,json,argparse
from pathlib import Path
import numpy as np
SHA='58d1e0010ffd264b7d99b28b432a5221fb82156483f801f90acb933eef7c0561'
S=2**20; CAP=(1417*S+999)//1000
def check(ok,msg):
    if not ok:raise ArithmeticError(msg)
def read(table):
    raw=Path(table).read_bytes();check(hashlib.sha256(raw).hexdigest()==SHA,'table hash')
    rd=csv.reader(raw.decode().splitlines());check(next(rd)==['left16','right16','deficit_micro'],'header')
    parts=[];last=25600
    for l,r,d in (tuple(map(int,row)) for row in rd):
        check(last<=l<r==l+1<=24000000 and 0<d<2**32,'ordered cells');last=r
        if l<72000:continue
        if parts and parts[-1][-1][1]==l:parts[-1].append((l,r,d))
        else:parts.append([(l,r,d)])
    check(len(parts)==1484,'components');return parts
def groups(parts,chunk):
    out=[]
    for comp in parts:
        k=14 if sum(d for l,r,d in comp)>=16000000 else 2
        for i in range(0,len(comp),chunk):
            sub=comp[i:i+chunk];out.append((sub[0][0],sub[-1][1],sum(d for l,r,d in sub),k))
    return out
def verify(groups, refined=False):
    def atan(q,n):return sum((F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n)),F(0))
    check(16*atan(5,8)-4*atan(239,9)>F(333,106)>F(157,50),'pi lower bound')
    check(F(1416606,10**6)*2<F(157,50),'sinc Taylor domain')
    l,r,m,k=np.array(groups,dtype=np.int64).T;n=len(l)
    distance=np.maximum(0,np.maximum(l[:,None]-r[None,:],l[None,:]-r[:,None]));su=l[:,None]+l[None,:]
    dist=np.maximum(1,distance)
    ker=np.minimum(CAP,(16*S+dist-1)//dist)
    if refined:
        # sinc decreases on [0,pi], and |sinc| <= 1/pi for x>=pi.
        for j in range(1,33):
            x=F(1416606,10**6)*F(j,16)
            cap=F(1417,1000)*max(F(1,1)/F(157,50),1-x*x/6+x**4/120)
            y=cap*S;bound=-(-y.numerator//y.denominator)
            mask=distance==j;ker[mask]=np.minimum(ker[mask],bound)
    ker+=(16*S+su-1)//su
    del distance,dist,su
    mat=ker.astype(float)*(m*k/(k-1))[None,:];w=np.ones(n)
    for _ in range(128):w=mat@w;w/=w.max()
    del mat
    wi=np.maximum(1,np.rint(w*2**28)).astype(np.int64).tolist()
    v=np.array([int(mi)*int(ki)*(13//(int(ki)-1))*int(wj) for mi,ki,wj in zip(m,k,wi)],dtype=object)
    sums=[]
    for i in range(0,n,128):sums.extend((ker[i:i+128].astype(object)@v).tolist())
    c=max(F(106*int(s),333*S*16000000*13*wj) for s,wj in zip(sums,wi))
    return c,wi
def run(table,chunks=(100000,8,4,2)):
    parts=read(table);rows=[]
    for chunk in chunks:
        g=groups(parts,chunk);c,w=verify(g, refined=chunk!=100000)
        rows.append({'refined_sinc':chunk!=100000,'chunk':chunk,'groups':len(g),'c_exact':str(c),'c_display':float(c),'weights':w})
    return {'schema':'NUMERIA.P93V68.LOCALIZE.1','table_sha256':SHA,'components':len(parts),'scope':'conditional on spectral replay and Fourier kernel lemma; same original k per cell; no head certification','rows':rows,'crossing_certified':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table');p.add_argument('--chunks',nargs='+',type=int,default=[100000,8,4,2]);a=p.parse_args();print(json.dumps(run(a.table,a.chunks),indent=2))
