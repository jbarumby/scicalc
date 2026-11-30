"""Exact integer Schur bound conditional on spectral replay."""
import argparse,csv,json,hashlib
from fractions import Fraction as F
from pathlib import Path
import numpy as np
def check(ok,msg):
    if not ok:raise ArithmeticError(msg)
def components(path):
    raw=Path(path).read_bytes();rows=list(csv.reader(raw.decode().splitlines()));check(rows[0]==['left16','right16','deficit_micro'],'header')
    last=1600*16;parts=[];counts=[0,0];peak=0
    for l,r,d in (tuple(map(int,x)) for x in rows[1:]):
        check(last<=l<r==l+1<=1500000*16 and 0<d<2**32,'invalid cell');last=r;peak=max(peak,d)
        if l<4500*16:counts[0]+=1;continue
        counts[1]+=1
        if parts and parts[-1][1]==l:parts[-1][1]=r;parts[-1][2]+=d
        else:parts.append([l,r,d])
    return raw,parts,counts,peak
def run(path):
    raw,parts,counts,peak=components(path)
    l,r,m=np.array(parts,dtype=np.int64).T
    k=np.where(m>=16000000,14,2)
    S=2**20;cap=(1417*S+999)//1000
    dist=np.maximum(1,np.maximum(l[:,None]-r[None,:],l[None,:]-r[:,None]));su=l[:,None]+l[None,:]
    ker=np.minimum(cap,(16*S+dist-1)//dist)+(16*S+su-1)//su
    mat=ker.astype(float)*(m*k/(k-1))[None,:];w=np.ones(len(m))
    for _ in range(128):w=mat@w;w/=w.max()
    wi=np.maximum(1,np.rint(w*2**28)).astype(np.int64).tolist()
    v=[int(mi)*int(ki)*(13//(int(ki)-1))*int(wj) for mi,ki,wj in zip(m,k,wi)]
    sums=ker.astype(object)@np.array(v,dtype=object)
    c=max(F(106*int(s),333*S*16000000*13*wj) for s,wj in zip(sums,wi))
    check(c<F(149,100),'Schur cap fails')
    return {'schema':'NUMERIA.P93V58.TEN_TERM_SCHUR.1','scope':'exact Schur bound conditional on directed verification of the deficit table','table_sha256':hashlib.sha256(raw).hexdigest(),'early_cells':counts[0],'late_cells':counts[1],'components':len(parts),'large_components':int(sum(k==14)),'peak_deficit_micro':peak,'last_cell_right16':int(raw.splitlines()[-1].split(b',')[1]),'c_exact':str(c),'c_display':float(c),'c_used':'149/100','reserve':'51/100','weights':wi,'crossing_certified':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table');a=p.parse_args();print(json.dumps(run(a.table),indent=2))
