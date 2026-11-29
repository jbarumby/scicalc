"""Rational deficit-sensitive inner floor and exact weighted Schur replay."""
import csv,json,hashlib
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import numpy as np
from NUMERIA_P93V46_BANDS.bands import A_UP as A,A_LO as AL,WIDTH,up,expup,check
from NUMERIA_P93V45_TAIL.tail_floor import run as verify_historical
ROOT=Path(__file__).resolve().parents[1]
CSV=ROOT/"NUMERIA_P93V39/deficit_2000000.csv"
SHA="2c9111dfbe2c77d2d3775c9d4187e658a6c784b3e416c417b3c59dd907dfb8cc"
OLD=F(34164906632832863,18157142016000000)
NEW=F(1387,1000)

def schur(rows):
    parts=[]
    for l,r,d in rows:
        if l<72000: continue
        if parts and parts[-1][1]==l:
            parts[-1][1]=r
            parts[-1][2]+=(r-l)*d
        else: parts.append([l,r,(r-l)*d])
    check(len(parts)==1230,"components")
    l,r,m=np.array(parts,dtype=np.int64).T
    k=np.where(m>=16000000,14,2)
    check(sum(k==14)==120,"multipliers")
    historical=json.loads((ROOT/"NUMERIA_P93V39/hybrid39.json").read_text())
    check(historical["ks"]==k.tolist() and F(historical["c"])==OLD,"historical localization")
    S=2**20;cap=(1387*S+999)//1000
    dist=np.maximum(1,np.maximum(l[:,None]-r[None,:],l[None,:]-r[:,None]))
    su=l[:,None]+l[None,:]
    ker=np.minimum(cap,(16*S+dist-1)//dist)+(16*S+su-1)//su
    mat=ker.astype(float)*(m*(k/(k-1)))[None,:]
    w=np.ones(len(m))
    for _ in range(128): w=mat@w;w/=w.max()
    wi=np.maximum(1,np.rint(w*2**28)).astype(np.int64).tolist()
    v=[int(mi)*int(ki)*(13//(int(ki)-1))*int(wj) for mi,ki,wj in zip(m,k,wi)]
    sums=ker.astype(object)@np.array(v,dtype=object)
    c=max(F(106*int(s),333*S*16000000*13*wj) for s,wj in zip(sums,wi))
    check(c<NEW<OLD,"improved exact Schur cap")
    return c,wi

def deficit_loss(rows,n,rho):
    d=rho-1/rho
    scale=up(rho**(-4*n)/(1-rho**-4))
    low=up(36*scale/d*expup(A*1600*d))
    groups={}
    for l,r,q in rows:
        if l>=72000: break
        check(l>=25600 and r<=72000,"early cell domain")
        b=l//80;mass=F((r-l)*q,16000000)
        if b in groups:
            ll,rr,m=groups[b]
            groups[b]=(min(ll,l),max(rr,r),m+mass)
        else: groups[b]=(l,r,mass)
    total=F(0)
    for l,r,mass in groups.values():
        b=min(F(1),F(22,7)/(4*AL*F(l,16)*d))
        total+=up(2*A*scale*mass*expup(A*F(r,16)*d)*b)
    return up(low+total),len(groups)

def run():
    verify_historical()
    raw=CSV.read_bytes()
    check(hashlib.sha256(raw).hexdigest()==SHA,"CSV hash")
    check(AL<WIDTH<A,"width")
    rows=list(csv.reader(raw.decode().splitlines()))
    check(rows[0]==["left16","right16","deficit_micro"],"header")
    rows=[tuple(map(int,r)) for r in rows[1:]]
    check(all(0<l<r and q>0 for l,r,q in rows) and all(a[1]<=b[0] for a,b in zip(rows,rows[1:])),"ordered positive cells")
    c,w=schur(rows)
    extra=9*8*(18**2*F(3,10**71)+F(48,factorial(6618))**2)+F(2,10**75)*600000+F(1,10**207)+F(72,factorial(6200)**2)
    check(extra<F(1,10**64),"outer losses")
    candidates=[(3100,"1.05625","0.224","0.388"),(3105,"1.07275","0.066","0.546"),(3110,"1.08925","0.0142","0.598"),(3120,"1.120","0.000274","0.6127"),(3137,"1.164","0.000000034","0.6129999"),(3150,"1.19275","0.000000000007","0.61299999999")]
    result=[]
    for n,rho,g,mu in candidates:
        loss,groups=deficit_loss(rows,n,F(rho))
        check(loss<F(g),"deficit loss "+str(n))
        check(2-NEW-F(g)-F(1,10**64)>F(mu),"floor "+str(n))
        result.append(dict(inner_split=n,rho=rho,groups=groups,deficit_loss_upper=g,tail_floor_lower=mu,certified=True))
    return dict(schema="NUMERIA.P93V48.DEFICIT_FLOOR.1",scope="conditional on verified historical spectral and operator bounds; no head assembly",csv_sha256=SHA,exact_collatz=str(c),used_c=str(NEW),reserve=str(2-NEW),weights=w,rows=result,crossing_certified=False)
if __name__=="__main__": print(json.dumps(run(),indent=2))
