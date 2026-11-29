"""Directed per-panel chords nested in the V50 envelope."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt,factorial
import json,csv,hashlib
from NUMERIA_P93V50_SIGNED.signed_band import S,PRIMES,A,B,GRID,CSV_SHA,ceildiv,fixed,cos_interval,pi_bounds,logs,check
EDGES=(4250,*range(4256,4500,16),4500)

def run(csvpath):
    check(4**50*S<factorial(50),'Taylor remainder')
    pl,ph=pi_bounds();pi=fixed(pl,ph)
    check(F(157,50)<pl<ph<F(22,7),'pi')
    freqs=[];slope=F(0)
    for q,p in PRIMES:
        wl,wh=logs(q);l,h=logs(p)
        r=isqrt(q*S*S);rl=F(r,S);rh=F(r+1,S)
        amp=(2*l/rh,2*h/rl);slope+=amp[1]*wh
        freqs.append((fixed(wl,wh),fixed(*amp)))
    check(slope<18,'slope')
    raw=Path(csvpath).read_bytes();check(hashlib.sha256(raw).hexdigest()==CSV_SHA,'CSV digest')
    rr=list(csv.reader(raw.decode().splitlines()));check(rr[0]==['left16','right16','deficit_micro'],'CSV header')
    rows=[tuple(map(int,r)) for r in rr[1:]]
    check(all(0<=l<r and d>0 for l,r,d in rows) and all(a[1]<=b[0] for a,b in zip(rows,rows[1:])),'CSV order')
    out=[]
    for l,r in zip(EDGES,EDGES[1:]):
        mn=10*S;mx=-10*S
        for i in range(l*GRID,r*GRID):
            t=2*i+1;low=high=0
            for (wl,wh),(al,ah) in freqs:
                cl,ch=cos_interval(wl*t//(2*GRID),ceildiv(wh*t,2*GRID),pi)
                products=(al*cl,al*ch,ah*cl,ah*ch)
                low+=min(products)//S;high+=ceildiv(max(products),S)
            mn=min(mn,low);mx=max(mx,high)
        prime_lo=F(mn,S)-F(18,2*GRID);prime_hi=F(mx,S)+F(18,2*GRID)
        arch_lo=logs(F(l)/(2*ph))[0]-2-F(2,l*l)-F(1,3*l)
        arch_hi=logs(F(r)/(2*pl))[1]-2+F(1,3*l)+F(1,8*l*l)
        deficit=F(max([0]+[d for x,y,d in rows if x<16*r and y>16*l]),10**6)
        check(deficit<=A and arch_hi-prime_lo<=B,'global envelope')
        lower=max(-deficit,arch_lo-prime_hi,-A);upper=min(B,arch_hi-prime_lo)
        lo=F(lower.numerator*1000//lower.denominator,1000)
        hi=F(ceildiv(upper.numerator*1000,upper.denominator),1000)
        lo=max(-A,lo);hi=min(B,hi)
        check(-A<=lo<hi<=B and lo<=lower<=upper<=hi,'nested enclosure')
        old=lambda s:B*B if l==4250 else (B-A)*s+A*B
        new=lambda s:(lo+hi)*s-lo*hi
        gain=min(old(lo)-new(lo),old(hi)-new(hi))
        check(gain>=0,'pointwise Loewner comparison')
        out.append(dict(left=l,right=r,lower=str(lo),upper=str(hi),linear=str(lo+hi),constant=str(-lo*hi),min_gain=str(gain),uniform_max=str(max(lo*lo,hi*hi)),csv_deficit=str(deficit)))
    check(sum((r['right']-r['left'])*GRID for r in out)==16000,'grid coverage')
    return dict(schema='NUMERIA.P93V51.LOCAL_CHORDS.1',scope='conditional directed pointwise symbol enclosures; no new matrix certificate',grid_cells=16000,panels=out,crossing_certified=False)
if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]
    print(json.dumps(run(root/'NUMERIA_P93V39/deficit_2000000.csv'),indent=2))
