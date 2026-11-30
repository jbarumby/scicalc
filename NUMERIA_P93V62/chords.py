"""Directed ten-term symbol bounds; deficit lower bound requires V58 replay."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt,factorial
import csv,hashlib,json,argparse
from NUMERIA_P93V50_SIGNED.signed_band import S,GRID,ceildiv,fixed,cos_interval,pi_bounds,logs,check
P=((2,2),(3,3),(4,2),(5,5),(7,7),(8,2),(9,3),(11,11),(13,13),(16,2))
SHA='58d1e0010ffd264b7d99b28b432a5221fb82156483f801f90acb933eef7c0561'
EDGES=(4250,*range(4256,4500,16),4500)
CAP=F(19)

def run(table):
    check(4**50*S<factorial(50),'Taylor remainder')
    pl,ph=pi_bounds();pi=fixed(pl,ph)
    check(F(157,50)<pl<ph<F(22,7),'pi enclosure')
    freqs=[];slope=F(0)
    for q,p in P:
        wl,wh=logs(q);l,h=logs(p)
        r=isqrt(q*S*S);rl=F(r,S);rh=F(r+1,S)
        amp=(2*l/rh,2*h/rl);slope+=amp[1]*wh
        freqs.append((fixed(wl,wh),fixed(*amp)))
    check(slope<20,'prime sum Lipschitz bound')
    raw=Path(table).read_bytes();check(hashlib.sha256(raw).hexdigest()==SHA,'table SHA256')
    rr=list(csv.reader(raw.decode().splitlines()));check(rr[0]==['left16','right16','deficit_micro'],'table header')
    rows=[tuple(map(int,r)) for r in rr[1:]]
    check(all(1600*16<=l<r==l+1 and d>0 for l,r,d in rows) and all(a[1]<=b[0] for a,b in zip(rows,rows[1:])),'ordered cells')
    out=[]
    for l,r in zip(EDGES,EDGES[1:]):
        mn=20*S;mx=-20*S
        for i in range(l*GRID,r*GRID):
            t=2*i+1;low=high=0
            for (wl,wh),(al,ah) in freqs:
                cl,ch=cos_interval(wl*t//(2*GRID),ceildiv(wh*t,2*GRID),pi)
                products=(al*cl,al*ch,ah*cl,ah*ch)
                low+=min(products)//S;high+=ceildiv(max(products),S)
            mn=min(mn,low);mx=max(mx,high)
        prime_lo=F(mn,S)-F(20,2*GRID);prime_hi=F(mx,S)+F(20,2*GRID)
        arch_lo=logs(F(l)/(2*ph))[0]-2-F(2,l*l)-F(1,3*l)
        arch_hi=logs(F(r)/(2*pl))[1]-2+F(1,3*l)+F(1,8*l*l)
        deficit=F(max([0]+[d for x,y,d in rows if x<16*r and y>16*l]),10**6)
        lower=max(-deficit,arch_lo-prime_hi);upper=arch_hi-prime_lo
        lo=F(lower.numerator*1000//lower.denominator,1000)
        hi=F(ceildiv(upper.numerator*1000,upper.denominator),1000)
        check(-CAP<=lo<=lower<=upper<=hi<=CAP and lo<hi,'local interval')
        bound=max(lo*lo,hi*hi)
        check(bound<CAP**2,'strict pointwise gain')
        lin=lo+hi if l!=4250 else F(0)
        con=-lo*hi if l!=4250 else bound
        check(all(0<=lin*x+con<=bound and lin*x+con>=x*x for x in (lo,hi)),'chord endpoints')
        out.append(dict(left=l,right=r,lower=str(lo),upper=str(hi),linear=str(lin),constant=str(con),uniform_max=str(bound),csv_deficit=str(deficit)))
    check(sum((r['right']-r['left'])*GRID for r in out)==16000,'grid coverage')
    largest=max(F(x['uniform_max']) for x in out)
    avg=sum((F(x['uniform_max'])*(x['right']-x['left']) for x in out),F(0))/250
    return dict(schema='NUMERIA.P93V62.CHORDS.1',scope='conditional pointwise bounds; not a finite-head certificate',table_sha256=SHA,grid_cells=16000,grid_step='1/64',fixed_bits=96,global_slope_cap='20',positive_panels=sum(F(x['lower'])>0 for x in out),max_ratio=str(largest/361),width_weighted_ratio=str(avg/361),panels=out,crossing_certified=False)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table');a=p.parse_args();print(json.dumps(run(a.table),indent=2))
