"""Fixed-point directed trigonometric grid and sign-sensitive Schur envelope."""
from fractions import Fraction as F
from math import factorial,isqrt
from hashlib import sha256
from pathlib import Path
import json,csv
from NUMERIA_P93V47_CAPS.symbol_caps import logs,check
S=2**96
PRIMES=((2,2),(3,3),(4,2),(5,5),(7,7),(8,2),(9,3),(11,11),(13,13))
CSV_SHA='2c9111dfbe2c77d2d3775c9d4187e658a6c784b3e416c417b3c59dd907dfb8cc'
LEFT,RIGHT,GRID=4250,4500,64
A,B=F(586,125),F(11)

def ceildiv(a,b):return -(-a//b)
def fixed(lo,hi):return lo.numerator*S//lo.denominator,ceildiv(hi.numerator*S,hi.denominator)
def atan_bounds(q,n=48):
    t=sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n)),F(0))
    return t,t+F(1,(2*n+1)*q**(2*n+1))
def pi_bounds():
    l,h=atan_bounds(5);a,b=atan_bounds(239)
    return 16*l-4*b,16*h-4*a
def cos_interval(lo,hi,pi):
    pl,ph=pi;mid=(lo+hi)//2;pm=(pl+ph)//2
    k=(mid+pm)//(2*pm)
    check(k>=0,'positive phases')
    l,h=lo-2*k*ph,hi-2*k*pl
    x=(l+h)//2;e=max(x-l,h-x)
    check(abs(x)<=4*S,'reduced angle')
    xx=x*x;xl=xx//S;xh=ceildiv(xx,S)
    tl=th=S;sl=sh=S
    for j in range(1,25):
        d=S*(2*j-1)*(2*j)
        tl=tl*xl//d;th=ceildiv(th*xh,d)
        if j%2:sl-=th;sh-=tl
        else:sl+=tl;sh+=th
    return max(-S,sl-1-e),min(S,sh+1+e)
def run(csvpath,budget):
    check(4**50*S<factorial(50),'Taylor remainder')
    pl,ph=pi_bounds();pi=fixed(pl,ph)
    check(F(157,50)<pl<ph<F(22,7),'pi bounds')
    freqs=[];slope=F(0)
    for q,p in PRIMES:
        wl,wh=logs(q);l,h=logs(p)
        r=isqrt(q*S*S);rl=F(r,S);rh=F(r+1,S)
        amp=(2*l/rh,2*h/rl);slope+=amp[1]*wh
        freqs.append((fixed(wl,wh),fixed(*amp)))
    check(slope<18,'global slope')
    min_sample=S*10;min_index=None
    for i in range(LEFT*GRID,RIGHT*GRID):
        t=2*i+1;total=0
        for (wl,wh),(al,ah) in freqs:
            cl,ch=cos_interval(wl*t//(2*GRID),ceildiv(wh*t,2*GRID),pi)
            total+=min(al*cl,al*ch,ah*cl,ah*ch)//S
        if total<min_sample:min_sample=total;min_index=i
    prime_lower=F(min_sample,S)-F(18,2*GRID)
    arch_upper=logs(F(RIGHT)/(2*pl))[1]-2+F(1,3*LEFT)+F(1,8*LEFT**2)
    check(arch_upper<F(4575,1000),'reported arch bound')
    check(arch_upper-prime_lower<B,'positive cap')
    raw=Path(csvpath).read_bytes();check(sha256(raw).hexdigest()==CSV_SHA,'deficit CSV hash')
    rr=list(csv.reader(raw.decode().splitlines()));check(rr[0]==['left16','right16','deficit_micro'],'CSV columns')
    rows=[tuple(map(int,r)) for r in rr[1:]]
    check(all(0<=l<r and d>0 for l,r,d in rows) and all(a[1]<=b[0] for a,b in zip(rows,rows[1:])),'CSV order')
    hits=[d for l,r,d in rows if l<16*RIGHT and r>16*LEFT]
    check(F(max(hits),10**6)<A<B,'negative cap')
    records=[]
    for c in budget['candidates']:
        last=c['bands'][-1];old=F(last['cap']);mu=F(c['tail_floor']);g=F(last['g_upper']);w=F(last['young_weight']);k=g/(mu*w)
        check((last['left'],last['right'])==(LEFT,RIGHT) and B<old,'old cap')
        check(F(last['schur_gram_coefficient_upper'])==k*old**2,'old coefficient')
        records.append({'cut':c['outer_split'],'old_cap':str(old),'cap_positive':str(B),'cap_negative':str(A),'old_coefficient':str(k*old**2),'new_uniform_coefficient':str(k*B**2),'signed_gram_coefficient':str(k*A*B),'signed_L_coefficient':str(k*(B-A)),'uniform_ratio':str(B**2/old**2),'at_zero_ratio':str(A*B/old**2),'at_negative_cap_ratio':str(A**2/old**2)})
    return {'schema':'NUMERIA.P93V50.SIGNED_BAND.1','scope':'last-band exact grid bound and signed Schur envelope; inherited spectral and Binet bounds; no new matrix certificate','grid_cells':(RIGHT-LEFT)*GRID,'bits':96,'grid_step':'1/64','minimum_grid_lower_dyadic':[str(min_sample),-96],'minimum_cell_index':min_index,'prime_sum_lower':str(prime_lower),'arch_minus_beta_upper_decimal_bound':'4.575','positive_symbol_upper':str(B),'negative_symbol_bound':str(A),'max_csv_deficit_micro':max(hits),'csv_sha256':CSV_SHA,'records':records,'crossing_certified':False}
if __name__=='__main__':
    from NUMERIA_P93V49_DIRECT.direct_budget import run as budget
    p=Path(__file__).resolve().parents[1]
    print(json.dumps(run(p/'NUMERIA_P93V39/deficit_2000000.csv',budget()),indent=2))
