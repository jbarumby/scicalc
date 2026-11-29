"""Integer-directed spherical Bessel bounds and a finite-rank tail split."""
from fractions import Fraction as F
import json
from math import factorial
A_LO=F(1386294361119890,10**15)
A_UP=F(1386294361119891,10**15)
WIDTH=F('69314718055994530941723212145817656807550013436025525412068000949339362197/50000000000000000000000000000000000000000000000000000000000000000000000000')
BITS=16384
S=1<<BITS
PI_LO=F(157,50)

def check(ok,msg):
    if not ok: raise ArithmeticError(msg)

def ceildiv(a,b): return -(-a//b)

def bessel_upper(n,x):
    # j_n(x)=x^n/(2n+1)!! * sum (-1)^k x^(2k)/(2^k k! prod_{j=1}^k(2n+2j+1)).
    a,b=x.numerator,x.denominator
    pl=ph=S
    for j in range(1,n+1):
        den=b*(2*j+1)
        pl=pl*a//den; ph=ceildiv(ph*a,den)
    tl=th=S; sl=sh=S
    for k in range(1,30000):
        den=2*b*b*k*(2*n+2*k+1)
        tl=tl*a*a//den; th=ceildiv(th*a*a,den)
        if k%2: sl-=th;sh-=tl
        else: sl+=tl;sh+=th
        next_den=2*b*b*(k+1)*(2*n+2*(k+1)+1)
        if 2*a*a<next_den and th<=4:
            rem=ceildiv(th*a*a,next_den)
            sl-=rem;sh+=rem
            break
    else: raise ArithmeticError('series did not terminate')
    check(0<sl<=sh,'positive series enclosure')
    return F(ceildiv(ph*sh,1<<(2*BITS-128)),1<<128), k

def trace_bound(N,left,right,q):
    n=2*N; x=A_UP*right
    # r_m=1/((2m+3)/x-r_(m+1)); eventual positive ratios tend to zero.
    check(0<q<1 and x<n and (2*n+3)/x-q>=1/q,'ratio invariant')
    j,k=bessel_upper(n,x)
    z=q**4
    normfactor=(2*n+1)/(1-z)+4*z/(1-z)**2
    check(F(2*n+3,2*n+1)*q*q<1,'parity')
    rate=2*A_LO*(n/x-q)
    check(rate>0,'positive derivative rate')
    g=2*A_UP/PI_LO*j*j*normfactor*min(F(right-left),1/rate)
    g=F(ceildiv(g.numerator*2**128,g.denominator),2**128)
    return {'excluded_modes':N,'left':left,'right':right,'ratio_upper':str(q),'first_bessel_upper':str(j),'series_terms':k,'trace_upper':str(g),'trace_upper_display':float(g)}

def run():
    check(A_LO<WIDTH<A_UP,'width')
    rows=[]
    for N,q in [(3150,F(87,100)),(3158,F(86,100)),(3166,F(84,100))]:
        for l,r in [(4480,4496),(4496,4500),(4480,4500)]:
            rows.append(trace_bound(N,l,r,q))
    return {'schema':'NUMERIA.P93V53.TAIL_KERNEL.1','scope':'trace upper bound of parity Fourier tail, conditional on historical normalization; no new head positivity','rows':rows}
if __name__=='__main__':print(json.dumps(run(),indent=2))
