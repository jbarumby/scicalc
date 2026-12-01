"""Exact scalar checks for the conditional dilation-stability lemma.
No finite-head certificate is generated or accepted by this module.
"""
from fractions import Fraction as F
from math import isqrt, factorial
import argparse, json
from functools import lru_cache

R=10**20
OMEGA=10**7
ETA=F(8,15)
PI_U=F(22,7)
A_LO=F(1416606,10**6)
A_HI=F(1416607,10**6)
RATIO_MAX=F(101,100)
P=((2,2),(3,3),(4,2),(5,5),(7,7),(8,2),(9,3),(11,11),(13,13),(16,2))
BRIDGE=F(256000000,256032001)
MU=F(569999999999,10**12)
LOSS=39*R+28

def check(ok,msg):
    if not ok: raise ArithmeticError(msg)

@lru_cache(None)
def log_unit(x):
    check(1<=x<=2,'log unit domain')
    y=(x-1)/(x+1);n=100
    s=2*sum((y**(2*k+1)/(2*k+1) for k in range(n)),F(0))
    return s,s+2*y**(2*n+1)/((2*n+1)*(1-y*y))

def log(x):
    x=F(x);check(x>0,'log domain');k=0
    while x>2:x/=2;k+=1
    while x<1:x*=2;k-=1
    a,b=log_unit(x);l,h=log_unit(F(2))
    return (a+k*l,b+k*h) if k>=0 else (a+k*h,b+k*l)

def amp_upper(q,p):
    scale=10**20
    return log(p)[1]/F(isqrt(q*scale**2),scale)

def constants():
    # Machin's identity pi=16 atan(1/5)-4 atan(1/239).
    def at(q,n):return sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n)),F(0))
    check(16*at(5,9)-4*at(239,8)<PI_U,'pi upper bound')
    check(A_LO<A_HI and 2*A_HI*RATIO_MAX<log(19)[0] and A_HI*RATIO_MAX<F(3,2),'support avoids 19')
    mass=sum((2*amp_upper(q,p) for q,p in P),F(0));k=amp_upper(17,17)
    check(mass<11 and k<1 and mass+2*k<13 and log(17)[1]<3,'prime amplitude and slope')
    check(R>OMEGA and R>1500000,'high cutoff exceeds all deficit cells and edge split')
    # Far lower bound from V57 Binet inequality; retained surplus before discarding it.
    far=log(F(R)/(2*PI_U))[0]-F(2,R**2)-F(1,3*R)-mass-2-k*(1+1/ETA)
    check(far>26,'high-frequency absorption')
    # exp(3/2) < 5 via positive Taylor terms and a geometric tail.
    x=F(3,2);n=12
    ex=sum((x**j/factorial(j) for j in range(n)),F(0))+(x**n/factorial(n))/(1-x/(n+1))
    check(ex<5 and F(1,2)+A_HI/2<F(5,4),'pole derivative bound')
    check(BRIDGE==1/(1+F(1,16000))**2 and LOSS==39*R+3+25,'loss and bridge constants')
    return {'schema':'NUMERIA.P93V76.CONSTANTS.1','scope':'conditional dilation theorem; no head or crossing certificate', 'cutoff':R,'ratio_max':str(RATIO_MAX),'regular_mass_upper_display':float(mass),'all_mass_upper_display':float(mass+2*k),'retained_high_surplus_lower_display':float(far),'retained_high_surplus_certified_gt':26,'archimedean_log_derivative_upper':3,'pole_derivative_upper':25,'loss_per_ratio_increment':LOSS,'bridge_factor':str(BRIDGE),'crossing_certified':False}

def extension(a,alpha):
    """Illustrate the theorem for an EXTERNALLY proven full-head floor alpha.
    Supplying a rational alpha does not authenticate it.
    """
    constants();a,alpha=F(a),F(alpha)
    check(A_LO<a<A_HI and log(17)[1]<2*a and alpha>0,'crossing width and positive assumed full-head floor')
    m=BRIDGE*min(alpha,MU)
    h=min(RATIO_MAX-1,m/(2*LOSS))
    b=a*(1+h)
    check(2*b<log(19)[0] and m-LOSS*h>=m/2,'conditional extension')
    return {'schema':'NUMERIA.P93V76.CONDITIONAL_EXTENSION.1','scope':'illustration; alpha not authenticated; assumes V75 full-head closure and its retained surplus','width_a':str(a),'assumed_alpha':str(alpha),'minorant_floor_m':str(m),'ratio_increment':str(h),'width_increment':str(b-a),'width_b':str(b),'new_floor_lower':str(m/2),'crossing_certified':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--width');p.add_argument('--assumed-alpha');a=p.parse_args()
    if bool(a.width)!=bool(a.assumed_alpha):p.error('supply both width and assumed alpha or neither')
    print(json.dumps(extension(a.width,a.assumed_alpha) if a.width else constants(),indent=2))
