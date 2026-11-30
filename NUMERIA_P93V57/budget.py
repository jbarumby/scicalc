"""V57: rational analytic budgets; no matrix or crossing assertion."""
from fractions import Fraction as F
from math import factorial,isqrt
from functools import lru_cache
import json
from NUMERIA_P93V46_BANDS.bands import up,expup,check

@lru_cache(None)
def log_unit(x):
    y=(x-1)/(x+1); n=100
    s=2*sum((y**(2*k+1)/(2*k+1) for k in range(n)),F(0))
    return s,s+2*y**(2*n+1)/((2*n+1)*(1-y*y))
def log(x):
    x=F(x);check(x>0,'log domain');k=0
    while x>2:x/=2;k+=1
    while x<1:x*=2;k-=1
    a,b=log_unit(x);l,h=log_unit(F(2))
    return (a+k*l,b+k*h) if k>=0 else (a+k*h,b+k*l)
def sqrt_bounds(q):
    scale=10**20;r=isqrt(q*scale**2);return F(r,scale),F(r+1,scale)
def amp(q,p):
    l,h=log(p);s,t=sqrt_bounds(q);return l/t,h/s
P=((2,2),(3,3),(4,2),(5,5),(7,7),(8,2),(9,3),(11,11),(13,13),(16,2))
A=F(1416607,10**6); AL=F(1416606,10**6); CAP=F(1417,1000)
C=F(1418,1000); ALPHA=F(347,1000); GAMMA=F(5,10**76); T=4500; OMEGA=10**7; ETA=F(8,15); PI_L=F(157,50); PI_U=F(22,7); EDGES=(0,500,1000,2000,3000,4000,4250,4500)
W=(F(1,1024),)*6+(1-6*F(1,1024)-2*F(1,9),F(1,9),F(1,9))
def band(n,l,r,rho):
    d=rho-1/rho; z=A*r*d
    base=up(2*rho**(-4*n)/(d*(1-rho**-4)))
    if l:
        fac=min(F(1),PI_U/(4*AL*l*d))
        return up(base*expup(z)*fac*(1-1/expup(A*(r-l)*d)))
    return up(base*(expup(z/2)+PI_U*expup(z)/(2*AL*r*d)))
CANDIDATES={n:tuple(F(i,1000) for i in r) for n,r in {3200:[1115,18019,8925,4285,2633,1656,1426,1115],3205:[1129,18047,8939,4293,2638,1661,1432,1129],3210:[1141,18075,8954,4300,2644,1667,1439,1141],3220:[1165,18132,8982,4315,2655,1678,1452,1165],3230:[1186,18189,9011,4330,2666,1689,1464,1186],3250:[1225,18302,9068,4360,2687,1710,1488,1225],3300:[1307,18585,9211,4434,2742,1763,1547,1307],3425:[1470,19293,9568,4620,2877,1889,1682,1470]}.items()}
def run():
    l17,h17=log(17);scale=10**90;z=(h17/2+F(1,4*10**76))*scale
    a=F(-(-z.numerator//z.denominator),scale)
    check(AL<a<A<CAP and 2*a>h17 and 2*a-l17<F(1,10**76) and 2*a<log(19)[0],'width')
    check(2*CAP*expup(CAP)<15 and CAP*expup(CAP)<9,'poles')
    mass=sum(2*amp(q,p)[1] for q,p in P);k=amp(17,17)[1]
    check(mass<11 and 2*amp(16,2)[1]<ALPHA,'prime mass')
    far=log(F(OMEGA)/(2*PI_U))[0]-F(2,OMEGA**2)-F(1,3*OMEGA)-mass-2-k*(1+1/ETA)
    check(far>F(139,10000),'far absorption')
    check(4*k*(1+ETA)*F(1,10**76)<GAMMA,'gamma')
    norm=3_200_000;check(F(OMEGA)/PI_L<norm,'edge norm')
    epsilon=4*k*(1+ETA)*F(1,10**76)**3*OMEGA**3/(9*PI_L)
    S=2**20;old=(1387*S+999)//1000;new=(1417*S+999)//1000
    c=F(1387,1000)*F(new,old);check(c<C,'rescaled Schur cap')
    reserve=2-ALPHA-C;check(reserve==F(235,1000),'reserve')
    re=F(17,128)
    check(log(9)[1]<F(9,4) and -log(re)[0]<F(9,4),'near log bound')
    check(F(9,4)+PI_U/2+1/(2*re)+1/(12*re*re)<15,'near digamma')
    check(log(2300)[1]<8 and -log(F(3,4))[0]<8,'far shifted log bound')
    check(8+PI_U/2+F(2,3)+F(4,27)+F(16,7)<15,'far digamma')
    check(log(PI_U)[1]<F(6,5) and log(16)[1]<F(278,100),'log caps')
    env=[]
    for y,limit in [(F(15,64),10**4),(F(15),10**41)]:
        h=15+F(6,5)+2+ALPHA+11*expup(F(278,100)*y)
        bound=up(2*A/PI_L*expup(2*A*y)*h)
        check(bound<limit,'GL envelope')
        env.append({'imag_cap':str(y),'envelope_upper_dyadic':str(bound),'display':float(bound),'historical_envelope':str(limit)})
    err=F(16,3*4**240)*(16*10**4+(T-16)*10**41)
    check(err<F(1,10**99),'GL120 error')
    check(sum(W)==1 and min(W)>0,'Young weights')
    rows=[]
    for n,rs in CANDIDATES.items():
        g=band(n,0,T,rs[0]);extra=GAMMA*norm+epsilon+F(72,factorial(2*n)**2)
        check(extra<F(1,10**64),'tail extra')
        check(18+2*ALPHA<19,'low multiplier cap')
        mu=F(23,100)
        if reserve-19*g-extra<=mu:
            rows.append({'N':n,'full_g_upper':str(g),'full_g_display':float(g),'floor_023_certified':False});continue
        bands=[]
        for l,r,rho,w in zip(EDGES,EDGES[1:],rs[1:],W):
            gg=max(F(1,10**1000),band(n,l,r,rho));coeff=19**2*gg/(w*mu)
            bands.append({'left':l,'right':r,'rho':str(rho),'g_upper':str(gg),'weight':str(w),'coefficient_upper':str(coeff),'coefficient_display':float(coeff)})
        mx=max(F(b['coefficient_upper']) for b in bands)
        rows.append({'N':n,'full_rho':str(rs[0]),'full_g_upper':str(g),'full_g_display':float(g),'floor_023_certified':True,'mu':str(mu),'bands':bands,'max_gram_coefficient_upper':str(mx),'max_gram_coefficient_display':float(mx),'pole_coefficient_upper_formula':f'9*(48/({2*n})!)^2/(23/100)','edge_total_coefficient_upper':str(GAMMA+GAMMA**2*norm/(W[-1]*mu))})
    return {'schema':'NUMERIA.P93V57.ANALYTIC.1','scope':'conditional on historical nine-term deficit and localization proofs; no new matrix or crossing certificate','width_exact':str(a),'width_upper':str(A),'spatial_width_cap':str(CAP),'c_upper':str(C),'alpha':str(ALPHA),'reserve':str(reserve),'omega':OMEGA,'far_slack_lower_display':float(far),'gamma_upper':str(GAMMA),'edge_norm_upper':norm,'epsilon_upper_exact':str(up(epsilon)),'epsilon_upper_display':float(epsilon),'gl120':{'envelopes':env,'panels':345,'entry_error_exact':str(err),'entry_error_display':float(err)},'candidates':rows,'crossing_certified':False}
if __name__=='__main__':print(json.dumps(run(),indent=2))
