"""Conditional V77 width stability; only exact scalar arithmetic is certified here."""
from fractions import Fraction as F
import json, argparse
try:
    from NUMERIA_P93V76.stability import constants as base, log, amp_upper, P, OMEGA, ETA, PI_U, A_LO, A_HI, BRIDGE, MU, LOSS, check
except ModuleNotFoundError:
    from stability import constants as base, log, amp_upper, P, OMEGA, ETA, PI_U, A_LO, A_HI, BRIDGE, MU, LOSS, check

HMAX=F(1,10**18)
R=10**18
S=23
M=12
J=50
L=F(139,10000)
TAU=F(1,16000)
K=28+S*OMEGA
B=K+1

def constants():
    base()
    terms=P+((17,17),)
    totals=[sum((2*amp_upper(q,p)*log(q)[1]**j for q,p in terms),F(0)) for j in (0,1,2)]
    check(totals[0]<M and totals[1]<S and totals[2]<J,'mass, first and second moment')
    mass=sum((2*amp_upper(q,p) for q,p in P),F(0));k=amp_upper(17,17)
    far=log(F(OMEGA)/(2*PI_U))[0]-F(2,OMEGA**2)-F(1,3*OMEGA)-mass-2-k*(1+1/ETA)
    check(far>L,'positive surplus at Omega')
    end=L+log(F(R,OMEGA))[0]
    check(L>S*HMAX*OMEGA and end>S*HMAX*R and end>2*M,'concavity endpoints and far absorption')
    check(F(J,2)*HMAX*OMEGA**2<1,'second-order bound')
    check(4*HMAX*B<MU/2,'tail absorption')
    # Constant even basis: |F phi_0(t)|^2 <= 2/(a*t^2).
    # The |t| moment below 1 costs at most 1 by Parseval.
    v0=28+S*(1+2*log(OMEGA)[1]/(F(157,50)*A_LO))+F(J,2)*HMAX*OMEGA**2
    check(v0<220 and 2*v0+4*B*TAU**2<444,'illustrative constant-mode debit')
    return {'schema':'NUMERIA.P93V77.DIRECTIONAL.1','scope':'conditional on V75 and V76 functional premises; exact scalar checks only','mass_display':float(totals[0]),'first_moment_display':float(totals[1]),'second_moment_display':float(totals[2]),'h_max':str(HMAX),'cutoff':OMEGA,'concavity_right_endpoint':R,'surplus_at_cutoff_lower_display':float(far),'surplus_at_right_lower_display':float(end),'scalar_loss':K,'directional_norm_upper':B,'scalar_improvement_display':float(F(LOSS,K)),'constant_mode_debit_upper':220,'constant_mode_after_schur_upper':444,'crossing_certified':False}

def extension(a,alpha):
    constants();a,alpha=F(a),F(alpha)
    check(A_LO<a<A_HI and log(17)[1]<2*a and alpha>0,'assumed complete head floor and width')
    m=BRIDGE*min(alpha,MU);h=min(HMAX,m/(2*K));b=a*(1+h)
    check(2*b<log(19)[0] and m-K*h>=m/2,'conditional extension')
    return {'schema':'NUMERIA.P93V77.EXAMPLE.1','scope':'hypothetical alpha, not authenticated','assumed_alpha':str(alpha),'width_increment':str(a*h),'width_increment_display':float(a*h),'ratio_increment':str(h),'new_floor':str(m/2),'crossing_certified':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--width');p.add_argument('--assumed-alpha');a=p.parse_args()
    if bool(a.width)!=bool(a.assumed_alpha):p.error('both arguments required')
    print(json.dumps(extension(a.width,a.assumed_alpha) if a.width else constants(),indent=2))
