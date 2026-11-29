"""Exact panelwise cross budget; independent of Arb matrix assembly."""
from fractions import Fraction as F
import json
from NUMERIA_P93V46_BANDS.bands import A_UP,A_LO,WIDTH,up,expup,check
EDGES=(4250,*range(4256,4500,16),4500)
RHOS=tuple(F(x,1000) for x in (1444,1429,1413,1397,1381,1365,1348,1331,1313,1295,1277,1257,1237,1216,1193,1169,1161))
WEIGHTS=(F(1,1500),)*15+(F(18,100),F(81,100))
N=3150
G_OLD=F(8,10**8)

def run():
    check(A_LO<WIDTH<A_UP,'width')
    check(len(RHOS)==len(WEIGHTS)==len(EDGES)-1 and sum(WEIGHTS)==1 and min(WEIGHTS)>0,'weights')
    rows=[]
    for l,r,rho,w in zip(EDGES,EDGES[1:],RHOS,WEIGHTS):
        d=rho-1/rho
        # exp(a*r*d)-exp(a*l*d) <= exp(A_UP*r*d)*(1-1/expup(A_UP*(r-l)*d)).
        b=min(F(1),F(22,7)/(4*A_LO*l*d))
        g=up(2*rho**(-4*N)*expup(A_UP*r*d)*(1-1/expup(A_UP*(r-l)*d))*b/(d*(1-rho**-4)))
        effective=g/w
        check(0<effective<G_OLD,'strict improvement')
        rows.append(dict(left=l,right=r,rho=str(rho),concentration_upper=str(g),internal_weight=str(w),effective_g_upper=str(effective),ratio_to_v51=str(effective/G_OLD)))
    mx=max(F(r['effective_g_upper']) for r in rows)
    check(mx<F(65,10**9),'global max')
    return dict(schema='NUMERIA.P93V52.PANEL_BUDGET.1',scope='conditional exact panelwise cross majorant for both parities; no matrix positivity assertion',cut=N,old_g=str(G_OLD),max_effective_g=str(mx),max_ratio_to_v51=str(mx/G_OLD),panels=rows,crossing_certified=False)
if __name__=='__main__': print(json.dumps(run(),indent=2))
