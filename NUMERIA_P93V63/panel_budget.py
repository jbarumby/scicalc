"""V63: integrate local Bessel trace bounds with exact rational weights."""
from fractions import Fraction as F
from NUMERIA_P93V59.trace_budget import trace,ratio
from NUMERIA_P93V57.budget import A,AL,up,expup,check
import json,argparse
CUT=3230
EDGES=(4250,*range(4256,4500,16),4500)
WEIGHTS=(F(1,10000),)*15+(F(14,100),F(1717,2000))

def trace_integrated(n,l,r):
    q=ratio(n,r)
    g,_=trace(n,l,r,q)
    rate=2*AL*(F(2*n)/(A*r)-q)
    z=rate*(r-l)
    check(z>0,'positive integration exponent')
    factor=(1-1/expup(z))/min(z,F(1))
    return min(g,up(g*factor))

def run(proof):
    check(proof['schema']=='NUMERIA.P93V62.CHORDS.1','chord source schema')
    check([(p['left'],p['right']) for p in proof['panels']]==list(zip(EDGES,EDGES[1:])),'partition')
    check(sum(WEIGHTS)==1 and min(WEIGHTS)>0,'Young weights')
    old,_=trace(CUT,4250,4500,ratio(CUT,4500))
    rows=[];total=F(0)
    for p,w in zip(proof['panels'],WEIGHTS,strict=True):
        l,r=p['left'],p['right'];step=F(1,2) if l>=4480 else F(r-l)
        count=F(r-l)/step;check(count.denominator==1,'subdivision')
        g=up(sum((trace_integrated(CUT,F(l)+i*step,F(l)+(i+1)*step) for i in range(int(count))),F(0)))
        total+=g
        effective=g/w;rel=effective/old
        check(0<rel<1,'pointwise improvement on every panel')
        lo,hi=F(p['lower']),F(p['upper']);m=max(lo*lo,hi*hi)
        check(m==F(p['uniform_max']) and m<=361,'chord cap')
        rows.append({'left':l,'right':r,'subcells':int(count),'weight':str(w),'trace_upper':str(g),'effective_trace_upper':str(effective),'ratio_to_old_trace':str(rel),'ratio_display':float(rel),'uniform_multiplier_ratio_to_v61':str(rel*m/361),'uniform_multiplier_ratio_display':float(rel*m/361)})
    maxrel=max(F(x['ratio_to_old_trace']) for x in rows)
    maxcoeff=max(F(x['uniform_multiplier_ratio_to_v61']) for x in rows)
    check(total<old and maxrel<1,'global gain')
    return {'schema':'NUMERIA.P93V63.PANELS.1','scope':'rational concentration and weighted Cauchy bounds at fixed cut; conditional on V62 chord proof; no finite-head certification','cut':CUT,'table_sha256':proof['table_sha256'],'old_trace_upper':str(old),'sum_trace_upper':str(total),'sum_trace_ratio_display':float(total/old),'max_effective_trace_ratio':str(maxrel),'max_effective_trace_ratio_display':float(maxrel),'max_uniform_multiplier_ratio_to_v61':str(maxcoeff),'max_uniform_multiplier_ratio_display':float(maxcoeff),'max_uniform_multiplier_ratio_to_v62_display':float(maxcoeff/F(proof['max_ratio'])),'panels':rows,'crossing_certified':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('chords');a=p.parse_args();print(json.dumps(run(json.load(open(a.chords))),indent=2))
