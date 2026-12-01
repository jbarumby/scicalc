"""Rank split of the two final panels; explicit rank cost is not omitted."""
from fractions import Fraction as F
import argparse,json
from NUMERIA_P93V57.budget import check
from NUMERIA_P93V63.panel_budget import trace_integrated
CUT=3230
RANKS=(0,4,8,16,32)
LAST=((4480,4496),(4496,4500))

def run(chords,panels,weights):
    check(chords['table_sha256']==panels['table_sha256']==weights['table_sha256'],'table identity')
    check(panels['cut']==weights['cut']==CUT and weights['schema']=='NUMERIA.P93V65.WEIGHTS.1','fixed plan')
    mu=F(weights['mu']);outer=F(weights['outer_weights_new'][6]);check(mu>0 and outer>0,'positive parameters')
    sources=list(zip(chords['panels'][-2:],panels['panels'][-2:],weights['panels'][-2:],strict=True))
    result=[]
    for rank in RANKS:
        rows=[]
        for (l,r),(c,p,w) in zip(LAST,sources,strict=True):
            check(all((x['left'],x['right'])==(l,r) for x in (c,p,w)),'panel binding')
            old=F(p['trace_upper']);v=F(w['new_weight']);mult=1/(mu*outer*v)
            check(old==F(w['trace_upper']) and old*mult==F(w['new_coefficient']),'old coefficient identity')
            # Q_(N+r) is a subprojection of Q_N. Take the smaller valid bound.
            g=min(old,trace_integrated(CUT+rank,F(l),F(r))) if rank else old
            check(0<g<=old,'residual trace')
            rows.append({'left':l,'right':r,'old_trace_upper':str(old),'residual_trace_upper':str(g),'residual_ratio_display':float(g/old),'old_trace_display':float(old),'residual_trace_display':float(g),'explicit_weight':str(mult),'residual_coefficient':str(g*mult),'refunded_chord_coefficient':str((old-g)*mult),'residual_uniform_display':float(g*mult*F(c['uniform_max']))})
        result.append({'rank_per_panel':rank,'explicit_columns_per_parity':2*rank,'panels':rows,'max_residual_uniform_display':max(x['residual_uniform_display'] for x in rows)})
    return {'schema':'NUMERIA.P93V66.RANK_BUDGET.1','scope':'conditional residual trace bounds only; explicit rank debit mandatory, no dominance or crossing claim','cut':CUT,'table_sha256':weights['table_sha256'],'ranks':result,'crossing_certified':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('chords');p.add_argument('panels');p.add_argument('weights');a=p.parse_args()
    print(json.dumps(run(*(json.load(open(x)) for x in (a.chords,a.panels,a.weights))),indent=2))
