"""Reweight V62 chords using rigorous trace bounds and internal Young weights."""
from fractions import Fraction as F
from NUMERIA_P93V57.budget import W,check
from .panel_budget import run,CUT,EDGES,WEIGHTS

def derive(data,proof,panels):
    check(data['cut']==CUT and data['table_sha256']==proof['table_sha256']==panels['table_sha256'],'fixed model and table')
    check(data['spectral_certificate']['status']=='certified','certified spectral table')
    last=data['record']['bands'][-1]
    old=F(panels['old_trace_upper']);mu=F(data['tail_floor'])
    k=F(last['coefficient_upper'])/361
    check((last['left'],last['right'])==(4250,4500) and k==old/(W[6]*mu),'old last-band binding')
    weights={int(t):F(w) for t,w in data['cross_endpoints']}
    def interval(l,r,w):
        weights[l]=weights.get(l,F(0))-w;weights[r]=weights.get(r,F(0))+w
    interval(4250,4500,-361*k)
    linears={};err=F(0)
    check(len(proof['panels'])==len(panels['panels'])==len(WEIGHTS),'all panels')
    for j,(row,b,w) in enumerate(zip(proof['panels'],panels['panels'],WEIGHTS,strict=True)):
        l,r=row['left'],row['right'];lo,hi=F(row['lower']),F(row['upper'])
        check((l,r)==(b['left'],b['right'])==(EDGES[j],EDGES[j+1]) and F(b['weight'])==w,'panel binding')
        rel=F(b['trace_upper'])/(w*old)
        check(rel==F(b['ratio_to_old_trace']) and 0<rel<1,'weighted Cauchy improvement')
        linear,constant=F(row['linear']),F(row['constant'])
        check(all(x*x<=linear*x+constant<=361 for x in (lo,hi)),'nonnegative chord')
        if l==4250:check(linear==0 and constant==max(lo*lo,hi*hi),'partial panel')
        else:check((l-16)%16==0 and r==min(l+16,4500) and linear==lo+hi and constant==-lo*hi,'signed GL panel')
        coeff=k*rel
        interval(l,r,coeff*constant)
        if linear:
            linears[str(l)]=str(coeff*linear)
            err+=abs(coeff*linear)*F(16*(r-l)*10**41,3*4**240)
    return {'schema':'NUMERIA.P93V63.DEBIT.1','constant_endpoints':[[str(t),str(w)] for t,w in sorted(weights.items()) if t and w],
            'signed_linear_by_panel':linears,'extra_GL120_entry_error_exact':str(err),
            'dominates_v62_at_fixed_cut':True}

def attach(data):
    proof=data['chord_proof'];p=run(proof)
    data['panel_proof']=p;data['panel_debit']=derive(data,proof,p);data['schema']='NUMERIA.P93V63.PLAN.1'
    return data
