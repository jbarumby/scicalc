"""Change only the final-band Schur debit. All arithmetic is rational."""
from fractions import Fraction as F
from NUMERIA_P93V57.budget import check
from .chords import run, EDGES

def derive(data,proof):
    check(data['table_sha256']==proof['table_sha256'] and data['spectral_certificate']['status']=='certified','authenticated spectral table')
    last=data['record']['bands'][-1]
    check((last['left'],last['right'])==(4250,4500),'last band')
    k=F(last['coefficient_upper'])/361
    check(k>0,'positive coefficient')
    weights={int(t):F(w) for t,w in data['cross_endpoints']}
    def interval(l,r,weight):
        weights[l]=weights.get(l,F(0))-weight;weights[r]=weights.get(r,F(0))+weight
    interval(4250,4500,-361*k)
    linears={};err=F(0)
    check([(x['left'],x['right']) for x in proof['panels']]==list(zip(EDGES,EDGES[1:])),'panel partition')
    for row in proof['panels']:
        l,r=row['left'],row['right']
        lo,hi=F(row['lower']),F(row['upper'])
        linear,constant=F(row['linear']),F(row['constant'])
        bound=max(lo*lo,hi*hi)
        check(-19<=lo<hi<=19 and bound<361,'symbol cap')
        if l==4250:check(linear==0 and constant==bound,'partial panel')
        else:
            check((l-16)%16==0 and r==min(l+16,4500),'GL panel alignment')
            check(linear==lo+hi and constant==-lo*hi,'chord identity')
        check(all(x*x<=linear*x+constant<=bound for x in (lo,hi)),'nonnegative dominance at endpoints')
        interval(l,r,k*constant)
        if linear:
            linears[str(l)]=str(k*linear)
            err+=abs(k*linear)*F(16*(r-l)*10**41,3*4**240)
    return {'schema':'NUMERIA.P93V62.DEBIT.1','last_band_multiplier':str(k),
            'constant_endpoints':[[str(t),str(w)] for t,w in sorted(weights.items()) if t and w],
            'signed_linear_by_panel':linears,'extra_GL120_entry_error_exact':str(err),
            'max_last_band_coefficient_ratio':proof['max_ratio'],
            'dominates_base_v61':True}

def attach(data,table):
    proof=run(table);data['chord_proof']=proof;data['chord_debit']=derive(data,proof)
    data['schema']='NUMERIA.P93V62.PLAN.1'
    return data
