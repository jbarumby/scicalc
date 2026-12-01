"""Convert optimized weights to the signed GL/Wronskian debit."""
from fractions import Fraction as F
from math import factorial
from NUMERIA_P93V57.budget import check,W
from .optimize import optimize,NEW,MU

def scalar_value(proof):
    d=proof['scalar_descriptor']
    check(d['factorial_argument']==6460 and d['numerator']==48**2*1024 and F(d['tail_floor'])==MU and d['epsilon']==proof['epsilon_upper'],'scalar descriptor')
    return F(d['epsilon'])+F(d['numerator'],factorial(6460)**2)/MU

def derive(data,proof):
    check(data['cut']==proof['cut']==3230 and data['table_sha256']==proof['table_sha256'] and data['width_exact']==proof['width_exact'] and F(data['tail_floor'])==MU,'fixed plan')
    check(data['spectral_certificate']['status']=='certified','spectral replay')
    old=data['record']['bands'][-1]
    weights={int(t):F(w) for t,w in data['cross_endpoints']}
    def interval(l,r,w):
        weights[l]=weights.get(l,F(0))-w;weights[r]=weights.get(r,F(0))+w
    interval(4250,4500,-F(old['coefficient_upper']))
    linears={};err=F(0)
    for c,p in zip(data['chord_proof']['panels'],proof['panels'],strict=True):
        l,r=c['left'],c['right']
        check((l,r)==(p['left'],p['right']),'panel binding')
        k=F(p['new_coefficient']);check(0<k<=F(p['old_coefficient']),'debit dominance')
        linear,constant=F(c['linear']),F(c['constant'])
        interval(l,r,k*constant)
        if linear:
            check((l-16)%16==0 and r==min(l+16,4500),'GL panel alignment')
            linears[str(l)]=str(k*linear)
            err+=abs(k*linear)*F(16*(r-l)*10**41,3*4**240)
    return {'schema':'NUMERIA.P93V65.DEBIT.1','constant_endpoints':[[str(t),str(w)] for t,w in sorted(weights.items()) if t and w],
            'signed_linear_by_panel':linears,'extra_GL120_entry_error_exact':str(err),'dominates_v63':True}
def attach(data):
    proof=optimize(data['chord_proof'],data['panel_proof'])
    data['optimized_weights']=proof;data['optimized_debit']=derive(data,proof)
    data['schema']='NUMERIA.P93V65.PLAN.1'
    return data
