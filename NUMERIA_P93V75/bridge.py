"""Exact Schur budget audit. Analytic premises must be replayed independently."""
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path
MU=F(569999999999,10**12)
BETA=F(2,10**9)
TAU=F(1,16000)
N=3230

def check(ok,msg):
    if not ok: raise ArithmeticError(msg)

def bound(w,mu=MU):
    old=F(w['mu']);q=old/mu
    ws=list(map(F,w['outer_weights_new']));ps=w['panels']
    check(len(ws)==9 and sum(ws)==1 and min(ws)>0,'outer weights')
    check(len(ps)==17 and sum(F(p['new_weight']) for p in ps)==1 and all(F(p['new_weight'])>0 for p in ps),'inner weights')
    check(old==F(509999999999,10**12) and mu==MU,'tail floors')
    coeffs=list(map(F,w['early_coefficients']))+[F(p['new_uniform']) for p in ps]
    check(len(coeffs)==23 and min(coeffs)>0,'positive coefficients')
    mx=max(coeffs)*q
    pole=F(48,factorial(2*N))**2/(ws[7]*mu)
    gamma=F(w['gamma_upper']);norm=3200000
    edge=gamma**2*norm**2/(ws[8]*mu)
    check(gamma>0 and mx+pole+edge<BETA,'cross debit bound')
    check(BETA<mu*TAU**2,'elimination norm bound')
    return {'schema':'NUMERIA.P93V75.BRIDGE.1','scope':'conditional on independently replayed analytic premises; no finite-head certification','mu':str(mu),'rho':str(q),'max_cross_spectral_debit_display':float(mx),'cross_operator_debit_upper':str(BETA),'elimination_norm_upper':str(TAU),'coercivity_factor':str(1/(1+TAU)**2),'crossing_certified':False}

def bind(data):
    check(data['schema']=='NUMERIA.P93V71.PLAN.1' and data['cut']==N and data['localization']==600,'V71 plan')
    w=data['optimized_weights'];b=data['block_budget'];d=data['optimized_debit'];old=F(w['mu']);mu=F(b['tail_floor']);q=old/mu
    check(mu==MU and F(data['tail_floor'])==old and F(data['c'])==F(149,100) and F(b['c'])==F(143,100) and mu-old==F(3,50),'localization refund')
    check(data['table_sha256']==w['table_sha256']==b['table_sha256'] and data['spectral_certificate']['status']=='certified','spectral identity')
    ws=list(map(F,w['outer_weights_new']));eps=F(w['epsilon_upper']);gamma=F(w['gamma_upper'])
    ep={};lin={};err=F(0)
    def interval(l,r,x):ep[l]=ep.get(l,F(0))-x;ep[r]=ep.get(r,F(0))+x
    for i,(x,k) in enumerate(zip(data['record']['bands'][:6],w['early_coefficients'],strict=True)):
        k=F(k);check(k==361*F(x['g_upper'])/(old*ws[i])==F(x['coefficient_upper']),'early band debit')
        interval(x['left'],x['right'],k)
    cursor=4250
    for p,c in zip(w['panels'],data['chord_proof']['panels'],strict=True):
        l,r=p['left'],p['right'];lo,hi=F(c['lower']),F(c['upper']);a,z=F(c['linear']),F(c['constant']);k=F(p['new_coefficient'])
        check((l,r)==(c['left'],c['right']) and l==cursor<r and lo<hi,'panel identity');cursor=r
        check(k==F(p['trace_upper'])/(old*ws[6]*F(p['new_weight'])),'internal weighted Cauchy')
        m=max(lo*lo,hi*hi)
        check((a==0 and z==m) if l==4250 else (a==lo+hi and z==-lo*hi),'chord identity')
        check(F(p['new_uniform'])==k*m and F(c['uniform_max'])==m,'uniform chord bound')
        interval(l,r,k*z)
        if a:
            lin[str(l)]=str(k*a);err+=abs(k*a)*F(16*(r-l)*10**41,3*4**240)
    check(cursor==4500,'band coverage')
    const=[[str(t),str(x)] for t,x in sorted(ep.items()) if t and x]
    check(const==d['constant_endpoints'] and lin==d['signed_linear_by_panel'] and err==F(d['extra_GL120_entry_error_exact']),'V65 implementation binding')
    check(b['constant_endpoints']==[[t,str(F(x)*q)] for t,x in const] and b['signed_linear_by_panel']=={t:str(F(x)*q) for t,x in lin.items()} and F(b['extra_GL120_entry_error_exact'])==err*q,'V71 implementation binding')
    check(F(b['edge_total_upper'])==gamma+gamma**2*3200000/(ws[8]*mu),'edge coefficient')
    s=b['scalar_descriptor'];check(F(s['epsilon'])==eps and F(s['tail_floor'])==mu and s['factorial_argument']==6460 and s['numerator']==F(48**2)/ws[7],'pole coefficient')
    check(gamma*3200000+eps+F(72,factorial(6460)**2)<F(1,10**64),'tail extra')
    check(F(b['cross_ratio'])==q and F(b['diagonal_refund'])==F(3,50) and b['diagonal_refund_from_mode_index']==600,'budget binding')
    return {**bound(w,mu),'implementation_binding_verified':True,'table_sha256':data['table_sha256'],'cut':N,'width_exact':data['width_exact']}

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('--weights-only',action='store_true');a=p.parse_args()
    d=json.loads(a.input.read_text());print(json.dumps(bound(d) if a.weights_only else bind(d),indent=2))
