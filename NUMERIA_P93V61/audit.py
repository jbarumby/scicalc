"""Independent checks of the analytic constants in the prime-17 Schur plan."""
from fractions import Fraction as F
from math import factorial
import csv
from hashlib import sha256
from pathlib import Path
from flint import arb,acb,ctx
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V57.budget import (run as old_budget, check, P, A, AL, CAP, W, T, OMEGA, ETA, EDGES, band)
from NUMERIA_P93V59.trace_budget import trace, ratio
from .scalar import decode as scalar_decode

def ball(x):
    x=F(x);return arb(x.numerator)/x.denominator

def audit(data,table):
    check(data['cut']==3230 and data['T']==T and data['omega']==OMEGA and data['localization']==600,'fixed analytic model')
    check(tuple(P)==((2,2),(3,3),(4,2),(5,5),(7,7),(8,2),(9,3),(11,11),(13,13),(16,2)),'regular prime powers')
    check(F(data['c'])==F(149,100) and sum(W)==1 and min(W)>0,'localization and weights')
    a=F(data['width_exact']);mu=F(data['tail_floor']);n=data['cut']
    raw=Path(table).read_bytes();table_hash=sha256(raw).hexdigest()
    sp,sc=data['spectral_certificate'],data['schur_certificate']
    check(table_hash==data['table_sha256']==sp['table_sha256']==sc['table_sha256'],'spectral table identity')
    check(sp['status']=='certified' and sp['start']==1600 and sp['stop']==1500000,'full spectral coverage')
    check(F(sc['c_exact'])<F(data['c']) and F(sc['c_used'])==F(data['c']),'exact localization')
    check(all(F(int(sp[k][0]))*F(2)**int(sp[k][1])>0 for k in ('minimum_omitted_lower_dyadic','minimum_listed_lower_dyadic','tail_margin_lower_dyadic')),'positive spectral margins')
    old=old_budget()
    check(data['width_exact']==old['width_exact'] and data['quadrature']==old['gl120'] and data['quadrature_order']==120,'GL120 binding')
    gamma=F(old['gamma_upper']);eps=F(old['epsilon_upper_exact']);norm=old['edge_norm_upper']
    with ctx.workprec(512):
        width=ball(a);delta=2*width-arb(17).log()
        check(0<delta<ball(F(1,10**76)) and 2*width<arb(19).log() and ball(AL)<width<ball(A),'rational crossing width')
        mass=sum((2*arb(p).log()/arb(q).sqrt() for q,p in P),arb(0))
        lo=-(arb(1)/4).digamma()+arb.pi().log()+2+mass
        hi=acb(arb(1)/4,arb(T)/2).digamma().real-arb.pi().log()-2+mass
        low=max(lo.upper(),hi.upper())
        check(low<19,'independent ten-term low symbol cap')
        k=arb(17).log()/arb(17).sqrt()
        far=(arb(OMEGA)/(2*arb.pi())).log()-2/arb(OMEGA)**2-1/(3*arb(OMEGA))-mass-2-k*(1+1/ball(ETA))
        check(far>0 and 4*k*(1+ball(ETA))*delta<ball(gamma),'edge absorption and rank coefficient')
        check(4*k*(1+ball(ETA))*delta**3*arb(OMEGA)**3/(9*arb.pi())<ball(eps),'edge scalar')
        check(arb(OMEGA)/arb.pi()<norm,'edge norm')
        check(2*width*width.exp()<15 and 2*width*width.sinh()<9,'pole constants')
        directed={'low_symbol_cap_upper_dyadic':dyadic(low),'far_slack_lower_dyadic':dyadic(far.lower()),
                  'delta_lower_dyadic':dyadic(delta.lower()),'delta_upper_dyadic':dyadic(delta.upper())}
    reader=csv.reader(raw.decode().splitlines());check(next(reader)==['left16','right16','deficit_micro'],'table format')
    early=[(l,r,d) for l,r,d in (tuple(map(int,row)) for row in reader) if l<16*T]
    check(early and all(1600*16<=l<r<=16*T for l,r,d in early),'early cells')
    stop=F(max(r for l,r,d in early),16);peak=F(max(d for l,r,d in early),10**6)
    g,_=trace(n,1600,stop,ratio(n,stop))
    loss=peak*g+19*band(n,0,1600,F(4))
    extra=gamma*norm+eps+F(72,factorial(2*n)**2)
    check(extra<F(1,10**64) and 2-F(data['c'])-loss-F(1,10**64)>mu>0,'infinite tail floor')
    rec=data['record'];check(F(rec['mu'])==mu and len(rec['bands'])==7,'cross budget')
    prior=next(x for x in old['candidates'] if x['N']==n)
    for i,(b,b0) in enumerate(zip(rec['bands'],prior['bands'],strict=True)):
        check((b['left'],b['right'])==(EDGES[i],EDGES[i+1]) and F(b['weight'])==W[i],'band and weight')
        concentration=F(b0['g_upper']) if i<6 else trace(n,4250,T,ratio(n,T))[0]
        check(F(b['coefficient_upper'])>=19**2*concentration/(W[i]*mu),'directional Gram debit')
    check(F(rec['edge_total_coefficient_upper'])>=gamma+gamma**2*norm/(W[8]*mu),'cross edge debit')
    scalar=scalar_decode(data['scalar_descriptor'],cut=n,mu=mu)
    check(scalar==eps+F(48,factorial(2*n))**2/(W[7]*mu),'exact cross pole debit')
    return {'schema':'NUMERIA.P93V61.ANALYTIC.1','table_sha256':table_hash,'scope':'analytic premises conditional on historical Fourier-Legendre and Schur lemmas; no finite head replay',
            'infinite_tail_floor':str(mu),'negative_support_stop':str(stop),'negative_support_peak':str(peak),
            'negative_loss_display':float(loss),'edge_gamma_upper':str(gamma),'edge_norm_upper':norm,
            'scalar_descriptor':data['scalar_descriptor'],'directed':directed,'analytic_premises_passed':True,
            'crossing_certified':False}
