"""Pilot of the sufficient prime-17 minorant; no reuse of V55 matrices."""
import argparse,json,hashlib
from pathlib import Path
from fractions import Fraction as F
from math import factorial
from flint import arb,arb_mat,acb,ctx
from NUMERIA_P93V40 import assembly as hist
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V40.prefix import _head_digest
from NUMERIA_P93V57.budget import run,check,P,OMEGA,T
from NUMERIA_P93V58.schur import run as schur,components
from .deficit_floor import run as improved
from NUMERIA_P93V58.replay import run as replay
ALPHA=F(0)

def ball(x):
    x=F(x);return arb(x.numerator)/x.denominator
def gram(endpoints,modes,width):
    old=hist.WIDTH
    try:
        hist.WIDTH=width
        return hist.band_gram(endpoints,modes)
    finally:
        hist.WIDTH=old
def spectral(modes,width):
    a=ball(width);pi=arb.pi()
    terms=[(2*arb(p).log()/arb(q).sqrt(),arb(q).log()) for q,p in P]
    check(sum((c for c,_ in terms),arb(0))<11,'prime mass')
    nodes=[arb.legendre_p_root(120,j,weight=True) for j in range(120)]
    check(all(nodes[j][0]>nodes[j+1][0] for j in range(119)) and all(w>0 for _,w in nodes),'GL weights')
    panels=[(F(i,4),F(i+1,4)) for i in range(64)]+[(F(i),F(min(i+16,T))) for i in range(16,T,16)]
    norms=[(-1)**(n//2)*(2*a*(2*n+1)).sqrt() for n in range(2*modes)]
    totals=[arb_mat(modes,modes),arb_mat(modes,modes)];xx=[[],[]];yy=[[],[]]
    def flush():
        nr=len(xx[0])//modes
        if nr:
            for p in (0,1):
                totals[p]+=arb_mat(nr,modes,xx[p]).transpose()*arb_mat(nr,modes,yy[p])
                xx[p].clear();yy[p].clear()
    for l,r in panels:
        center=ball((l+r)/2);radius=ball((r-l)/2)
        for node,w in nodes:
            t=center+radius*node
            j=hist._bessels(a*t,2*modes-1)
            s=acb(arb(1)/4,t/2).digamma().real-pi.log()-2+ball(ALPHA)
            s-=sum((c*(t*shift).cos() for c,shift in terms),arb(0))
            scalar=radius*w*s/pi
            for p in (0,1):
                row=[norms[n]*j[n] for n in range(p,2*modes,2)]
                xx[p].extend(row);yy[p].extend(scalar*v for v in row)
            if len(xx[0])>=128*modes:flush()
    flush()
    return totals,len(panels)
def pilot(table,modes=200,cut=3230,bits=512):
    check(0<modes<=600 and bits>=512,'pilot dimensions')
    data=run();width=F(data['width_exact']);record=next(r for r in data['candidates'] if r['N']==cut)
    check(record['floor_023_certified'],'tail floor')
    certificate=replay(table);sc=schur(table)
    check(certificate['table_sha256']==sc['table_sha256'],'table identity')
    check(F(sc['c_exact'])<F(149,100),'new cap')
    # Old concentration bounds apply to the same width and larger symbol cap 19.
    extra=F(data['gamma_upper'])*data['edge_norm_upper']+F(data['epsilon_upper_exact'])+F(72,factorial(2*cut)**2)
    check(cut==3230,'only fixed cut in this pilot')
    refined=improved(table)['cut3230'];mu=F(refined['floor']);old_mu=F(record['mu'])
    check(mu>F(1,2),'new tail floor')
    for b in record['bands']:b['coefficient_upper']=str(F(b['coefficient_upper'])*old_mu/mu)
    check(F(refined['new_coefficient'])<F(record['bands'][-1]['coefficient_upper']),'last band improvement')
    record['bands'][-1]['coefficient_upper']=refined['new_coefficient']
    gamma=F(data['gamma_upper'])
    record['mu']=str(mu);record['edge_total_coefficient_upper']=str(gamma+9*gamma**2*data['edge_norm_upper']/mu)
    # Localized positive deficit Gram with the exact component factors used by Schur.
    import csv
    rows=list(csv.reader(Path(table).read_text().splitlines()))[1:]
    late=[tuple(map(int,r)) for r in rows if int(r[0])>=16*T]
    comps=[]
    for l,r,d in late:
        if comps and comps[-1][-1][1]==l:comps[-1].append((l,r,d))
        else:comps.append([(l,r,d)])
    ep0={}
    for comp in comps:
        k=14 if sum(d for l,r,d in comp)>=16000000 else 2
        for l,r,d in comp:
            ep0[l]=ep0.get(l,0)-k*d;ep0[r]=ep0.get(r,0)+k*d
    ep=[(F(t,16),F(w,10**6)) for t,w in sorted(ep0.items()) if w]
    with ctx.workprec(bits):
        raw,count=spectral(modes,width);check(count==data['gl120']['panels'],'panel count')
        error=arb(0,ball(data['gl120']['entry_error_exact']).upper())
        metadata={'components':len(comps),'cells':len(late),'table_sha256':sc['table_sha256']}
        debit=gram(ep,modes,width)
        weights={}
        for b in record['bands']:
            k=F(b['coefficient_upper']);l,r=b['left'],b['right']
            weights[l]=weights.get(l,F(0))-k;weights[r]=weights.get(r,F(0))+k
        cross=gram([(t,w) for t,w in sorted(weights.items()) if t and w],modes,width)
        endpoints=endpoint_coefficients(modes,width=width,omega=OMEGA)
        a=ball(width);z=a/2;scale=(arb.pi()/(2*z)).sqrt()
        scalar=ball(F(data['epsilon_upper_exact'])+9*F(48,factorial(2*cut))**2/F(record['mu']))
        edge=ball(record['edge_total_coefficient_upper']);rows=[]
        for p in (0,1):
            poles=[scale*(2*a*(2*n+1)).sqrt()*z.bessel_i(arb(2*n+1)/2) for n in range(p,2*modes,2)]
            h=arb_mat(modes,modes)
            for j in range(modes):
                for i in range(j+1):
                    v=raw[p][i,j].intersection(raw[p][j,i])+error+2*(-1)**p*poles[i]*poles[j]-debit[p][i,j]-cross[p][i,j]-edge*endpoints[p][i]*endpoints[p][j]
                    if i==j:v+=ball(2-ALPHA)-scalar
                    check(v.is_finite(),'finite matrix entry')
                    h[i,j]=h[j,i]=v
            rows.append({'parity':p,'head_sha256':_head_digest(h),**certify_by_congruence(h,[modes],0,absolute_bound=True)})
    return {'schema':'NUMERIA.P93V59.PILOT.1','scope':'finite compression of sufficient prime17 minorant; a negative direction need not be a Weil counterexample','modes_per_parity':modes,'cut':cut,'bits':bits,'width_exact':str(width),'quadrature_order':120,'quadrature_panels':count,'deficit_metadata':metadata,'sectors':rows,'certified':all(r['status']=='certified' for r in rows),'crossing_certified':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--table',type=Path,required=True);p.add_argument('--modes',type=int,default=200);p.add_argument('--cut',type=int,default=3230);p.add_argument('--bits',type=int,default=512);p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=pilot(a.table,a.modes,a.cut,a.bits);a.out.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({'modes':a.modes,'statuses':[x['status'] for x in r['sectors']],'certified':r['certified']}));raise SystemExit(0 if r['certified'] else 2)
