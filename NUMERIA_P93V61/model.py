"""V60 rank-zero incremental corrected head for the fixed prime-17 plan."""
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
from math import factorial
from flint import arb,arb_mat,acb
from NUMERIA_P93V40 import assembly as hist
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V57.budget import run,check,P,OMEGA,T
from NUMERIA_P93V58.schur import run as schur
from NUMERIA_P93V58.replay import run as replay
from NUMERIA_P93V59.deficit_floor import run as improved
from .scalar import encode as encode_scalar, decode as decode_scalar
ALPHA=F(0)
CUT=3230
LOCALIZATION=600
C=F(149,100)

def ball(x):
    x=F(x);return arb(x.numerator)/x.denominator
def gram(endpoints,modes,width,retained=0):
    old=hist.WIDTH
    try:
        hist.WIDTH=width
        return hist.band_gram(endpoints,modes,inherited_modes=retained)
    finally:
        hist.WIDTH=old
def spectral(modes,width,retained=0,panel_slice=None):
    check(0<=retained<modes,'new columns')
    new=modes-retained
    a=ball(width);pi=arb.pi()
    terms=[(2*arb(p).log()/arb(q).sqrt(),arb(q).log()) for q,p in P]
    check(sum((c for c,_ in terms),arb(0))<11,'prime mass')
    nodes=[arb.legendre_p_root(120,j,weight=True) for j in range(120)]
    check(all(nodes[j][0]>nodes[j+1][0] for j in range(119)) and all(w>0 for _,w in nodes),'GL weights')
    panels=[(F(i,4),F(i+1,4)) for i in range(64)]+[(F(i),F(min(i+16,T))) for i in range(16,T,16)]
    if panel_slice is not None:panels=panels[panel_slice]
    norms=[(-1)**(n//2)*(2*a*(2*n+1)).sqrt() for n in range(2*modes)]
    totals=[arb_mat(modes,new),arb_mat(modes,new)];xx=[[],[]];yy=[[],[]]
    def flush():
        nr=len(xx[0])//modes
        if nr:
            for p in (0,1):
                totals[p]+=arb_mat(nr,modes,xx[p]).transpose()*arb_mat(nr,new,yy[p])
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
                xx[p].extend(row);yy[p].extend(scalar*v for v in row[retained:])
            if len(xx[0])>=128*modes:flush()
    flush()
    return totals,len(panels)

def plan(table):
    cut=CUT
    data=run();width=F(data['width_exact']);record=deepcopy(next(r for r in data['candidates'] if r['N']==cut))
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

    check(certificate['status']=='certified' and certificate['table_sha256']==sc['table_sha256'],'certified spectral input')
    check(F(sc['c_used'])==C and F(sc['c_exact'])<C,'localization bound')
    check(sum(1 for comp in comps)==sc['components'],'component identity')
    weights={}
    for b in record['bands']:
        k=F(b['coefficient_upper']);l,r=b['left'],b['right']
        weights[l]=weights.get(l,F(0))-k;weights[r]=weights.get(r,F(0))+k
    scalar=encode_scalar(data['epsilon_upper_exact'],cut,mu)
    record['max_gram_coefficient_upper']=str(max(F(b['coefficient_upper']) for b in record['bands']))
    record['max_gram_coefficient_display']=float(F(record['max_gram_coefficient_upper']))
    record['pole_coefficient_upper_formula']=f'9*(48/({2*cut})!)^2/({mu})'
    return {'schema':'NUMERIA.P93V61.PLAN.1','width_exact':str(width),'cut':cut,'T':T,'omega':OMEGA,
            'localization':LOCALIZATION,'c':str(C),'quadrature_order':120,
            'quadrature':data['gl120'],'table_sha256':sc['table_sha256'],
            'spectral_certificate':certificate,'schur_certificate':sc,
            'tail_floor':record['mu'],'record':record,'scalar_descriptor':scalar,
            'deficit_endpoints':[[str(t),str(w)] for t,w in ep],
            'cross_endpoints':[[str(t),str(w)] for t,w in sorted(weights.items()) if t and w]}

def assemble(modes,data,previous=()):
    retained=previous[0].nrows() if previous else 0
    check(0<=retained<modes<=CUT,'assembly dimension')
    if previous:check(len(previous)==2 and all(x.nrows()==retained and x.ncols()==retained for x in previous),'previous shape')
    width=F(data['width_exact']);check(data['cut']==CUT and F(data['c'])==C,'fixed plan')
    raw,count=spectral(modes,width,retained)
    check(count==data['quadrature']['panels'],'panel count')
    error=arb(0,ball(data['quadrature']['entry_error_exact']).upper())
    localized=min(modes,LOCALIZATION)
    debit=gram([(F(t),F(w)) for t,w in data['deficit_endpoints']],localized,width,retained) if retained<localized else None
    cross=gram([(F(t),F(w)) for t,w in data['cross_endpoints']],modes,width,retained)
    endpoints=endpoint_coefficients(modes,width=width,omega=OMEGA)
    a=ball(width);z=a/2;scale=(arb.pi()/(2*z)).sqrt()
    scalar=ball(decode_scalar(data['scalar_descriptor'],cut=CUT,mu=F(data['tail_floor'])));edge=ball(data['record']['edge_total_coefficient_upper'])
    heads=[]
    for p in (0,1):
        poles=[scale*(2*a*(2*n+1)).sqrt()*z.bessel_i(arb(2*n+1)/2) for n in range(p,2*modes,2)]
        h=arb_mat(modes,modes)
        if previous:
            for j in range(retained):
                for i in range(j+1):h[i,j]=h[j,i]=previous[p][i,j]
        for j in range(retained,modes):
            for i in range(j+1):
                v=raw[p][i,j-retained]
                if i>=retained:v=v.intersection(raw[p][j,i-retained])
                v+=error+2*(-1)**p*poles[i]*poles[j]-cross[p][i,j-retained]-edge*endpoints[p][i]*endpoints[p][j]
                if j<localized:v-=debit[p][i,j-retained]
                if i==j:
                    v+=2-scalar
                    if j>=LOCALIZATION:v-=ball(C)
                check(v.is_finite(),'finite corrected entry')
                h[i,j]=h[j,i]=v
        heads.append(h)
    return tuple(heads),{'inherited_modes':retained,'new_columns':modes-retained,'quadrature_panels':count,
        'quadrature_order':120,'quadrature_entry_error_exact':data['quadrature']['entry_error_exact'],
        'localized_deficit_new_columns':max(0,localized-retained),'scalar_localization_active':modes>LOCALIZATION}
