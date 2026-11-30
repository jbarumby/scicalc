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
from NUMERIA_P93V61.scalar import encode as encode_scalar, decode as decode_scalar
from NUMERIA_P93V61.model import plan as base_plan
from .debit import attach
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
def spectral(modes,width,retained=0,panel_slice=None,linears=None):
    linears={} if linears is None else linears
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
        factor=1-ball(linears.get(str(l),0))
        center=ball((l+r)/2);radius=ball((r-l)/2)
        for node,w in nodes:
            t=center+radius*node
            j=hist._bessels(a*t,2*modes-1)
            s=acb(arb(1)/4,t/2).digamma().real-pi.log()-2+ball(ALPHA)
            s-=sum((c*(t*shift).cos() for c,shift in terms),arb(0))
            scalar=radius*w*s*factor/pi
            for p in (0,1):
                row=[norms[n]*j[n] for n in range(p,2*modes,2)]
                xx[p].extend(row);yy[p].extend(scalar*v for v in row[retained:])
            if len(xx[0])>=128*modes:flush()
    flush()
    return totals,len(panels)

def plan(table):
    return attach(base_plan(table),table)

def assemble(modes,data,previous=()):
    retained=previous[0].nrows() if previous else 0
    check(0<=retained<modes<=CUT,'assembly dimension')
    if previous:check(len(previous)==2 and all(x.nrows()==retained and x.ncols()==retained for x in previous),'previous shape')
    width=F(data['width_exact']);check(data['cut']==CUT and F(data['c'])==C,'fixed plan')
    raw,count=spectral(modes,width,retained,linears=data['chord_debit']['signed_linear_by_panel'])
    check(count==data['quadrature']['panels'],'panel count')
    error=arb(0,ball(F(data['quadrature']['entry_error_exact'])+F(data['chord_debit']['extra_GL120_entry_error_exact'])).upper())
    localized=min(modes,LOCALIZATION)
    debit=gram([(F(t),F(w)) for t,w in data['deficit_endpoints']],localized,width,retained) if retained<localized else None
    cross=gram([(F(t),F(w)) for t,w in data['chord_debit']['constant_endpoints']],modes,width,retained)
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
        'chord_extra_GL120_entry_error_exact':data['chord_debit']['extra_GL120_entry_error_exact'],
        'localized_deficit_new_columns':max(0,localized-retained),'scalar_localization_active':modes>LOCALIZATION}
