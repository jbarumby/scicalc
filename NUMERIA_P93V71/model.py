"""V71 corrected head using the certified V70 localization budget."""
from fractions import Fraction as F
from math import factorial
from copy import deepcopy
from flint import arb,arb_mat
from NUMERIA_P93V65.model import plan as base_plan, spectral,gram,ball,CUT,OMEGA,LOCALIZATION,endpoint_coefficients,check
from NUMERIA_P93V70.block_cert import run as block_run
from NUMERIA_P93V70.budget import derive,C
def plan(table):
    data=base_plan(table)
    phase=block_run(table)
    data['block_proof']=phase
    data['block_budget']=derive(data,phase,table)
    data['schema']='NUMERIA.P93V71.PLAN.1'
    return data
def assemble(modes,data,previous=()):
    retained=previous[0].nrows() if previous else 0
    check(0<=retained<modes<=CUT,'assembly dimension')
    if previous:check(len(previous)==2 and all(x.nrows()==retained and x.ncols()==retained for x in previous),'previous shape')
    width=F(data['width_exact']);b=data['block_budget']
    check(data['cut']==CUT and F(b['c'])==C,'fixed plan')
    raw,count=spectral(modes,width,retained,linears=b['signed_linear_by_panel'])
    check(count==data['quadrature']['panels'],'panel count')
    error=arb(0,ball(F(data['quadrature']['entry_error_exact'])+F(b['extra_GL120_entry_error_exact'])).upper())
    localized=min(modes,LOCALIZATION)
    debit=gram([(F(t),F(w)) for t,w in data['deficit_endpoints']],localized,width,retained) if retained<localized else None
    cross=gram([(F(t),F(w)) for t,w in b['constant_endpoints']],modes,width,retained)
    ends=endpoint_coefficients(modes,width=width,omega=OMEGA)
    a=ball(width);z=a/2;scale=(arb.pi()/(2*z)).sqrt()
    d=b['scalar_descriptor'];check(d['factorial_argument']==6460 and d['numerator']==48**2*1024 and d['tail_floor']==b['tail_floor'],'scalar descriptor')
    scalar=ball(F(d['epsilon'])+F(d['numerator'],factorial(6460)**2)/F(d['tail_floor']))
    edge=ball(b['edge_total_upper']);heads=[]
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
                v+=error+2*(-1)**p*poles[i]*poles[j]-cross[p][i,j-retained]-edge*ends[p][i]*ends[p][j]
                if j<localized:v-=debit[p][i,j-retained]
                if i==j:
                    v+=2-scalar
                    if j>=LOCALIZATION:v-=ball(C)
                check(v.is_finite(),'finite entry')
                h[i,j]=h[j,i]=v
        heads.append(h)
    return tuple(heads),{'inherited_modes':retained,'new_columns':modes-retained,'quadrature_panels':count,'quadrature_order':120,
       'quadrature_entry_error_exact':data['quadrature']['entry_error_exact'],'chord_extra_GL120_entry_error_exact':b['extra_GL120_entry_error_exact'],
       'localized_deficit_new_columns':max(0,localized-retained),'scalar_localization_active':modes>LOCALIZATION}
