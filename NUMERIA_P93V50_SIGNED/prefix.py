"""Signed band Schur prefix: reuse all other V49 corrections."""
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
import argparse,json
from flint import arb,ctx
from NUMERIA_P93V40.assembly import WIDTH,band_gram,spectral_panel_sum,T
from NUMERIA_P93V40.directional_assembly import assemble_directional_base
from NUMERIA_P93V40.directional_join import directional_join
from NUMERIA_P93V40.edge_schur import OMEGA,edge_constants
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.prefix import _head_digest
from NUMERIA_P93V40.transfer import ball
from NUMERIA_P93V49_DIRECT.direct_budget import run as budget,GAMMA
from NUMERIA_P93V49_DIRECT.progress import reinforce
from .signed_band import run as signed,check,B

def run(modes):
    check(100<modes<=400,'prefix smoke test only')
    source=budget()
    root=Path(__file__).resolve().parents[1]
    proof=signed(root/'NUMERIA_P93V39/deficit_2000000.csv',source)
    r=next(x for x in proof['records'] if x['cut']==3150)
    rec=deepcopy(next(x for x in source['candidates'] if x['outer_split']==3150))
    rec['bands'][-1]['schur_gram_coefficient_upper']=r['new_uniform_coefficient']
    # Last complete GL panels starting at 4256. [4250,4256] keeps uniform b².
    check(T==4500 and 16+16*(329-64)==4256,'panel slice')
    with ctx.workprec(512):
        gamma,epsilon,_=edge_constants()
        check(gamma<ball(GAMMA),'live edge cap')
        base,metadata=assemble_directional_base(modes,512,order=120)
        endpoints=endpoint_coefficients(modes,width=WIDTH,omega=OMEGA)
        head=reinforce(modes,base,endpoints,epsilon,rec)
        ls,err,count=spectral_panel_sum(modes,order=120,panel_slice=slice(329,None))
        check(count==16,'last panel count')
        gs=band_gram([(4256,-1),(4500,1)],modes)
        k=ball(F(r['signed_L_coefficient']))
        error=arb(0,ball(err).upper())
        rows=[]
        for p in (0,1):
            l=ls[p]
            for i in range(modes):
                for j in range(i+1):
                    v=l[i,j].intersection(l[j,i])+error
                    l[i,j]=l[j,i]=v
            h=head[p]+(gs[p]*ball(B)-l)*k
            rows.append({'parity':p,'sha256':_head_digest(h),**directional_join(h,100)})
    return {'schema':'NUMERIA.P93V50.SIGNED_PREFIX.1','scope':'principal compression only','cut':3150,'modes':modes,'metadata':metadata,'signed_subband':[4256,4500],'quadrature_error_exact':str(err),'sectors':rows,'certified':all(r['status']=='certified' for r in rows),'crossing_certified':False}

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--modes',type=int,default=200)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    result=run(a.modes)
    a.out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'modes':a.modes,'certified':result['certified'],'statuses':[r['status'] for r in result['sectors']]}))
    raise SystemExit(0 if result['certified'] else 2)
