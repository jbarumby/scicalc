"""Arb test of the strengthened inner Schur condition on nested prefixes."""
import argparse
import json
from pathlib import Path
from fractions import Fraction as F
from math import factorial
from flint import arb_mat, ctx
from NUMERIA_P93V40.assembly import WIDTH, band_gram
from NUMERIA_P93V40.directional_assembly import assemble_directional_base
from NUMERIA_P93V40.directional_join import directional_join
from NUMERIA_P93V40.edge_direction import directional_cross_majorant
from NUMERIA_P93V40.edge_schur import OMEGA, _decode, complement_budget, edge_constants
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.prefix import _head_digest
from NUMERIA_P93V40.transfer import ball
from .upgrade import run as verify_floors, OLD, NEW
from .adjusted import adjusted_bands as verify_bands, check

CUT=3309
BITS=512
ORDER=120

def write(path,data):
    temp=path.with_suffix('.tmp')
    temp.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    temp.replace(path)

def reinforce(modes,base,endpoints,budgets,epsilon,record):
    n=record['inner_split']; mu=F(record['tail_floor'])
    weights={}
    for j in record['bands']:
        coeff=F(j['schur_gram_coefficient_upper'])
        weights[j['right']]=weights.get(j['right'],F(0))+coeff
        if j['left']:
            weights[j['left']]=weights.get(j['left'],F(0))-coeff
    gram=band_gram(sorted((t,w) for t,w in weights.items() if w),modes)
    pole=ball(F(48,factorial(2*n))**2/(F(record['pole_weight'])*mu))
    edge=ball(F(2,10**75)**2*600000/(F(record['edge_weight'])*mu))
    heads=[]
    for p in (0,1):
        u=arb_mat(modes,1,endpoints[p]); rank=u*u.transpose()
        b=budgets[p]
        h=base[p]-directional_cross_majorant(modes,CUT,p)*_decode(b['cross_majorant_multiplier_upper_dyadic'])
        h-=rank*_decode(b['required_head_endpoint_weight_upper_dyadic'])
        h-=gram[p]+rank*edge
        for i in range(modes):
            h[i,i]-=epsilon+pole
            if i>=600: h[i,i]+=ball(OLD-NEW)
        heads.append(h)
    return tuple(heads)

def run(target,out):
    floors={r['inner_split']:r for r in verify_floors()['rows']}
    records={r['inner_split']:r for r in verify_bands()['candidates']}
    for n,r in records.items():
        check(floors[n]['certified'] and F(floors[n]['tail_floor_lower'])==F(r['tail_floor']),'floor mismatch')
    check(WIDTH==F('69314718055994530941723212145817656807550013436025525412068000949339362197/50000000000000000000000000000000000000000000000000000000000000000000000000'),'width mismatch')
    out.mkdir(parents=True,exist_ok=True)
    write(out/'band_bounds.json',verify_bands())
    retained={}; active={3150}; stages=[]; base=(); split=100
    with ctx.workprec(BITS):
        _,epsilon,_=edge_constants()
        budgets={q['parity']:q for q in complement_budget()['results'] if q['modes']==CUT}
        check(set(budgets)=={0,1} and all(q['tail_certified_by_bound'] for q in budgets.values()),'outer tail')
        for modes in (200,400,600,800,1000,1250,1500):
            if modes>target or not active: break
            base,meta=assemble_directional_base(modes,BITS,base,order=ORDER)
            endpoints=endpoint_coefficients(modes,width=WIDTH,omega=OMEGA)
            rows=[]
            for n in sorted(active):
                heads=reinforce(modes,base,endpoints,budgets,epsilon,records[n]); sectors=[]
                for p,h in enumerate(heads):
                    row={'parity':p}
                    if n in retained:
                        prev=retained[n][p]
                        check(prev.nrows()==split,'retained dimension')
                        for i in range(split):
                            for j in range(i+1):
                                check(prev[i,j].overlaps(h[i,j]) and prev[i,j].overlaps(h[j,i]),'retained enclosure mismatch')
                                h[i,j]=h[j,i]=prev[i,j]
                        row['retained_head_sha256']=_head_digest(prev)
                    row['corrected_head_sha256']=_head_digest(h)
                    row.update(directional_join(h,split)); sectors.append(row)
                passed=all(s['status']=='certified' for s in sectors)
                rows.append({'inner_split':n,'certified':passed,'sectors':sectors})
                if passed: retained[n]=heads
            stage={'modes':modes,'split':split,'metadata':meta,'candidates':rows}
            stages.append(stage); write(out/f'stage_{modes}.json',stage)
            active={r['inner_split'] for r in rows if r['certified']}
            write(out/'progression.json',{'scope':'reinforced principal compressions only','outer_split':CUT,'bits':BITS,'order':ORDER,'stages':stages,'active_candidates':sorted(active),'crossing_certified':False})
            print(json.dumps({'modes':modes,'certified_candidates':sorted(active),'results':[{ 'inner_split':r['inner_split'],'statuses':[s['status'] for s in r['sectors']]} for r in rows]}),flush=True)
            split=modes
    return bool(active and stages and stages[-1]['modes']==target)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--target',type=int,choices=(200,400,600,800,1000,1250,1500),default=1500)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    raise SystemExit(0 if run(args.target,args.out) else 2)
