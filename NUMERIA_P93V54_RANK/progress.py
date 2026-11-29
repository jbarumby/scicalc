"""V52 local chords on complete GL panels, with panelwise weighted concentration."""
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
import argparse,json
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.assembly import WIDTH,band_gram,spectral_panel_sum,T
from NUMERIA_P93V40.directional_assembly import assemble_directional_base
from NUMERIA_P93V40.directional_join import directional_join
from NUMERIA_P93V40.edge_schur import OMEGA,edge_constants
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.prefix import _head_digest
from NUMERIA_P93V40.transfer import ball
from NUMERIA_P93V49_DIRECT.direct_budget import run as budget,GAMMA
from NUMERIA_P93V49_DIRECT.progress import reinforce
from NUMERIA_P93V51_CHORDS.local_bounds import run as bounds,check
from NUMERIA_P93V53_KERNEL.merged_budget import run as panel_budget
from .rank_gate import rank_gate

def write(path,data):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,indent=2)+'\n')
    tmp.replace(path)

def run(target,out,rank=16):
    root=Path(__file__).resolve().parents[1]
    proof=bounds(root/'NUMERIA_P93V39/deficit_2000000.csv')
    rec=deepcopy(next(x for x in budget()['candidates'] if x['outer_split']==3150))
    last=rec['bands'][-1]
    pb=panel_budget(rank)
    check(pb['cut']==rec['outer_split'] and F(pb['old_g'])==F(last['g_upper']),'matching concentration reference')
    denom=F(last['young_weight'])*F(rec['tail_floor'])
    local_k={}
    for b,row in zip(pb['panels'],proof['panels'],strict=True):
        check((b['left'],b['right'])==(row['left'],row['right']),'matching panel boundaries')
        local_k[row['left']]=F(b['effective_g_upper'])/denom
    check((last['left'],last['right'])==(4250,4500),'last band')
    last['schur_gram_coefficient_upper']='0'
    # Replace only last-band term; additional internal Young weights sum to one.
    weights={}
    for i,row in enumerate(proof['panels']):
        l,r=row['left'],row['right']
        d=F(row['uniform_max'] if i==0 else row['constant'])*local_k[l]
        weights[l]=weights.get(l,F(0))-d
        weights[r]=weights.get(r,F(0))+d
    out.mkdir(parents=True,exist_ok=True)
    write(out/'bounds.json',proof)
    write(out/'panel_budget.json',pb)
    base=();retained=();split=100;stages=[]
    with ctx.workprec(512):
        gamma,epsilon,_=edge_constants()
        check(gamma<ball(GAMMA) and T==4500,'live constants')
        # Explicit columns C0 for the merged interval; original head uses only its first modes rows.
        cross=()
        if rank:
            check(target<=600,'rank progression capped at 600')
            raw,err,count=spectral_panel_sum(3150+rank,order=120,panel_slice=slice(343,None),inherited_modes=3150)
            check(count==2,'merged GL panels')
            error0=arb(0,ball(err).upper())
            cross=tuple(arb_mat(target,rank,[r[i,j]+error0 for i in range(target) for j in range(rank)]) for r in raw)
            cross_weight=ball(1/(denom*F(pb['combined_weight'])))
        for modes in (200,400,600,800,1000):
            if modes>target:break
            base,metadata=assemble_directional_base(modes,512,base,order=120)
            ends=endpoint_coefficients(modes,width=WIDTH,omega=OMEGA)
            head=reinforce(modes,base,ends,epsilon,rec)
            gs=band_gram(sorted((t,w) for t,w in weights.items() if w),modes)
            ls=[arb_mat(modes,modes),arb_mat(modes,modes)]
            remainder=F(0)
            for i,row in enumerate(proof['panels'][1:]):
                idx=329+i
                check(row['left']==16+16*(idx-64) and row['right']==min(4500,row['left']+16),'GL alignment')
                part,err,count=spectral_panel_sum(modes,order=120,panel_slice=slice(idx,idx+1))
                check(count==1,'single GL panel')
                c=local_k[row['left']]*F(row['linear'])
                remainder+=abs(c)*err
                for p in (0,1):ls[p]+=part[p]*ball(c)
            error=arb(0,ball(remainder).upper())
            rows=[];next_retained=[]
            for p in (0,1):
                for i in range(modes):
                    for j in range(i+1):
                        v=ls[p][i,j].intersection(ls[p][j,i])+error
                        ls[p][i,j]=ls[p][j,i]=v
                h=head[p]-gs[p]-ls[p]
                c=arb_mat(modes,rank,[cross[p][i,j] for i in range(modes) for j in range(rank)])
                row={'parity':p}
                if retained:
                    prev=retained[p]
                    check(prev.nrows()==split,'retained shape')
                    for i in range(split):
                        for j in range(i+1):
                            check(prev[i,j].overlaps(h[i,j]) and prev[i,j].overlaps(h[j,i]),'retained enclosure')
                            h[i,j]=h[j,i]=prev[i,j]
                    row['retained_residual_head_sha256']=_head_digest(prev)
                row['residual_head_sha256']=_head_digest(h)
                row.update(rank_gate(h,c,cross_weight))
                if modes==200:
                    direct=directional_join(h-(c*c.transpose())*cross_weight,split)
                    row['independent_direct_check']=direct
                    if direct['status']!='certified' and row['status']=='certified':
                        row['status']='inconclusive_direct_comparison'
                rows.append(row);next_retained.append(h)
            passed=all(r['status']=='certified' for r in rows)
            stage={'modes':modes,'split':split,'metadata':metadata,'signed_quadrature_error_exact':str(remainder),'sectors':rows,'certified':passed}
            stages.append(stage)
            write(out/f'stage_{modes}.json',stage)
            write(out/'progression.json',{'schema':'NUMERIA.P93V54.RANK_GATE.1','scope':'principal compression of sufficient direct Schur head only','cut':3150,'explicit_rank':rank,'stages':stages,'crossing_certified':False})
            print(json.dumps({'modes':modes,'certified':passed,'statuses':[r['status'] for r in rows]}),flush=True)
            if not passed:return False
            retained=tuple(next_retained);split=modes
    return bool(stages and stages[-1]['modes']==target and stages[-1]['certified'])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--target',type=int,choices=(200,400,600),default=600)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--rank',type=int,choices=(8,16),default=16)
    a=p.parse_args()
    raise SystemExit(0 if run(a.target,a.out,a.rank) else 2)
