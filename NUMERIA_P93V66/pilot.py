"""Compare complete sufficient heads, not residual traces alone."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V40.directional_join import _symmetric
from NUMERIA_P93V55_ADAPTIVE.gate import gate,decode
from NUMERIA_P93V65.model import plan,assemble,spectral,gram,ball,check
from NUMERIA_P93V65.audit import audit
from .rank_budget import run as rank_budget,RANKS,CUT,LAST

def write(p,v):
    tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(v,indent=2)+'\n');tmp.replace(p)
def panel_index(l,r):
    idx=64+(l-16)//16
    check(l==16+16*(idx-64) and r==min(l+16,4500),'whole GL panel')
    return idx
def panel_error(l,r):
    return F(16*(r-l)*10**41,3*4**240)
def sym_enclosure(m,error):
    n=m.nrows();check(m.ncols()==n,'square matrix')
    h=arb_mat(n,n)
    for i in range(n):
        for j in range(i+1):
            z=m[i,j].intersection(m[j,i])+error
            h[i,j]=h[j,i]=z
    return h

def panel_matrices(modes,width,chord,rank):
    l,r=chord['left'],chord['right'];i=panel_index(l,r)
    raw,count=spectral(modes,width,panel_slice=slice(i,i+1))
    check(count==1,'panel quadrature')
    linear=F(chord['linear']);constant=F(chord['constant'])
    gs=gram([(F(l),F(-1)),(F(r),F(1))],modes,width)
    err=arb(0,ball(abs(linear)*panel_error(l,r)).upper())
    chords=tuple(sym_enclosure(raw[p]*ball(linear)+gs[p]*ball(constant),err) for p in (0,1))
    if not rank:return chords,()
    raw,count=spectral(CUT+rank,width,retained=CUT,panel_slice=slice(i,i+1))
    check(count==1,'explicit cross quadrature')
    error=arb(0,ball(panel_error(l,r)).upper())
    cross=tuple(arb_mat(modes,rank,[raw[p][i,j]+error for i in range(modes) for j in range(rank)]) for p in (0,1))
    return chords,cross

def frobenius_upper(C):
    return sum((abs(x).upper()**2 for x in C.entries()),arb(0)).upper()

def pilot(table,modes,bits,out):
    check(modes in (200,400) and bits in (512,768),'supported pilot')
    out.mkdir(parents=True,exist_ok=True)
    with ctx.workprec(bits):
        data=plan(table);write(out/'plan.json',data);write(out/'analytic.json',audit(data,table))
        rb=rank_budget(data['chord_proof'],data['panel_proof'],data['optimized_weights'])
        write(out/'rank-budget.json',rb)
        heads,meta=assemble(modes,data)
        width=F(data['width_exact'])
        matrices=[panel_matrices(modes,width,c,max(RANKS)) for c in data['chord_proof']['panels'][-2:]]
        reports=[]
        for rr in rb['ranks']:
            r=rr['rank_per_panel'];sectors=[]
            for p in (0,1):
                H=arb_mat(heads[p]);debit=arb_mat(modes,modes);column_blocks=[];costs=[]
                for b,(chords,cross) in zip(rr['panels'],matrices,strict=True):
                    H+=chords[p]*ball(b['refunded_chord_coefficient'])
                    if r:
                        C=arb_mat(modes,r,[cross[p][i,j] for i in range(modes) for j in range(r)])
                        w=ball(b['explicit_weight']);check(w>0,'positive explicit weight')
                        debit+=(C*C.transpose())*w
                        column_blocks.append(C*w.sqrt())
                        costs.append({'left':b['left'],'right':b['right'],'explicit_debit_trace_upper_dyadic':dyadic((w*frobenius_upper(C)).upper())})
                # Each panel's own explicit Gram is included, with no cross-panel cancellation assumed.
                corrected=_symmetric(H-debit)
                direct=gate(corrected,arb_mat(modes,0),arb(1))
                small=None
                if r:
                    cols=arb_mat(modes,2*r,[C[i,j] for i in range(modes) for C in column_blocks for j in range(r)])
                    small=gate(_symmetric(H),cols,arb(1))
                sectors.append({'parity':p,'direct':direct,'small_gate':small,'explicit_costs':costs,
                    'explicit_debit_included':True})
            certified=all(s['direct']['status']=='certified' for s in sectors)
            floors=[decode(s['direct']['whole_head_floor_lower_dyadic']) for s in sectors] if certified else []
            row={'rank_per_panel':r,'columns_per_parity':2*r,'sectors':sectors,'certified':certified,
                 'minimum_whole_head_floor_dyadic':dyadic(min(floors)) if floors else None}
            reports.append(row);write(out/f'rank-{r}.json',row)
            print(json.dumps({'rank':r,'modes':modes,'statuses':[s['direct']['status'] for s in sectors],'whole_head_floor_dyadic':row['minimum_whole_head_floor_dyadic']}),flush=True)
        good=[x for x in reports if x['certified']]
        chosen=max(good,key=lambda x:decode(x['minimum_whole_head_floor_dyadic']))['rank_per_panel'] if good else None
        write(out/'scan.json',{'schema':'NUMERIA.P93V66.SCAN.1','scope':'finite corrected head comparisons at stated pilot dimension only; no full crossing','cut':CUT,'modes':modes,'bits':bits,'metadata':meta,'ranks':reports,'selected_by_direct_certified_floor':chosen,'crossing_certified':False})
        return bool(good)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--table',type=Path,required=True);p.add_argument('--modes',type=int,default=200);p.add_argument('--bits',type=int,default=512);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if pilot(a.table,a.modes,a.bits,a.out) else 2)
