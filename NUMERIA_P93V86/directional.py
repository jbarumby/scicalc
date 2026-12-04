"""Global enriched-localization preflight for the authenticated twelve-term table.

The projected heavy blocks are bounded by trace, the remaining unprojected
blocks by signed Schur. Add the two positive-operator bounds: never reuse
unprojected cancellation bounds for projected cross blocks.
"""
import argparse,hashlib,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from flint import arb,ctx
from NUMERIA_P93V81.localization import (CellMeanKernel,certify_local_block,cross_bounds,
    exact_schur,_propose_weights,_adaptive_factors,_arb,_endpoint,CROSS_SCALE,PI_LO)
from NUMERIA_P93V85.localization import trace_covariance
from NUMERIA_P93V85.prime23 import trial_width,run as preflight,schur_budget,endpoint
from .replay import rows,check,START,STOP,P

def block_geometry(table):
    cells=list(rows(table))
    check(bool(cells),'nonempty table')
    left,right,ds=np.array(cells,dtype=np.int64).T
    offsets=np.r_[0,np.flatnonzero(left[1:]-right[:-1]>32)+1,len(cells)]
    masses=[F(int(x),16000000) for x in ds]
    return left,offsets,masses

def trace_caps(cells,masses,kernel):
    """Both parities: raw trace and normalized constant-frequency Rayleigh.
    Projection onto E*1 removes at least ||E*1||² / mass from the trace.
    Projection onto all cell means leaves only the positive covariance.
    """
    mass=sum(masses,F(0))
    raw=_endpoint((_arb(mass)*(kernel.a/kernel.pi+1/(2*kernel.pi*_arb(F(cells[0],16))))).upper())
    cov=trace_covariance(cells,masses,kernel)
    out={}
    for key,sign in (('even',1),('odd',-1)):
        q=sum((_arb(m)*_arb(n)*kernel.signed(t,u,sign)
               for t,m in zip(cells,masses,strict=True) for u,n in zip(cells,masses,strict=True)),arb(0))/_arb(mass)
        lower=_endpoint(q.lower())
        check(lower>0 and raw>=lower,'positive direction and trace enclosure')
        out[key]={'trace_upper':raw,'rayleigh_lower':lower,'rank_one_residual_upper':raw-lower,
                  'cell_means_residual_upper':cov[key]}
    return out

def cap_row(matrix,diags,factors):
    scaled=matrix.astype(float)/(CROSS_SCALE*float(PI_LO))
    out={}
    for key,local in diags.items():
        w=_propose_weights(scaled,local,factors,iterations=100)
        c,worst=exact_schur(matrix,local,factors,w)
        out[key]={'cap_exact':str(c),'worst_light_index':worst,'weights':w}
    return out

def run(table,certificate):
    table=Path(table);certificate=Path(certificate);sha=hashlib.sha256(table.read_bytes()).hexdigest()
    spec=json.loads(certificate.read_text())
    check(spec['schema']=='NUMERIA.P93V86.TWELVE_TERM_REPLAY.1' and spec['status']=='certified'
          and spec['table_sha256']==sha and spec['start']==START and spec['stop']==STOP
          and spec['prime_powers']==[q for q,p in P],'verified table identity')
    for name in ('minimum_omitted_lower_dyadic','minimum_listed_lower_dyadic','tail_margin_lower_dyadic'):
        m,e=spec[name];check(int(m)>0 and type(e) is int,'positive spectral floor')
    a=trial_width();left,offsets,masses=block_geometry(table)
    n=len(offsets)-1
    check(n>1,'multiple localization blocks')
    diags={'even':[],'odd':[]};caps=[];pivot_fallbacks=0
    with ctx.workprec(192):
        kernel=CellMeanKernel(a)
        for i,j in zip(offsets[:-1],offsets[1:],strict=True):
            cells=left[i:j].tolist();ms=masses[i:j]
            traces=trace_caps(cells,ms,kernel);caps.append(traces)
            for key,sign in (('even',1),('odd',-1)):
                try:
                    cap,_=certify_local_block(cells,ms,sign,kernel)
                except ArithmeticError:
                    cap=traces[key]['trace_upper'];pivot_fallbacks+=1
                diags[key].append(min(cap,traces[key]['trace_upper']))
        cross=cross_bounds(left,offsets,masses,a)
    ranking=sorted(range(n),key=lambda i:max(diags[p][i] for p in diags),reverse=True)
    trials=[];best=None
    for count in (0,1,2,4,8,16,32,64):
        if count>=n:continue
        heavy=sorted(ranking[:count]);heavyset=set(heavy);light=[i for i in range(n) if i not in heavyset]
        sub=cross[np.ix_(light,light)]
        ld={p:[diags[p][i] for i in light] for p in diags}
        largest=[max(ld[p][i] for p in ld) for i in range(len(light))]
        # Two distinct head-debit choices; do not identify their Loewner order.
        for recipe,factors in [('uniform32',[32]*len(light)),('adaptive185',_adaptive_factors(largest,F(37,20)))]:
            light_rows=cap_row(sub,ld,factors)
            for strategy in ('rank_one','cell_means'):
                if count==0 and strategy=='cell_means':continue
                # Young with k=2 for heavy blocks. Cross terms between the
                # two sets are paid by adding positive operator norm bounds.
                residual_key=strategy+'_residual_upper'
                heavy_caps={p:2*sum((caps[i][p][residual_key] for i in heavy),F(0)) for p in diags}
                total={p:F(light_rows[p]['cap_exact'])+heavy_caps[p] for p in diags}
                c=max(total.values())
                rank=count if strategy=='rank_one' else sum(int(offsets[i+1]-offsets[i]) for i in heavy)
                rec={'heavy_blocks':heavy,'light_blocks':light,'heavy_strategy':strategy,'extra_dimension_upper_per_parity':rank,
                     'light_recipe':recipe,'light_factors':factors,'heavy_factor':2,'light_rows':light_rows,
                     'heavy_caps_exact':{p:str(v) for p,v in heavy_caps.items()},'parity_caps_exact':{p:str(v) for p,v in total.items()},
                     'c_exact':str(c),'c_display':float(c),'positive_reserve':c<2,
                     'target_196_passed':c<=F(49,25)}
                # Select smallest dimension among passing schemes, then lower c.
                if rec['target_196_passed'] and (best is None or (rank,c)<(best['extra_dimension_upper_per_parity'],F(best['c_exact']))):best=rec
                trials.append(rec)
        if best is not None:break
    result={'schema':'NUMERIA.P93V86.ENRICHED_LOCALIZATION.1','table_sha256':sha,
        'spectral_certificate_sha256':hashlib.sha256(certificate.read_bytes()).hexdigest(),'width_exact':str(a),
        'block_offsets':offsets.tolist(),'cell_count':len(left),'blocks':n,'local_trace_fallbacks':pivot_fallbacks,
        'local_caps_exact':{p:list(map(str,v)) for p,v in diags.items()},
        'heavy_direction_caps_exact':[{p:{k:str(v) for k,v in t.items()} for p,t in row.items()} for row in caps],
        'trials':trials,'selected':best,'global_enriched_localization_cap_certified':best is not None,
        'head_gram_and_new_direction_couplings_certified':False,'crossing_certified':False,
        'scope':'positive deficit localization on an abstract enriched projection; finite Gram and all new head entries remain open'}
    if best is not None:
        # Original V85 outer Schur bounds remain valid on any larger final
        # space containing both the 3675 Legendre modes and the localization space.
        old=preflight()
        def dd(pair):return F(int(pair[0]))*F(2)**int(pair[1])
        scalar=old['scalar']
        with ctx.workprec(512):
            result['conditional_outer_schur']=schur_budget(dd(scalar['edge_gamma_upper_dyadic']),
                dd(scalar['edge_epsilon_upper_dyadic']),F(49,25))
    check(hashlib.sha256(table.read_bytes()).hexdigest()==sha,'unchanged table')
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table',type=Path);p.add_argument('certificate',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    r=run(a.table,a.certificate);a.out.write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps({k:r[k] for k in ('cell_count','blocks','local_trace_fallbacks','global_enriched_localization_cap_certified','head_gram_and_new_direction_couplings_certified','crossing_certified')}))
    print([(len(t['heavy_blocks']),t['heavy_strategy'],t['light_recipe'],t['c_display'],t['extra_dimension_upper_per_parity']) for t in r['trials']])
