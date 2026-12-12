"""V185-E: scoped enriched Arb replay with per-panel checkpoints.
The parent basis/kernel formulas are reused; cylindrical Bessel is an independent
evaluation route. Without archived C/D and original R no archive match is claimed.
"""
import argparse
from fractions import Fraction as F
import gzip
import hashlib
import json
from pathlib import Path

from flint import arb, acb, arb_mat, ctx
from NUMERIA_P93V185B import recompute_increment as parent
from NUMERIA_P93V88.gram import matrix_bounds

PANELS=(109,110,114,150,332,333,348)
BITS=768
R_SHA='b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed'
RULE_SHA='492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5'

def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)

def digest(data):
    return hashlib.sha256(data).hexdigest()

def atomic(path, data):
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_bytes(data)
    tmp.replace(path)

def pack(record):
    return gzip.compress((json.dumps(record,sort_keys=True,separators=(',',':'))+'\n').encode(),mtime=0)

def selection(s, limit):
    vals=tuple(map(int,s.split(',')))
    require(len(vals)==len(set(vals)) and all(0<=x<limit for x in vals),'invalid indices')
    return tuple(sorted(vals))

# Evaluate at an exact midpoint: |j_n'(x)| <= 1/2 for real x by
# the Legendre integral formula. High-precision evaluation must meet a
# quantitative width gate; finiteness alone is not a validation.
HISTORICAL_EVALUATOR=parent.evaluated_bessels
CYL_STATS={'values':0,'precision_counts':{},'overlaps_historical':0}
def cylindrical(x, only_source=False):
    require(x>0,'positive Bessel argument')
    first=2*parent.LO-1 if only_source else 0
    mid=x.mid()
    err=arb(0,(x.rad()/2).upper())
    historic,herr=HISTORICAL_EVALUATOR(x)
    result=[arb(0)]*first
    for n in range(first,2*parent.HI):
        for precision in (1536,3072,6144,8192):
            with ctx.workprec(precision):
                pref=(arb.pi()/(2*mid)).sqrt()
                v=pref*mid.bessel_j(arb(n)+arb(1)/2)
                good=(v.is_finite() and v.rad() < arb((1,-720)) and abs(v)<2)
            if good:
                break
        require(good,'cylindrical precision gate failed at degree '+str(n))
        require((v+err).overlaps(historic[n]+herr),'historical Bessel mismatch at '+str(n))
        CYL_STATS['values']+=1
        CYL_STATS['overlaps_historical']+=1
        key=str(precision)
        CYL_STATS['precision_counts'][key]=CYL_STATS['precision_counts'].get(key,0)+1
        result.append(v)
    return result,err

def nodes_and_rule(rule_path):
    nodes=[arb.legendre_p_root(parent.ORDER,i,weight=True) for i in range(parent.ORDER)]
    nodes=sorted(nodes,key=lambda x:x[0].mid())
    require(all(w>0 for _,w in nodes) and sum((w for _,w in nodes),arb(0)).contains(2),'fresh GL144')
    if rule_path is None:
        return nodes,False
    raw=rule_path.read_bytes()
    require(digest(raw)==RULE_SHA,'historical GL144 digest')
    d=parent.parse(raw)
    old=[]
    for row in d['positive_half_nodes_weights']:
        x=parent.lattice(row['x']); w=parent.lattice(row['w'])
        old.extend([(-x,w),(x,w)])
    old=sorted(old,key=lambda x:x[0].mid())
    require(len(old)==len(nodes)==144,'GL144 dimension')
    require(all(a.overlaps(c) and b.overlaps(d) for (a,b),(c,d) in zip(old,nodes,strict=True)),'GL144 nodes/weights incompatible')
    return nodes,True

def run(prepared,out,panels,node_ids,backend,rule_path=None,original_r=None):
    out.mkdir(parents=True,exist_ok=True)
    grid=sorted({*(F(i,4) for i in range(65)),*range(16,4500,16),0,500,1000,2000,3000,4000,4250,4500})
    grid=list(zip(grid,grid[1:]))
    bands=(0,500,1000,2000,3000,4000,4250,4500)
    require(len(grid)==349,'panel partition')
    rb=parent.historical_beta(replay_source=True)
    betas=tuple(F(x['beta_exact']) for x in rb['bands'])
    factor_rows=None
    if original_r is not None:
        from NUMERIA_P93V185B.compare_cross import factor_rows as read_factor
        factor_rows, h=read_factor(original_r)
        require(h==R_SHA,'historical factor required')
    with ctx.workprec(BITS):
        width, points, w, errors, inverse, geometry=parent.basis_records(prepared)
        a=parent.ball(width)
        old_evaluator=parent.evaluated_bessels
        try:
            if backend=='cylindrical':
                parent.evaluated_bessels=lambda x:cylindrical(x,only_source=True)
            norm,atoms,j_out,stats=parent.samples(a,points,w,errors,inverse,geometry)
            if backend=='cylindrical':
                parent.evaluated_bessels=cylindrical
            nodes,rule_bound=nodes_and_rule(rule_path)
            old_norm=[(-1)**(n//2)*(2*a*(2*n+1)/arb.pi()).sqrt() for n in range(2*parent.LO)]
            frequencies=[(arb(q).log(),2*arb(p).log()/arb(q).sqrt()) for q,p in parent.PRIMES]
            ledger=[]
            for panel in panels:
                left,right=grid[panel]
                band=next(i for i,(lo,hi) in enumerate(zip(bands,bands[1:])) if lo<=left<right<=hi)
                context={'panel':panel,'node_indices':list(node_ids),'backend':backend,'bits':BITS,'evaluator_revision':'V185F-midpoint-adaptive-1',
                         'gram_sha256':parent.GRAM_SHA,'source_nodes_sha256':parent.NODES_SHA,
                         'response_sha256':parent.J_SHA,'rule_source_compatible':rule_bound,
                         'factor_sha256':R_SHA if factor_rows is not None else None,
                         'interval':[str(left),str(right)],'beta_exact':str(betas[band])}
                path=out/('panel-%03d.json.gz'%panel)
                pinpath=out/('panel-%03d.sha256'%panel)
                if path.exists() or pinpath.exists():
                    require(path.exists() and pinpath.exists(),'incomplete checkpoint')
                    raw=path.read_bytes()
                    require(digest(raw)==pinpath.read_text().strip(),'checkpoint hash mismatch')
                    prior=parent.parse(gzip.decompress(raw))
                    require(prior['context']==context,'checkpoint context mismatch')
                else:
                    center,half=parent.ball((left+right)/2),parent.ball((right-left)/2)
                    offset=arb.pi().log()+2+parent.ball(betas[band])
                    rows,weighted,old_rows=[[],[]],[[],[]],[[],[]]
                    for k in node_ids:
                        x,g=nodes[k]
                        t=center+half*x
                        s=acb(arb(1)/4,t/2).digamma().real-offset
                        s-=sum((c*(f*t).cos() for f,c in frequencies),arb(0))
                        weight=g*half*s
                        values,prior=parent.envelope(a,w,errors,inverse,norm,atoms,j_out,t,old_norm)
                        for p,v in enumerate(values):
                            rows[p].extend(v)
                            weighted[p].extend(weight*z for z in v)
                            old_rows[p].extend(prior[p])
                        print('panel',panel,'node',k,'computed',flush=True)
                    n=len(node_ids)
                    D=[]; B=[]; C=[]
                    for p in (0,1):
                        scaled=arb_mat(n,parent.HI-parent.LO,weighted[p])
                        d=arb_mat(n,parent.HI-parent.LO,rows[p]).transpose()*scaled
                        b=arb_mat(n,parent.LO+parent.RANK,old_rows[p]).transpose()*scaled
                        require(all(x.is_finite() for x in list(b.entries())+list(d.entries())),'nonfinite matrix')
                        if backend=='cylindrical':
                            require(all(x.rad() < arb((1,-100)) for x in list(b.entries())+list(d.entries())), 'enriched matrix width gate failed')
                        B.append(matrix_bounds(b)); D.append(matrix_bounds(d))
                        if factor_rows is not None:
                            from NUMERIA_P93V185B.compare_cross import matrix
                            C.append(matrix_bounds(matrix(factor_rows[p]).transpose()*b))
                    raw=pack({'context':context,'B':B,'D':D,'C':C,
                              'full_panel':len(node_ids)==144,'archive_containment_verified':False})
                    atomic(path,raw); atomic(pinpath,(digest(raw)+'\n').encode())
                ledger.append({'panel':panel,'nodes':len(node_ids),'sha256':digest(raw),'full_panel':len(node_ids)==144})
                report={'schema':'NUMERIA.P93V185E.PILOT.1','backend':backend,
                        'bits':BITS,'basis_stats':stats,'cylindrical_value_stats':CYL_STATS,'ledger':ledger,'panels_complete':len(ledger),
                        'quadrature_nodes_evaluated':sum(x['nodes'] for x in ledger),
                        'historical_additions_replayed':False,'checkpoint_payloads_replayed':False,
                        'independent_enriched_integrand_replayed':False,
                        'GL144_source_binding':rule_bound,'analytic_budget_certified':False,
                        'head_identity_certified':False,'finite_matrix_even_certified':False,
                        'finite_matrix_odd_certified':False,'head650_release':False,
                        'crossing_certified':False,'RH_certified':False,
                        'scope':'discrete nodal pilot; no archive comparison or global release'}
                atomic(out/'ledger.json',(json.dumps(report,sort_keys=True,indent=2)+'\n').encode())
        finally:
            parent.evaluated_bessels=old_evaluator
    return report

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prepared',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--panels',default=','.join(map(str,PANELS)))
    p.add_argument('--nodes',default='0,143',help='indices 0..143 or all')
    p.add_argument('--backend',choices=('cylindrical','historical'),default='cylindrical')
    p.add_argument('--gl144',type=Path)
    p.add_argument('--factor',type=Path)
    args=p.parse_args()
    ids=tuple(range(144)) if args.nodes=='all' else selection(args.nodes,144)
    print(json.dumps(run(args.prepared,args.out,selection(args.panels,349),ids,args.backend,args.gl144,args.factor),indent=2))
if __name__=='__main__':
    main()
