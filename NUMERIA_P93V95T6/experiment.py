"""Paired-column interval congruence on authenticated 64 and 200-mode heads."""
import argparse,gzip,hashlib,json,time
from pathlib import Path
from fractions import Fraction as F
from zipfile import ZipFile
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V85.prime23 import check
from NUMERIA_P93V89.provenance import enclosure
from NUMERIA_P93V95T.experiment import authenticate
from NUMERIA_P93V95T2.experiment import interval_gate
from NUMERIA_P93V95T4.experiment import point_chain,coupling_factors,compose,restore,stored_chain
from NUMERIA_P93V95T5.experiment import audit,geometry,apply,streamed

BITS=768
SHA200='a115210102ec1b39a58245106080b2f5dc5c4ae031b268323ad1e1cde43b844b'

def authenticate200(path):
    check(hashlib.sha256(path.read_bytes()).hexdigest()==SHA200,'pinned V95A ZIP')
    with ZipFile(path) as z:
        names=z.namelist()
        check(len(names)==4 and set(names)=={'SHA256SUMS','joint.json.gz','ordinary.json.gz','replay.log'},'V95A exact members')
        data={n:z.read(n) for n in names}
    mf={}
    for line in data['SHA256SUMS'].decode('ascii').splitlines():
        h,n=line.split();n=n.removeprefix('./')
        check(n not in mf,'unique manifest names');mf[n]=h
    check(mf=={n:hashlib.sha256(v).hexdigest() for n,v in data.items() if n!='SHA256SUMS'},'V95A full manifest')
    h=json.loads(gzip.decompress(data['joint.json.gz']))
    check(h['schema']=='NUMERIA.P93V95A.PILOT200.1' and h['pilot200_certified'] is True
          and h['modes']==200 and h['rank']==12 and h['bits']==BITS
          and h['ordinary_sha256']==mf['ordinary.json.gz'] and [p['parity'] for p in h['parities']]==[0,1],
          'V95A context')
    for p in h['parities']:
        check([r['legendre_modes'] for r in p['prefixes']]==[64,80,100,128,160,200]
              and all(r['certified'] is True and r['joint_congruence']['status']=='certified'
                  and r['residual_schur']['status']=='certified' for r in p['prefixes']),'certified prefixes')
    return h,mf

def head(p,m):
    n=m+12
    A=arb_mat([[enclosure(v) for v in row] for row in p['head_lower_intervals']])
    check(A.nrows()==A.ncols()==n,'head shape')
    ids=list(range(m,n))+list(range(m))
    return arb_mat(n,n,[A[i,j] for i in ids for j in ids])

def columns(n,layout,l,r):
    return apply(arb_mat(n,r-l,[int(i==j) for i in range(n) for j in range(l,r)]),layout)

def pair_gate(H,stages,b,reference=None):
    """Only the exact factor action on identity panels is propagated.

    G_IJ=P_I^T H P_J. The exact G is symmetric, so accumulate each
    off-diagonal block into both sets of row sums. No left factor chain
    acts on uncertain H*P_J. Recompute P_I instead of caching dense R.
    """
    n,layout=geometry(stages)
    check(H.nrows()==H.ncols()==n and 1<=b<=n,'panel geometry')
    sums=[arb(0) for _ in range(n)]
    frob=arb(0)
    blocks=0
    for j in range(0,n,b):
        jr=min(j+b,n);P=columns(n,layout,j,jr)
        frob+=sum((abs(x).upper()**2 for x in P.entries()),arb(0))
        HP=H*P
        for i in range(0,j+1,b):
            ir=min(i+b,n)
            Q=P if i==j else columns(n,layout,i,ir)
            G=Q.transpose()*HP
            check(all(x.is_finite() for x in G.entries()),'finite pair')
            blocks+=1
            if reference is not None:
                check(all(G[a,c].overlaps(reference[i+a,j+c]) for a in range(ir-i) for c in range(jr-j)),
                      'dense pair overlap')
            if i==j:
                # Both entries enclose the same exact value by symmetry.
                for a in range(ir-i):
                    for c in range(a):
                        G[a,c]=G[c,a]=G[a,c].intersection(G[c,a])
                for a in range(ir-i):
                    sums[i+a]+=sum((abs(G[a,c]-int(a==c)).upper() for c in range(jr-j)),arb(0))
            else:
                for a in range(ir-i):
                    for c in range(jr-j):
                        q=abs(G[a,c]).upper()
                        sums[i+a]+=q;sums[j+c]+=q
    norm=max(x.upper() for x in sums)
    margin=(1-norm).lower();frob=frob.upper()
    out={'certified':bool(margin>0),'residual_norm_upper_dyadic':dyadic(norm),
          'congruence_floor_lower_dyadic':dyadic(margin),'R_frobenius_squared_upper_dyadic':dyadic(frob),
          'panel_width':b,'maximum_single_column_panel_slots':n*b,'paired_blocks':blocks,
          'original_H_dense':True,'dense_R_constructed_in_pair_gate':False}
    if margin>0:
        check(frob>0,'positive Frobenius bound')
        out['absolute_floor_lower_dyadic']=dyadic((margin/frob).lower())
    return out

def val(p):return float(arb((int(p[0]),p[1])))

def compare(H,stages,b,reference):
    start=time.monotonic()
    pair=pair_gate(H,stages,b)
    elapsed=time.monotonic()-start
    check(pair==pair_gate(H,stages,b,reference),'deterministic pair and overlap replay')
    start=time.monotonic();old=streamed(H,stages,b);oldtime=time.monotonic()-start
    return {'pair':pair,'direct_factor_action':old,'pair_seconds':elapsed,
            'direct_factor_action_seconds':oldtime,'dense_overlap_verified':True}

def run64(h,chains):
    records=[]
    for p,q in zip(h['parities'],chains['parities'],strict=True):
        check(p['parity']==q['parity'],'parity binding')
        H=head(p,64)
        for tr in q['trials']:
            stages=restore(tr['saved_chain']);R=compose(stages);dense=interval_gate(H,R)
            check(dense['certified'],'replay historical structured factor')
            reference=R.transpose()*(H*R)
            proof=compare(H,stages,16,reference)
            row={'modes':64,'parity':p['parity'],'factor_panel':tr['panel'],'dense':dense,**proof}
            records.append(row)
            print(json.dumps({'modes':64,'parity':p['parity'],'factor_panel':tr['panel'],
                   'paired_certified':proof['pair']['certified'],
                   'paired_residual_upper':val(proof['pair']['residual_norm_upper_dyadic']),
                   'direct_certified':proof['direct_factor_action']['certified']}),flush=True)
    return records

def run200(h):
    records=[]
    for p in h['parities']:
        H=head(p,200)
        prior=certify_by_congruence(H,[212],F(0),absolute_bound=True)
        check(prior['status']=='certified','independent archived 200+12 gate')
        for panel in (32,64,100,200):
            start=time.monotonic();stages=point_chain(H,panel)
            if stages is None:
                records.append({'modes':200,'parity':p['parity'],'factor_panel':panel,'status':'inconclusive_point_chain'})
                continue
            R=compose(stages);dense=interval_gate(H,R)
            if not dense['certified']:
                records.append({'modes':200,'parity':p['parity'],'factor_panel':panel,'status':'inconclusive_dense_chain','dense':dense})
                continue
            X=stages[0]['X'];trial=[]
            for rank in (1,2,4,8):
                L,V=coupling_factors(X,rank)
                stages[0]['factors']=(L,V)
                R=compose(stages);g=interval_gate(H,R)
                trial.append({'rank_cap':rank,'effective_rank':L.ncols(),'certified':g['certified'],
                              'residual_upper_dyadic':g['residual_norm_upper_dyadic']})
                if g['certified']:break
                stages[0]['factors']=None
            record=stored_chain(stages);stages=restore(record)
            R=compose(stages);dense=interval_gate(H,R)
            check(dense['certified'],'exact chain replay')
            reference=R.transpose()*(H*R)
            rank=None if stages[0]['factors'] is None else stages[0]['factors'][0].ncols()
            slots=X.nrows()*X.ncols() if rank is None else rank*(X.nrows()+X.ncols())
            row={'modes':200,'parity':p['parity'],'factor_panel':panel,'status':'dense_chain_certified',
                 'historical':prior,'rank_trials':trial,'selected_rank':rank,'moment_coupling_slots':slots,
                 'moment_dense_slots':X.nrows()*X.ncols(),'dense':dense,'saved_chain':record,
                 'proposal_and_dense_replay_seconds':time.monotonic()-start,'comparisons':[]}
            for b in (16,32):
                proof=compare(H,stages,b,reference);row['comparisons'].append(proof)
                print(json.dumps({'modes':200,'parity':p['parity'],'factor_panel':panel,'column_panel':b,
                       'selected_rank':rank,'moment_slots':slots,'paired_certified':proof['pair']['certified'],
                       'paired_residual_upper':val(proof['pair']['residual_norm_upper_dyadic']),
                       'direct_certified':proof['direct_factor_action']['certified'],
                       'pair_seconds':proof['pair_seconds'],'direct_seconds':proof['direct_factor_action_seconds']}),flush=True)
            records.append(row)
    return records

def run(v94,t4,v95,out):
    out.mkdir(parents=True,exist_ok=True)
    a,am=authenticate(v94);chains,cm=audit(t4);h,hm=authenticate200(v95)
    with ctx.workprec(BITS):
        r64=run64(a,chains);r200=run200(h)
    result={'schema':'NUMERIA.P93V95T6.PAIRED_PANELS.1','v94_manifest':am,'v95t4_manifest':cm,'v95a_manifest':hm,
       'bits':BITS,'archive64':r64,'archive200':r200,
       'both_200_paired_certified':all(any(r['parity']==p and any(c['pair']['certified'] for c in r.get('comparisons',[])) for r in r200) for p in (0,1)),
       'both_200_compressed_paired_certified':all(any(r['parity']==p and r.get('selected_rank') is not None
             and any(c['pair']['certified'] for c in r.get('comparisons',[])) for r in r200) for p in (0,1)),
       'new_head_assembled':False,'pilot200_historical_certified':True,'pilot400_certified':False,
       'peak_process_memory_measured':False,'crossing_certified':False,'global_riemann_hypothesis_certified':False}
    (out/'paired-panels.json').write_text(json.dumps(result,separators=(',',':'))+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('v94','t4','v95','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();run(a.v94,a.t4,a.v95,a.out)
