"""Structured factor and paired-panel replay of the archived V96 400+12 heads."""
import argparse,gzip,hashlib,json,time
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from flint import arb,ctx
from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V85.prime23 import check
from NUMERIA_P93V95T2.experiment import interval_gate
from NUMERIA_P93V95T4.experiment import point_chain,coupling_factors,compose,restore,stored_chain
from NUMERIA_P93V95T6.experiment import head,compare,val

BITS=768
SHA='782cf7e3464ef970e40ce92265bb04b38350e7537d105667c65274818bad7f4c'

def authenticate400(path):
    check(hashlib.sha256(path.read_bytes()).hexdigest()==SHA,'pinned V96 ZIP')
    with ZipFile(path) as z:
        names=z.namelist()
        check(len(names)==4 and set(names)=={'SHA256SUMS','joint.json.gz','ordinary.json.gz','replay.log'},'exact V96 members')
        data={n:z.read(n) for n in names}
    mf={}
    for line in data['SHA256SUMS'].decode('ascii').splitlines():
        h,n=line.split();n=n.removeprefix('./')
        check(n not in mf,'unique manifest');mf[n]=h
    check(mf=={n:hashlib.sha256(v).hexdigest() for n,v in data.items() if n!='SHA256SUMS'},'V96 full manifest')
    h=json.loads(gzip.decompress(data['joint.json.gz']))
    check(h['schema']=='NUMERIA.P93V96.PILOT400.1' and h['pilot400_certified'] is True and h['pilot200_certified'] is True
          and h['modes']==400 and h['rank']==12 and h['bits']==BITS
          and h['ordinary_sha256']==mf['ordinary.json.gz'] and [p['parity'] for p in h['parities']]==[0,1],'V96 context')
    for p in h['parities']:
        check([r['legendre_modes'] for r in p['prefixes']]==[200,250,300,350,400]
          and all(r['certified'] and r['joint_congruence']['status']=='certified' and r['residual_schur']['status']=='certified' for r in p['prefixes']),'all archived gates')
    return h,mf

def run400(h):
    records=[]
    for p in h['parities']:
        H=head(p,400)
        prior=certify_by_congruence(H,[412],F(0),absolute_bound=True)
        check(prior['status']=='certified','independent archived 400+12 gate')
        for panel in (64,200,400):
            start=time.monotonic();stages=point_chain(H,panel)
            if stages is None:
                records.append({'modes':400,'parity':p['parity'],'factor_panel':panel,'status':'inconclusive_point_chain'})
                continue
            R=compose(stages);dense=interval_gate(H,R)
            if not dense['certified']:
                records.append({'modes':400,'parity':p['parity'],'factor_panel':panel,'status':'inconclusive_dense_chain','dense':dense})
                continue
            X=stages[0]['X'];trial=[]
            for rank in (1,2,3,4,6,8):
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
            row={'modes':400,'parity':p['parity'],'factor_panel':panel,'status':'dense_chain_certified',
                 'historical':prior,'rank_trials':trial,'selected_rank':rank,'moment_coupling_slots':slots,
                 'moment_dense_slots':X.nrows()*X.ncols(),'dense':dense,'saved_chain':record,
                 'proposal_and_dense_replay_seconds':time.monotonic()-start,'comparisons':[]}
            for b in (32,64):
                proof=compare(H,stages,b,reference);row['comparisons'].append(proof)
                print(json.dumps({'modes':400,'parity':p['parity'],'factor_panel':panel,'column_panel':b,
                       'selected_rank':rank,'moment_slots':slots,'paired_certified':proof['pair']['certified'],
                       'paired_residual_upper':val(proof['pair']['residual_norm_upper_dyadic']),
                       'direct_certified':proof['direct_factor_action']['certified'],
                       'pair_seconds':proof['pair_seconds'],'direct_seconds':proof['direct_factor_action_seconds']}),flush=True)
            records.append(row)
    return records


def execute(archive,out):
    h,mf=authenticate400(archive);out.mkdir(parents=True,exist_ok=True)
    with ctx.workprec(BITS):
        records=run400(h)
    result={'schema':'NUMERIA.P93V96T.STRUCTURED400.1','source_sha256':SHA,'source_manifest':mf,'bits':BITS,'records':records,
        'both_paired_certified':all(any(r['parity']==p and any(c['pair']['certified'] for c in r.get('comparisons',[])) for r in records) for p in (0,1)),
        'both_compressed_paired_certified':all(any(r['parity']==p and r.get('selected_rank') is not None and r.get('moment_coupling_slots',4800)<4800
          and any(c['pair']['certified'] for c in r.get('comparisons',[])) for r in records) for p in (0,1)),
        'pilot400_historical_certified':True,'pilot600_certified':False,'new_head_assembled':False,
        'peak_process_memory_measured':False,'crossing_certified':False,'global_riemann_hypothesis_certified':False}
    (out/'structured400.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();execute(a.archive,a.out)
