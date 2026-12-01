"""Final crossing gate: refuse partial or untrusted matrix evidence.

The trusted checkpoint is not rebuilt here. Both full restored heads are
recertified in Arb, and the analytic plan is independently replayed.
"""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from flint import ctx
from NUMERIA_P93V55_ADAPTIVE.checkpoint import load_checkpoint
from .model import plan,CUT,check
from .audit import audit
from .progress import context,certify,LABELS,write

def header(record):
    check(record.get('schema')=='NUMERIA.P93V71.HEAD.1' and record.get('cut')==CUT,'wrong progression')
    bits=record.get('bits');check(type(bits) is int and bits in (512,768,1024),'precision')
    stages=record.get('stages')
    check(isinstance(stages,list) and stages and record.get('head_at_cut_certified') is True,'incomplete head')
    last=stages[-1]
    check(last.get('modes')==CUT and last.get('certified') is True,'full head required')
    sectors=last.get('sectors',[])
    check(len(sectors)==2 and [s.get('parity') for s in sectors]==[0,1] and all(s.get('status')=='certified' and s.get('dimension')==CUT and s.get('rank')==0 for s in sectors),'both full sectors required')
    return bits,last

def verify(table,progression,progression_sha,checkpoint,checkpoint_sha):
    raw=Path(progression).read_bytes();check(sha256(raw).hexdigest()==progression_sha,'external progression digest')
    record=json.loads(raw);bits,last=header(record)
    with ctx.workprec(bits):
        data=plan(table);analytic=audit(data,table);expected=context(data,CUT,bits)
        cp=last['checkpoint'];check(record['plan_sha256']==expected['plan_sha256'] and cp['context']==expected,'plan binding')
        check(cp['data_sha256']==checkpoint_sha and cp['file']==Path(checkpoint).name,'external checkpoint identity')
        meta=last['metadata']
        check(meta['quadrature_panels']==345 and meta['quadrature_order']==120 and meta['quadrature_entry_error_exact']==data['quadrature']['entry_error_exact'],'GL120 evidence')
        check(meta['chord_extra_GL120_entry_error_exact']==data['block_budget']['extra_GL120_entry_error_exact'] and F(data['block_budget']['tail_floor'])>0,'signed GL and tail binding')
        mats,digest=load_checkpoint(checkpoint,context=expected,shapes={x:(CUT,CUT) for x in LABELS},symmetric=LABELS,expected_sha256=checkpoint_sha)
        rows=certify(tuple(mats[x] for x in LABELS))
        check(all(r['status']=='certified' for r in rows),'restored full-head recertification failed')
        return {'schema':'NUMERIA.P93V71.CROSSING.1','crossing':'17','width_exact':data['width_exact'],'cut_per_parity':CUT,'bits':bits,'trusted_progression_sha256':progression_sha,'trusted_checkpoint_data_sha256':digest,
                'matrix_scope':'trusted checkpoint of assembled heads, restored and independently recertified; matrix entries not independently rebuilt',
                'analytic_premises':analytic,'finite_heads':rows,'crossing_certified':True,'global_riemann_hypothesis_certified':False}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--table',type=Path,required=True);p.add_argument('--progression',type=Path,required=True);p.add_argument('--progression-sha256',required=True);p.add_argument('--checkpoint',type=Path,required=True);p.add_argument('--checkpoint-sha256',required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    write(a.out,verify(a.table,a.progression,a.progression_sha256,a.checkpoint,a.checkpoint_sha256))
