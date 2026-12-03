"""Reuse unchanged V82 assembly and context; recertify restored Arb heads."""
import argparse,json
from pathlib import Path
from time import perf_counter
from fractions import Fraction
from flint import ctx
from NUMERIA_P93V81.audit import plan,write
from NUMERIA_P93V81.source import require
from NUMERIA_P93V82.progress import (BITS,LABELS,STAGES,ROOT,assemble,context,certify,checkpoint)
from NUMERIA_P93V55_ADAPTIVE.checkpoint import load_checkpoint
from NUMERIA_P93V72.handoff import digest
from .handoff import select
from .stream import audit

def run(evidence,source,start,target,out,directory):
    h=select(evidence,source,start,target)
    out.mkdir(exist_ok=True,parents=True);directory.mkdir(exist_ok=True,parents=True)
    write(out/'handoff.json',h)
    write(out/'stream.json',audit(h['checkpoint'],h['context'],h['checkpoint_sha256'],h['gzip_bytes']))
    with ctx.workprec(BITS):
        data,endpoints=plan(scheme=3)
        require(data==json.loads((ROOT/'NUMERIA_P93V81/analytic.json').read_text())
                ==json.loads((evidence/'analytic.json').read_text()),'exact analytic replay')
        require(digest(evidence/'analytic.json')==h['analytic_sha256']
                and digest(evidence/'progression.json')==h['progression_sha256'],'unchanged authenticated source evidence')
        require(context(data,start)==h['context'],'unchanged V82 source context')
        write(out/'analytic.json',data)
        mats,sha=load_checkpoint(Path(h['checkpoint']),context=h['context'],shapes={x:(start,start) for x in LABELS},
                                expected_sha256=h['checkpoint_sha256'],symmetric=LABELS)
        heads=tuple(mats[x] for x in LABELS);prior=certify(heads)
        write(out/'resumed_from.json',{'modes':start,'data_sha256':sha,'sectors':prior})
        require(all(x['status']=='certified' for x in prior),'restored heads must be recertified')
        # Only a full-cut invocation can produce a crossing record.
        if start==3450:
            require(target==3450,'final cut')
            def f(pair):return Fraction(int(pair[0]))*Fraction(2)**int(pair[1])
            mu=Fraction(data['coupling']['tail_floor_lower_exact'])
            bridge=Fraction(data['coupling']['bridge_factor_lower_exact'])
            floors=[bridge*min(mu,f(x['whole_head_floor_lower_dyadic'])) for x in prior]
            require(min(floors)>0,'whole window positivity')
            write(out/'crossing.json',{'schema':'NUMERIA.P93V83.CROSSING.1','crossing':'19','cut_per_parity':3450,
                  'width_exact':h['context']['width_exact'],'bits':BITS,'source_progression_sha256':h['progression_sha256'],
                  'source_checkpoint_sha256':sha,'source_context':h['context'],'finite_heads':prior,
                  'full_window_floor_lower_exact':str(min(floors)),
                  'scope':'trusted assembled matrices restored and recertified, entries not independently rebuilt',
                  'crossing_certified':True,'global_riemann_hypothesis_certified':False})
            return True
        stages=[]
        for n in (n for n in STAGES if start<n<=target):
            t=perf_counter();heads=assemble(n,data,endpoints,heads);rows=certify(heads,prior)
            passed=all(x['status']=='certified' for x in rows)
            s={'modes':n,'sectors':rows,'certified':passed}
            if passed:s['checkpoint']=checkpoint(directory,heads,data,n)
            stages.append(s);write(out/f'stage_{n}.json',s)
            write(out/'progression.json',{'schema':'NUMERIA.P93V82.HEAD.1','cut':3450,'bits':BITS,
                  'plan_sha256':context(data,n)['plan_sha256'],'stages':stages,
                  'head_at_cut_certified':n==3450 and passed,'crossing_certified':False})
            print(json.dumps({'modes':n,'statuses':[x['status'] for x in rows],'certified':passed,
                              'seconds':round(perf_counter()-t,3)}),flush=True)
            if not passed:return False
            prior=rows
        return bool(stages and stages[-1]['modes']==target and stages[-1]['certified'])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--evidence',type=Path,required=True)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--start',type=int,required=True)
    p.add_argument('--target',type=int,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--checkpoints',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if run(a.evidence,a.source,a.start,a.target,a.out,a.checkpoints) else 2)
