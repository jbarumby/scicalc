"""Persist corrected heads, certify new principal blocks, and resume safely."""
import argparse,json,hashlib
from pathlib import Path
from time import perf_counter
from flint import arb,arb_mat,ctx
from NUMERIA_P93V55_ADAPTIVE.checkpoint import save_checkpoint,load_checkpoint
from NUMERIA_P93V55_ADAPTIVE.gate import gate,decode
from NUMERIA_P93V55_ADAPTIVE.join_gate import shifted_schur
from .model import plan,assemble,CUT,check
from .audit import audit
from .transfer import upgrade
ROOT=Path(__file__).resolve().parents[1]
STAGES=(200,400,600,800,1000,1250,1500,1750,2000,2250,2500,2750,3000,3230)
LABELS=('head_even','head_odd')
FILES=('NUMERIA_P93V71/model.py','NUMERIA_P93V71/progress.py','NUMERIA_P93V71/audit.py','NUMERIA_P93V71/transfer.py','NUMERIA_P93V70/block_cert.py','NUMERIA_P93V70/budget.py','NUMERIA_P93V69/phase.py','NUMERIA_P93V68/localize.py','NUMERIA_P93V67/transfer.py','NUMERIA_P93V65/model.py','NUMERIA_P93V65/progress.py','NUMERIA_P93V65/audit.py','NUMERIA_P93V65/debit.py','NUMERIA_P93V65/optimize.py','NUMERIA_P93V63/model.py','NUMERIA_P93V63/progress.py','NUMERIA_P93V63/audit.py','NUMERIA_P93V63/debit.py','NUMERIA_P93V63/panel_budget.py',
'NUMERIA_P93V62/model.py','NUMERIA_P93V62/audit.py','NUMERIA_P93V62/debit.py','NUMERIA_P93V62/chords.py',
'NUMERIA_P93V50_SIGNED/signed_band.py','NUMERIA_P93V47_CAPS/symbol_caps.py',
'NUMERIA_P93V61/model.py','NUMERIA_P93V61/scalar.py','NUMERIA_P93V61/audit.py',
'NUMERIA_P93V46_BANDS/bands.py','NUMERIA_P93V58/propose.py','NUMERIA_P93V40/spectral_replay.py','NUMERIA_P93V40/transfer.py','NUMERIA_P93V40/prefix.py',
'NUMERIA_P93V40/assembly.py','NUMERIA_P93V40/bessel_energy.py','NUMERIA_P93V40/edge_sinc.py',
'NUMERIA_P93V57/budget.py','NUMERIA_P93V58/replay.py','NUMERIA_P93V58/schur.py',
'NUMERIA_P93V59/trace_budget.py','NUMERIA_P93V59/deficit_floor.py',
'NUMERIA_P93V55_ADAPTIVE/checkpoint.py','NUMERIA_P93V55_ADAPTIVE/gate.py',
'NUMERIA_P93V55_ADAPTIVE/join_gate.py','NUMERIA_P93V40/precondition.py','NUMERIA_P93V40/directional_join.py')
def digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def write(path,obj):
    temp=path.with_suffix('.tmp');temp.write_text(json.dumps(obj,indent=2)+'\n');temp.replace(path)
def context(data,n,bits):
    sources={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in FILES}
    return {'plan_sha256':digest({'plan':data,'sources':sources}),'modes':n,'bits':bits,
            'width_exact':data['width_exact'],'table_sha256':data['table_sha256'],'cut':CUT}
def certify(heads,prior=()):
    rows=[]
    for p,h in enumerate(heads):
        attempt=shifted_schur(h,prior[p]['dimension'],prior[p]['whole_head_floor_lower_dyadic']) if prior else None
        result=attempt if attempt and attempt['status']=='certified' else gate(h,arb_mat(h.nrows(),0),arb(1))
        if attempt and attempt['status']!='certified':result['shifted_schur_attempt']=attempt
        if result['status']=='certified':check(decode(result['whole_head_floor_lower_dyadic'])>0,'positive whole-head floor')
        rows.append({'parity':p,**result})
    return rows
def run(table,target,bits,out,checkpoints,resume=None,expected=None,resume_modes=None,source_plan=None,source_transfer=None):
    check(target in STAGES and bits in (512,768,1024),'target and bits')
    out.mkdir(parents=True,exist_ok=True);checkpoints.mkdir(parents=True,exist_ok=True)
    with ctx.workprec(bits):
        data=plan(table);write(out/'plan.json',data);write(out/'analytic_audit.json',audit(data,table))
        heads=();prior=[];stages=[];start=0
        if source_plan or source_transfer:
            check(source_plan and source_transfer and resume and expected and resume_modes==800 and target>=800,'authenticated V67 transfer arguments')
            n=resume_modes
            heads,prior,record=upgrade(data,source_plan,source_transfer,resume,expected,n,bits)
            path=checkpoints/f'prime17-v71-head-{n}-p{bits}.gz'
            ctx0=context(data,n,bits);mats=dict(zip(LABELS,heads,strict=True))
            sha=save_checkpoint(path,mats,context=ctx0,symmetric=LABELS)
            _,checked=load_checkpoint(path,context=ctx0,shapes={x:(n,n) for x in LABELS},symmetric=LABELS,expected_sha256=sha,live=mats)
            cp={'file':path.name,'data_sha256':checked,'gzip_bytes':path.stat().st_size,'context':ctx0,'restoration':'checked containment of each live triangular entry'}
            record['checkpoint']=cp
            stage={'modes':n,'certified':True,'metadata':{'method':'directed V65 to V70 difference','quadrature_panels_for_difference':16},'sectors':prior,'checkpoint':cp}
            write(path.with_suffix('.json'),cp);write(out/'transfer.json',record);write(out/f'stage_{n}.json',stage)
            stages.append(stage);start=n
            write(out/'progression.json',{'schema':'NUMERIA.P93V71.HEAD.1','plan_sha256':ctx0['plan_sha256'],'cut':CUT,'bits':bits,'stages':stages,'head_at_cut_certified':False,'crossing_certified':False})
            print(json.dumps({'modes':n,'statuses':[x['status'] for x in prior],'certified':True,'method':'V65 to V70 difference'}),flush=True)
        elif resume:
            check(expected and resume_modes in STAGES and resume_modes<target,'trusted resume arguments')
            n=resume_modes
            matrices,restored=load_checkpoint(resume,context=context(data,n,bits),shapes={x:(n,n) for x in LABELS},symmetric=LABELS,expected_sha256=expected)
            heads=tuple(matrices[x] for x in LABELS)
            # Do not accept an unauthenticated JSON floor: re-certify restored intervals.
            prior=certify(heads)
            write(out/'resumed_from.json',{'modes':n,'data_sha256':restored,'sectors':prior})
            check(all(x['status']=='certified' for x in prior),'restored head could not be recertified')
            start=n
        for n in (x for x in STAGES if start<x<=target):
            t=perf_counter()
            heads,meta=assemble(n,data,heads)
            rows=certify(heads,prior)
            passed=all(x['status']=='certified' for x in rows)
            stage={'modes':n,'certified':passed,'metadata':meta,'sectors':rows}
            if passed:
                path=checkpoints/f'prime17-v71-head-{n}-p{bits}.gz'
                ctx0=context(data,n,bits);mats=dict(zip(LABELS,heads,strict=True))
                sha=save_checkpoint(path,mats,context=ctx0,symmetric=LABELS)
                _,checked=load_checkpoint(path,context=ctx0,shapes={x:(n,n) for x in LABELS},symmetric=LABELS,expected_sha256=sha,live=mats)
                stage['checkpoint']={'file':path.name,'data_sha256':checked,'gzip_bytes':path.stat().st_size,'context':ctx0,
                  'restoration':'checked containment of each live triangular entry'}
                write(path.with_suffix('.json'),stage['checkpoint'])
            stages.append(stage);write(out/f'stage_{n}.json',stage)
            write(out/'progression.json',{'schema':'NUMERIA.P93V71.HEAD.1','plan_sha256':context(data,n,bits)['plan_sha256'],
                'cut':CUT,'bits':bits,'stages':stages,'head_at_cut_certified':n==CUT and passed,'crossing_certified':False})
            print(json.dumps({'modes':n,'statuses':[x['status'] for x in rows],'certified':passed,'seconds':round(perf_counter()-t,3)}),flush=True)
            if not passed:return False
            prior=rows
        return bool(stages and stages[-1]['modes']==target and stages[-1]['certified'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--table',type=Path,required=True);p.add_argument('--target',type=int,choices=STAGES,default=800);p.add_argument('--bits',type=int,choices=(512,768,1024),default=512);p.add_argument('--out',type=Path,required=True);p.add_argument('--checkpoints',type=Path,required=True);p.add_argument('--resume',type=Path);p.add_argument('--resume-sha256');p.add_argument('--resume-modes',type=int,choices=STAGES)
    p.add_argument('--source-plan',type=Path);p.add_argument('--source-transfer',type=Path)
    a=p.parse_args();r=(a.resume,a.resume_sha256,a.resume_modes)
    if any(r) and not all(r):p.error('resume requires file, trusted digest and size')
    raise SystemExit(0 if run(a.table,a.target,a.bits,a.out,a.checkpoints,*r,a.source_plan,a.source_transfer) else 2)
