"""Convert authenticated V61 prefix enclosures to exact V65 prefix enclosures."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import argparse,json
from flint import arb,arb_mat,ctx
from NUMERIA_P93V57.budget import check
from NUMERIA_P93V61.scalar import decode as scalar61
from NUMERIA_P93V61.progress import context as context61, certify
from NUMERIA_P93V65.progress import context as context65, write, LABELS
from NUMERIA_P93V65.model import plan,spectral,gram,ball,CUT,OMEGA
from NUMERIA_P93V65.audit import audit
from NUMERIA_P93V65.debit import scalar_value
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.directional_join import _symmetric
from NUMERIA_P93V40.prefix import _head_digest
from NUMERIA_P93V55_ADAPTIVE.checkpoint import load_checkpoint,save_checkpoint

def endpoints(rows):
    out={}
    for t,w in rows:
        t,w=F(t),F(w);out[t]=out.get(t,F(0))+w
    return {t:w for t,w in out.items() if w and t}

def diff_spec(old,new):
    """Prove nonnegative pointwise debit difference and bind implemented endpoints."""
    check(old['schema']=='NUMERIA.P93V61.PLAN.1' and new['schema']=='NUMERIA.P93V65.PLAN.1','plan schemas')
    check(all(k in new and new[k]==v for k,v in old.items() if k!='schema'),'identical base plan')
    check(old['cut']==new['cut']==CUT,'fixed cut')
    debit=new['optimized_debit'];proof=new['optimized_weights']
    check(proof['table_sha256']==old['table_sha256'],'same table')
    coeff=F(old['record']['bands'][-1]['coefficient_upper'])
    rows=new['chord_proof']['panels'];weights=proof['panels']
    check(len(rows)==len(weights)==17,'17 panels')
    expected={};linear={};error=F(0);max_ratio=F(0);cursor=4250
    for c,p in zip(rows,weights,strict=True):
        l,r=c['left'],c['right']
        check((l,r)==(p['left'],p['right']) and l==cursor<r<=4500,'panel partition')
        cursor=r
        k=F(p['new_coefficient']);a,b=F(c['linear']),F(c['constant'])
        lo,hi=F(c['lower']),F(c['upper'])
        check(k>0 and lo<hi and all(0<=k*(a*x+b)<=coeff for x in (lo,hi)),'pointwise Loewner transfer')
        max_ratio=max(max_ratio,max(k*(a*x+b)/coeff for x in (lo,hi)))
        const=coeff-k*b
        expected[F(l)]=expected.get(F(l),F(0))-const
        expected[F(r)]=expected.get(F(r),F(0))+const
        if a:
            check(l>=4256 and (l-16)%16==0 and r==min(l+16,4500),'complete GL panel')
            linear[str(l)]=str(k*a)
            error+=abs(k*a)*F(16*(r-l)*10**41,3*4**240)
        else:
            check(l==4250 or k*a==0,'constant panel')
    check(cursor==4500,'last panel')
    check(linear==debit['signed_linear_by_panel'] and error==F(debit['extra_GL120_entry_error_exact']),'signed implementation binding')
    diff=endpoints(old['cross_endpoints'])
    for t,v in endpoints(debit['constant_endpoints']).items():diff[t]=diff.get(t,F(0))-v
    diff={t:v for t,v in diff.items() if v}
    check(diff=={t:v for t,v in expected.items() if v},'constant implementation binding; earlier bands cancel')
    mu=F(old['tail_floor'])
    scalar=scalar61(old['scalar_descriptor'],cut=CUT,mu=mu)-scalar_value(proof)
    edge=F(old['record']['edge_total_coefficient_upper'])-F(proof['edge_total_upper'])
    check(scalar>=0 and edge>=0,'pole/edge dominance')
    return {'constant_endpoints':[[str(t),str(w)] for t,w in sorted(diff.items())],
            'linear_by_panel':linear,'delta_GL_error':str(error),'max_new_to_old_last_band_ratio':str(max_ratio),
            'edge_difference':str(edge),'scalar_difference_positive':scalar>0,'dominance_verified':True},scalar

def correction(modes,new,spec,scalar):
    width=F(new['width_exact'])
    # spectral() integrates factor (1-linears[l])*s.  For the difference
    # the factor is -k*a; integrate exactly the 16 aligned final panels.
    linear=spec['linear_by_panel']
    factors={str(l):str(1+F(linear.get(str(l),0))) for l in range(4256,4500,16)}
    raw,count=spectral(modes,width,panel_slice=slice(329,345),linears=factors)
    check(count==16,'16 complete GL panels')
    g=gram([(F(t),F(w)) for t,w in spec['constant_endpoints']],modes,width)
    error=arb(0,ball(spec['delta_GL_error']).upper())
    e=endpoint_coefficients(modes,width=width,omega=OMEGA)
    edge=ball(spec['edge_difference']);sc=ball(scalar)
    out=[]
    for p in (0,1):
        h=arb_mat(modes,modes)
        for j in range(modes):
            for i in range(j+1):
                v=raw[p][i,j].intersection(raw[p][j,i])+error
                v+=g[p][i,j].intersection(g[p][j,i])+edge*e[p][i]*e[p][j]
                if i==j:v+=sc
                check(v.is_finite(),'finite correction')
                h[i,j]=h[j,i]=v
        out.append(h)
    return tuple(out)

def run(table,old_plan_path,stage_path,checkpoint,expected_digest,modes,bits,out):
    check(modes in (200,400,600,800,1000,1250,1500,1750,2000,2250,2500,2750,3000) and bits in (512,768,1024),'prefix and precision')
    out.mkdir(parents=True,exist_ok=True)
    old=json.loads(old_plan_path.read_text());stage=json.loads(stage_path.read_text());cp=stage['checkpoint']
    check(stage['modes']==modes and stage['certified'] is True and cp['file']==checkpoint.name and cp['data_sha256']==expected_digest,'trusted source stage')
    with ctx.workprec(bits):
        new=plan(table);write(out/'plan.json',new);write(out/'analytic_audit.json',audit(new,table))
        spec,scalar=diff_spec(old,new);write(out/'difference.json',spec)
        old_context=context61(old,modes,bits)
        check(cp['context']==old_context,'original V61 context')
        mats,actual=load_checkpoint(checkpoint,context=old_context,shapes={x:(modes,modes) for x in LABELS},symmetric=LABELS,expected_sha256=expected_digest)
        previous=tuple(mats[x] for x in LABELS)
        prior=certify(previous)
        check(all(r['status']=='certified' for r in prior),'original head recertification')
        delta=correction(modes,new,spec,scalar)
        upgraded=tuple(_symmetric(a+b) for a,b in zip(previous,delta,strict=True))
        rows=certify(upgraded);passed=all(r['status']=='certified' for r in rows)
        result={'schema':'NUMERIA.P93V67.TRANSFER.1','scope':'trusted V61 prefix plus directed difference, exact V65 head enclosure; no independent rebuild of original entries','modes':modes,'bits':bits,'cut':CUT,'source_plan_file_sha256':sha256(old_plan_path.read_bytes()).hexdigest(),'source_stage_file_sha256':sha256(stage_path.read_bytes()).hexdigest(),'source_checkpoint_data_sha256':actual,'old_sectors':prior,'difference':spec,'difference_matrix_sha256':[_head_digest(h) for h in delta],'new_sectors':rows,'direct_recertified':passed,'crossing_certified':False}
        if passed:
            path=out/f'prime17-v65-head-{modes}-p{bits}.gz'
            c=context65(new,modes,bits);matrices=dict(zip(LABELS,upgraded,strict=True))
            d=save_checkpoint(path,matrices,context=c,symmetric=LABELS)
            _,checked=load_checkpoint(path,context=c,shapes={x:(modes,modes) for x in LABELS},symmetric=LABELS,expected_sha256=d,live=matrices)
            result['checkpoint']={'file':path.name,'data_sha256':checked,'context':c,'gzip_bytes':path.stat().st_size}
            write(path.with_suffix('.json'),result['checkpoint'])
        write(out/'transfer.json',result)
        print(json.dumps({'modes':modes,'source':'V61','target':'V65','status':[r['status'] for r in rows],'certified':passed,'quadrature_panels_for_difference':16}),flush=True)
        return passed

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--table',type=Path,required=True);p.add_argument('--old-plan',type=Path,required=True);p.add_argument('--stage',type=Path,required=True);p.add_argument('--checkpoint',type=Path,required=True);p.add_argument('--checkpoint-sha256',required=True);p.add_argument('--modes',type=int,default=800);p.add_argument('--bits',type=int,default=512);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if run(a.table,a.old_plan,a.stage,a.checkpoint,a.checkpoint_sha256,a.modes,a.bits,a.out) else 2)
