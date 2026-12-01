"""Validate an authenticated V71 evidence/checkpoint pair; select next gate.
Archive SHA-256 values must come from the trusted source run, not its contents.
The V71 runtime still checks matrix context, inner digest and recertifies in Arb.
"""
import argparse, hashlib, json, re, zipfile
from pathlib import Path, PurePosixPath

STAGES=(200,400,600,800,1000,1250,1500,1750,2000,2250,2500,2750,3000,3230)
CUT=3230
HEX=re.compile(r'[0-9a-f]{64}\Z')

def check(ok,msg):
    if not ok: raise ValueError(msg)
def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def unpack(path,expected,dest):
    check(isinstance(expected,str) and HEX.fullmatch(expected) and digest(path)==expected,'archive digest')
    dest=Path(dest);dest.mkdir(parents=True,exist_ok=False)
    with zipfile.ZipFile(path) as z:
        names=set()
        for i in z.infolist():
            p=PurePosixPath(i.filename)
            check(not p.is_absolute() and '..' not in p.parts and '\\' not in i.filename and i.filename not in names and (i.external_attr>>16)&0o170000!=0o120000,'unsafe archive member')
            names.add(i.filename)
        z.extractall(dest)
def manifest(root):
    root=Path(root);out={}
    for row in (root/'SHA256SUMS').read_text().splitlines():
        h,sep,name=row.partition('  ');p=PurePosixPath(name)
        check(sep and HEX.fullmatch(h) and len(p.parts)==1 and name not in out and p.name!='SHA256SUMS','invalid manifest entry')
        check(digest(root/p.name)==h,'manifest digest: '+name)
        check(p.name not in out,'duplicate manifest path');out[p.name]=h
    return out

def select(evidence,checkpoint,target):
    e=Path(evidence);c=Path(checkpoint);hashes=manifest(e)
    check({'plan.json','progression.json'}<=hashes.keys(),'missing plan/progression')
    rec=json.loads((e/'progression.json').read_text());plan=json.loads((e/'plan.json').read_text())
    check(rec.get('schema')=='NUMERIA.P93V71.HEAD.1' and rec.get('cut')==CUT and plan.get('schema')=='NUMERIA.P93V71.PLAN.1' and plan.get('cut')==CUT,'plan identity')
    bits=rec['bits'];check(type(bits) is int and bits in (512,768,1024),'precision')
    stages=rec['stages'];check(isinstance(stages,list) and stages,'empty stages')
    nums=[x['modes'] for x in stages];check(all(n in STAGES for n in nums) and nums==sorted(set(nums)),'stage order')
    check(all(x['certified'] is True for x in stages[:-1]),'failed intermediate stage')
    eligible=[x for x in stages if x['certified'] is True];check(eligible,'no certified stage')
    stage=eligible[-1];n=stage['modes'];name=f'stage_{n}.json'
    check(name in hashes and json.loads((e/name).read_text())==stage,'stage file binding')
    rows=stage['sectors'];check(len(rows)==2 and [x['parity'] for x in rows]==[0,1],'both parities')
    for x in rows:
        check(x['status']=='certified' and x['dimension']==n and x['rank']==0,'certified rank-zero sector')
        m,ex=x['whole_head_floor_lower_dyadic'];check(type(ex) is int and int(m)>0,'positive dyadic floor')
    cp=stage['checkpoint'];filename=f'prime17-v71-head-{n}-p{bits}.gz';p=c/filename
    check(cp['file']==filename and HEX.fullmatch(cp['data_sha256']) and p.is_file() and p.stat().st_size==cp['gzip_bytes'],'checkpoint identity')
    check(json.loads(p.with_suffix('.json').read_text())==cp,'checkpoint sidecar')
    ctx=cp['context'];check(ctx=={'plan_sha256':rec['plan_sha256'],'modes':n,'bits':bits,'width_exact':plan['width_exact'],'table_sha256':plan['table_sha256'],'cut':CUT} and HEX.fullmatch(ctx['plan_sha256']),'context binding')
    if n==CUT:
        check(stage==stages[-1] and rec['head_at_cut_certified'] is True and target==CUT,'full stage required')
        action='final_crossing'
    else:
        check(rec['head_at_cut_certified'] is False and target in STAGES and n<target<=STAGES[min(STAGES.index(n)+2,len(STAGES)-1)],'target must be next one or two stages')
        action='extend'
    return {'schema':'NUMERIA.P93V72.HANDOFF.1','action':action,'modes':n,'target':target,'bits':bits,'checkpoint':str(p),'checkpoint_sha256':cp['data_sha256'],'progression':str(e/'progression.json'),'progression_sha256':hashes['progression.json'],'plan_sha256':ctx['plan_sha256'],'crossing_certified':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--evidence',type=Path,required=True);p.add_argument('--evidence-sha',required=True);p.add_argument('--checkpoint',type=Path,required=True);p.add_argument('--checkpoint-archive-sha',required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--target',type=int,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    unpack(a.evidence,a.evidence_sha,a.out/'evidence');unpack(a.checkpoint,a.checkpoint_archive_sha,a.out/'checkpoint')
    result=select(a.out/'evidence',a.out/'checkpoint',a.target)
    (a.out/'handoff.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
