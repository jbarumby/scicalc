"""Authenticated stage handoff for the V78 sequential closure workflow.

First input is pinned to the completed V73 run. Later inputs are produced
by successful prerequisite jobs in this exact workflow run and commit.
The official artifact ZIP digests are checked before extraction, followed
by V72 selection and the independent V74 stream audit. V71 remains unchanged.
"""
import json,os,re,subprocess
from pathlib import Path
from NUMERIA_P93V72.handoff import check,unpack,select,manifest
from NUMERIA_P93V74.stream import audit

def main():
    repo=os.environ['GITHUB_REPOSITORY']
    run=os.environ['GITHUB_RUN_ID']
    sha=os.environ['GITHUB_SHA']
    start=int(os.environ['START_MODES']);target=int(os.environ['TARGET'])
    check((start,target) in ((1750,2250),(2250,2750),(2750,3230),(3230,3230)),'fixed closure stages')
    prefix=f'/repos/{repo}/actions'
    def api(path):return json.loads(subprocess.check_output(['gh','api',path]))
    def download(ident,path):
        with path.open('wb') as f:
            subprocess.run(['gh','api',f'{prefix}/artifacts/{ident}/zip'],stdout=f,check=True)
    root=Path('inherited');root.mkdir(exist_ok=False)
    out=Path('results');out.mkdir(exist_ok=False)
    initial=start==1750
    rid='46770595153' if initial else run
    source_sha='7eb698c811db599d2f2e0e84bf78d9ca2dc342ab' if initial else sha
    source_path='.github/workflows/numeria-p93v73-resume.yml' if initial else '.github/workflows/numeria-p93v78-closure.yml'
    r=api(f'{prefix}/runs/{rid}')
    check(r['head_sha']==source_sha and r['head_repository']['full_name']==repo and r['path'].split('@')[0]==source_path,'source run/commit/workflow identity')
    if initial:
        check(r['status']=='completed' and r['conclusion']=='success','V73 source completion')
    else:
        check(str(r['id'])==run and r['status']=='in_progress','same active run')
        # Explicit producer success, in addition to workflow needs dependency.
        producer={2250:'extend_2250',2750:'extend_2750',3230:'extend_3230'}[start]
        jobs=api(f'{prefix}/runs/{rid}/jobs?per_page=100')['jobs']
        check(any(j['name']==producer and j['conclusion']=='success' for j in jobs),'successful producer')
    arts=api(f'{prefix}/runs/{rid}/artifacts?per_page=100')['artifacts']
    pins={'evidence':(15556395371,'sha256:c1f08ffa00653af7095296d4de955cfec4457ae38f40409c66fcda8a8be7ea63'),
          'checkpoint':(15555309996,'sha256:135ccc79866aadca8cfb5d50ed090b709853add9138499aadb0bb4d68a98cccf')}
    source_artifacts={}
    for folder in ('evidence','checkpoint'):
        name=({'evidence':'v71-head-evidence','checkpoint':'v71-last-checkpoint'}[folder] if initial else f'v78-{start}-{folder}')
        found=[a for a in arts if a['name']==name and not a['expired']]
        check(len(found)==1,'unique current source artifact '+name)
        a=found[0];d=a.get('digest')
        check(isinstance(d,str) and re.fullmatch(r'sha256:[0-9a-f]{64}',d),'official archive digest')
        if initial:check((a['id'],d)==pins[folder],'pinned V73 archive')
        z=root/(folder+'.zip');download(a['id'],z);unpack(z,d[7:],root/folder);z.unlink()
        source_artifacts[folder]={'id':a['id'],'digest':d,'name':name}
    z=root/'analytic.zip';download(15442291610,z)
    unpack(z,'7914b9e7ffa6164fab19b764025284390720369b4ff1704e1b8c6eb6317557cb',root/'analytic');z.unlink()
    check(manifest(root/'analytic').get('deficit10.csv')=='58d1e0010ffd264b7d99b28b432a5221fb82156483f801f90acb933eef7c0561','pinned spectral table')
    h=select(root/'evidence',root/'checkpoint',target)
    check(h['modes']==start and h['target']==target,'stage binding')
    path=Path(h['checkpoint']);side=json.loads(path.with_suffix('.json').read_text())
    report=audit(path,side['context'],h['checkpoint_sha256'],side['gzip_bytes'])
    h.update(source_run=rid,source_commit=source_sha,source_artifacts=source_artifacts)
    (out/'handoff.json').write_text(json.dumps(h,indent=2)+'\n')
    (out/'stream-audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'start':start,'target':target,'action':h['action'],'source_run':rid,'stream_status':report['status'],'entries':report['triangular_entries']}),flush=True)

if __name__=='__main__':main()
