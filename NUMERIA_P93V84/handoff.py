"""Pin completed V82 or successful same-run predecessor; verify archive bytes.
V83 independently verifies the stream and restores and recertifies both heads.
"""
import json,os,re,subprocess
from pathlib import Path
from NUMERIA_P93V72.handoff import check,unpack
from NUMERIA_P93V83.handoff import select
PAIRS=((1000,1500),(1500,2000),(2000,2500),(2500,3000),(3000,3450),(3450,3450))
PINS={
 'evidence':(15778567571,'sha256:62e32608e1a437d7ead78f0ea09a76844884532fdc99d1e6e2ef6640e09fd165'),
 'checkpoint':(15779921804,'sha256:8170565673f1d1826737e6ee29114485cc4d674f448def02531252abfd274ce3')}
def main():
    repo=os.environ['GITHUB_REPOSITORY'];run=os.environ['GITHUB_RUN_ID'];sha=os.environ['GITHUB_SHA']
    start,target=int(os.environ['START_MODES']),int(os.environ['TARGET'])
    check((start,target) in PAIRS,'fixed stage pair')
    prefix=f'/repos/{repo}/actions'
    def api(p):return json.loads(subprocess.check_output(['gh','api',p]))
    initial=start==1000
    rid='47210557969' if initial else run
    source_sha='a8054b78fa9c9d9971783511ef88d78fb65fc5ac' if initial else sha
    source_path='.github/workflows/numeria-p93v82-progress.yml' if initial else '.github/workflows/numeria-p93v84-closure.yml'
    r=api(f'{prefix}/runs/{rid}')
    check(r['head_sha']==source_sha and r['head_repository']['full_name']==repo
          and r['path'].split('@')[0]==source_path,'source run/commit/workflow')
    if initial:
        check(r['status']=='completed' and r['conclusion']=='success','V82 completed')
    else:
        check(str(r['id'])==run and r['status']=='in_progress','same active run')
        producer=f'extend_{start}'
        jobs=api(f'{prefix}/runs/{rid}/jobs?per_page=100')['jobs']
        check(any(j['name']==producer and j['conclusion']=='success' and j['head_sha']==sha for j in jobs),'successful producer')
    arts=api(f'{prefix}/runs/{rid}/artifacts?per_page=100')['artifacts']
    root=Path('inherited');root.mkdir(exist_ok=False)
    out=Path('results');out.mkdir(exist_ok=False)
    records={}
    for folder in ('evidence','checkpoint'):
        name=({'evidence':'v82-head-evidence','checkpoint':'v82-last-checkpoint'}[folder] if initial else f'v84-{start}-{folder}')
        found=[a for a in arts if a['name']==name and not a['expired']]
        check(len(found)==1,'unique source artifact '+name)
        a=found[0];d=a.get('digest')
        check(isinstance(d,str) and re.fullmatch(r'sha256:[0-9a-f]{64}',d),'official archive digest')
        if initial:check((a['id'],d)==PINS[folder],'pinned V82 archive')
        z=root/(folder+'.zip')
        with z.open('wb') as f:subprocess.run(['gh','api',f"{prefix}/artifacts/{a['id']}/zip"],stdout=f,check=True)
        unpack(z,d[7:],root/folder);z.unlink()
        records[folder]={'id':a['id'],'name':name,'digest':d}
    h=select(root/'evidence',root/'checkpoint',start,target)
    (out/'source.json').write_text(json.dumps({'source_run':rid,'source_commit':source_sha,'artifacts':records,'handoff':h},indent=2)+'\n')
    print(json.dumps({'start':start,'target':target,'source_run':rid,'archive_identity_verified':True}),flush=True)
if __name__=='__main__':main()
