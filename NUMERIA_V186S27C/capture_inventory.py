"""Record the artifact ID, run, commit, size and SHA-256 supplied by GitHub."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from subprocess import check_output

REPO = 'jbarumby/scicalc'
RUNS = {
    'S20': (49666632880, '291f07a4731ba2fb715c671323b8d8405e6dbb40'),
    'S24': (49676709983, '4932f3fc9b940754fda3201be73f81e52290df78'),
    'S25-pilots': (49687709016, '62a6cde35efe9cb8e745acc2932321a03f2dec06'),
    'S26': (49689103600, '514dc8c7f01a5fcb5fc97aa0dc838edfc2062657'),
}


def need(value, message):
    if not value:
        raise ArithmeticError(message)


def api(path):
    return json.loads(check_output(['gh','api',f'repos/{REPO}/{path}']))


def capture(item):
    stage,(run_id,commit)=item
    run=api(f'actions/runs/{run_id}')
    need(run['id']==run_id and run['head_sha']==commit and run['conclusion']=='success','run identity and success')
    listed=api(f'actions/runs/{run_id}/artifacts?per_page=100')
    need(len(listed['artifacts'])==listed['total_count'],'incomplete artifact API page')
    artifacts=[]
    for entry in listed['artifacts']:
        context=entry['workflow_run']
        need(context['id']==run_id and context['head_sha']==commit,'artifact run or commit')
        digest=entry['digest']
        need(digest.startswith('sha256:') and len(digest)==71,'artifact SHA-256 missing')
        artifacts.append({'id':entry['id'],'name':entry['name'],'bytes':entry['size_in_bytes'],
                          'sha256':digest[7:],'expired':entry['expired']})
    listed_jobs=api(f'actions/runs/{run_id}/jobs?per_page=100')
    need(len(listed_jobs['jobs'])==listed_jobs['total_count'],'incomplete jobs API page')
    jobs=[{k:j[k] for k in ('id','name','conclusion')} for j in listed_jobs['jobs']]
    return stage,{'run':run_id,'commit':commit,'conclusion':run['conclusion'],'branch':run['head_branch'],
                  'artifacts':sorted(artifacts,key=lambda a:a['id']),'jobs':sorted(jobs,key=lambda j:j['id'])}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    with ThreadPoolExecutor(max_workers=4) as pool:
        stages=dict(pool.map(capture,RUNS.items()))
    args.output.write_text(json.dumps({'repository':REPO,'stages':stages},indent=2,sort_keys=True)+'\n')
