"""Run the unchanged V71 numerical gate and independently check its outcome."""
import json,subprocess,sys
from pathlib import Path
from NUMERIA_P93V72.handoff import check
def main():
    h=json.loads(Path('results/handoff.json').read_text())
    common=['--table','inherited/analytic/deficit10.csv']
    if h['action']=='final_crossing':
        cmd=[sys.executable,'-u','-O','-m','NUMERIA_P93V71.final_crossing',*common,'--progression',h['progression'],'--progression-sha256',h['progression_sha256'],'--checkpoint',h['checkpoint'],'--checkpoint-sha256',h['checkpoint_sha256'],'--out','results/crossing.json']
        subprocess.run(cmd,check=True)
        r=json.loads(Path('results/crossing.json').read_text())
        check(r['crossing_certified'] is True and r['cut_per_parity']==3230 and r['global_riemann_hypothesis_certified'] is False,'final scope')
        print(json.dumps({'crossing_certified':True,'cut_per_parity':3230,'global_riemann_hypothesis_certified':False}),flush=True)
    else:
        check(h['action']=='extend','expected extend action')
        cmd=[sys.executable,'-u','-O','-m','NUMERIA_P93V71.progress',*common,'--target',str(h['target']),'--bits',str(h['bits']),'--resume',h['checkpoint'],'--resume-sha256',h['checkpoint_sha256'],'--resume-modes',str(h['modes']),'--out','results','--checkpoints','checkpoints']
        subprocess.run(cmd,check=True)
        r=json.loads(Path('results/progression.json').read_text());last=r['stages'][-1]
        check(last['modes']==h['target'] and last['certified'] is True and all(s['status']=='certified' for s in last['sectors']) and len(last['sectors'])==2,'complete target')
        check(r['head_at_cut_certified']==(h['target']==3230) and r['crossing_certified'] is False,'progress scope')
if __name__=='__main__':main()
