"""Call the unchanged V83 continuation and check its exact scope."""
import json,os,subprocess,sys
from pathlib import Path
from fractions import Fraction
from NUMERIA_P93V72.handoff import check
from .handoff import PAIRS
def main():
    start,target=int(os.environ['START_MODES']),int(os.environ['TARGET'])
    check((start,target) in PAIRS,'fixed stage pair')
    subprocess.run([sys.executable,'-u','-O','-m','NUMERIA_P93V83.resume','--evidence','inherited/evidence','--source','inherited/checkpoint','--start',str(start),'--target',str(target),'--out','results','--checkpoints','checkpoints'],check=True)
    s=json.loads(Path('results/stream.json').read_text())
    check(s['status']=='structural_integrity_pass' and s['triangular_entries']==start*(start+1),'stream audit')
    print(json.dumps({'start':start,'stream_status':s['status'],'entries':s['triangular_entries']}),flush=True)
    if start==3450:
        r=json.loads(Path('results/crossing.json').read_text())
        check(r['schema']=='NUMERIA.P93V83.CROSSING.1' and r['crossing']=='19' and r['cut_per_parity']==3450
              and r['crossing_certified'] is True and r['global_riemann_hypothesis_certified'] is False
              and Fraction(r['full_window_floor_lower_exact'])>0,'final scope')
        print(json.dumps({'crossing_certified':True,'cut_per_parity':3450,'global_riemann_hypothesis_certified':False,
                          'full_window_floor_lower_exact':r['full_window_floor_lower_exact']}),flush=True)
    else:
        r=json.loads(Path('results/progression.json').read_text());last=r['stages'][-1]
        check(last['modes']==target and last['certified'] is True and [x['parity'] for x in last['sectors']]==[0,1]
              and all(x['status']=='certified' and x['rank']==0 and x['dimension']==target for x in last['sectors'])
              and r['head_at_cut_certified']==(target==3450) and r['crossing_certified'] is False,'target scope')
if __name__=='__main__':main()
