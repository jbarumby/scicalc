"""Validate a V82-format handoff, independent of Arb matrix restoration."""
import json,re
from pathlib import Path
from fractions import Fraction
from NUMERIA_P93V72.handoff import check,manifest,HEX
STAGES=(600,800,1000,1250,1500,1750,2000,2250,2500,2750,3000,3250,3450)
CUT=3450
def select(evidence,checkpoint,source_modes,target):
    e,c=Path(evidence),Path(checkpoint)
    hashes=manifest(e)
    check({'analytic.json','progression.json'}<=hashes.keys(),'required evidence')
    a=json.loads((e/'analytic.json').read_text());r=json.loads((e/'progression.json').read_text())
    check(a['schema']=='NUMERIA.P93V81.ANALYTIC.1' and a['analytical_budgets_verified'] is True
          and a['pilot_localization_scheme']==3 and a['prime_19_crossing_certified'] is False
          and a['coupling']['cut_per_parity']==CUT and Fraction(a['coupling']['tail_floor_lower_exact'])>0,'analytic identity')
    check(r['schema']=='NUMERIA.P93V82.HEAD.1' and r['cut']==CUT and r['bits']==512
          and r['crossing_certified'] is False and r['head_at_cut_certified'] is (source_modes==CUT)
          and isinstance(r['plan_sha256'],str) and HEX.fullmatch(r['plan_sha256']),'progression identity')
    stages=r['stages'];nums=[s['modes'] for s in stages]
    check(nums and all(n in STAGES for n in nums) and nums==list(STAGES[STAGES.index(nums[0]):STAGES.index(nums[-1])+1])
          and all(s['certified'] is True for s in stages),'complete consecutive certified source stages')
    s=stages[-1];n=s['modes']
    check(n==source_modes and f'stage_{n}.json' in hashes and json.loads((e/f'stage_{n}.json').read_text())==s,'source stage binding')
    rows=s['sectors'];check(len(rows)==2 and [x['parity'] for x in rows]==[0,1],'both sectors')
    for x in rows:
        check(x['status']=='certified' and x['rank']==0 and x['dimension']==n,'rank zero certified')
        m,ex=x['whole_head_floor_lower_dyadic']
        check(type(ex) is int and isinstance(m,str) and re.fullmatch(r'[0-9]+',m) and int(m)>0,'positive dyadic')
    cp=s['checkpoint'];filename=f'prime19-v82-{n}-p512.gz';p=c/filename
    check(cp['file']==filename and isinstance(cp['data_sha256'],str) and HEX.fullmatch(cp['data_sha256'])
          and p.is_file() and type(cp['gzip_bytes']) is int and cp['gzip_bytes']==p.stat().st_size,'checkpoint identity')
    check(json.loads(p.with_suffix('.json').read_text())==cp,'sidecar binding')
    expected={'plan_sha256':r['plan_sha256'],'modes':n,'bits':512,'width_exact':a['coupling']['width_exact'],'cut':CUT,'scheme':3}
    check(cp['context']==expected,'context binding')
    if n==CUT:check(target==CUT,'final target')
    else:check(target in STAGES and n<target<=STAGES[min(STAGES.index(n)+2,len(STAGES)-1)],'next one or two stages')
    return {'schema':'NUMERIA.P93V83.HANDOFF.1','modes':n,'target':target,'checkpoint':str(p),
            'checkpoint_sha256':cp['data_sha256'],'context':expected,'gzip_bytes':cp['gzip_bytes'],
            'progression_sha256':hashes['progression.json'],'analytic_sha256':hashes['analytic.json'],
            'crossing_certified':False}
