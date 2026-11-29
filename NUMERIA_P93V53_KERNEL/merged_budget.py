"""Merge the last two panels using an independent Bessel trace enclosure."""
from fractions import Fraction as F
from NUMERIA_P93V52_PANELS.panel_budget import run as prior
from .tail_kernel import run as tail,check
def run(rank=0):
    check(rank in (0,8,16),'supported ranks')
    pb=prior()
    rows=pb['panels']
    check([(x['left'],x['right']) for x in rows[-2:]]==[(4480,4496),(4496,4500)],'last panels')
    weight=sum(F(x['internal_weight']) for x in rows[-2:])
    check(weight==F(99,100),'combined weight')
    data=tail()
    bound=next(F(x['trace_upper']) for x in data['rows'] if (x['excluded_modes'],x['left'],x['right'])==(3150+rank,4480,4500))
    full=next(F(x['trace_upper']) for x in data['rows'] if (x['excluded_modes'],x['left'],x['right'])==(3150,4480,4500))
    for x in rows[-2:]:
        old=F(x['effective_g_upper'])
        check(full/weight<old,'strict trace-only Loewner gain')
        x['prior_effective_g_upper']=str(old)
        x['effective_g_upper']=str(bound/weight)
    pb.update(schema='NUMERIA.P93V53.MERGED_PANEL_BUDGET.1',explicit_rank=rank,combined_weight=str(weight),full_trace_upper=str(full),residual_trace_upper=str(bound),trace_only_dominates_v52=True,rank_variant_dominates_v52_not_claimed=True)
    pb['max_effective_g']=str(max(F(x['effective_g_upper']) for x in rows))
    pb['max_ratio_to_v51']=str(F(pb['max_effective_g'])/F(pb['old_g']))
    return pb
if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=2))
