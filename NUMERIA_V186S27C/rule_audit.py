"""Independently replay the canonical GL144 rational root and moment checks."""
import json
from fractions import Fraction
from flint import arb, ctx

from .pinned.bound_rule import N, S, RULE_SHA, ROWS_SHA, PANELS_SHA, certify, dyadic, floor, schedule, verify_moments


def audit():
    with ctx.workprec(1024):
        points=[arb.legendre_p_root(N,i,weight=True)[0] for i in range(N)]
        brackets=sorted(floor(dyadic(x.mid())) for x in points if x>0)
    rows=certify(brackets)
    width=Fraction(verify_moments(rows),S)
    return {'rule_sha256':RULE_SHA,'rows_sha256':ROWS_SHA,'schedule_sha256':PANELS_SHA,
            'roots':2*len(rows),'moments':2*N,'panels':len(schedule()),'max_moment_width_exact':str(width)}


if __name__=='__main__':
    print(json.dumps(audit(),sort_keys=True,indent=2))
