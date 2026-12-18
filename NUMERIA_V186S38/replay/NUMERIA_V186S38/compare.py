"""Compare S37 scalar and anisotropic Schur enclosures on the S38 targets."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx
from NUMERIA_V186S31.certify import ball, poles
from NUMERIA_V186S37.extended_congruence import data_block
from NUMERIA_V186S37.physical_probes import arch_tail_residual, interval_pair
from NUMERIA_V186S37.pilot_congruence import endpoint
from NUMERIA_V186S37.weighted_probes import ldl_lower_pivots
from .residual import authenticate


def compare(root):
    authenticate(root)
    source=json.loads((root/'NUMERIA_V186S37/evidence/ANISOTROPIC.json').read_bytes())
    width=F(source['width_exact'])
    records=[]
    with ctx.workprec(384):
        for p in (0,1):
            H,C,A,L,r,d,near,far,I=data_block(source['parities'][str(p)],6+p)
            y=ball(F(1,2))
            gram_tail=(1+y)*A+(1+1/y)*L
            pole,_=poles(width)
            error=arch_tail_residual(width,p)+endpoint(pole["physical_cross_norm_upper_before_head_congruence"])
            scalar=(1+y)*(C+gram_tail)/d+I*((1+1/y)*error*error/d)
            weighted=(1+y)*(C/near+gram_tail/far)+I*((1+1/y)*r*r/near)
            tests={}
            for name,loss in [('S37_scalar_T_floor',scalar),('S37_two_tail_floors',weighted)]:
                pivots=ldl_lower_pivots(H-loss,arb(0))
                tests[name]={'last_checked_pivot_index':len(pivots),'interval':interval_pair(pivots[-1]),
                             'strict_negative_pivot_for_surrogate_only':bool(pivots[-1]<0)}
            records.append({'parity':['even','odd'][p],'head_modes':6+p,'tests':tests})
    return {'young_parameter':'1/2','records':records}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--s37-root',type=Path,required=True)
    print(json.dumps(compare(p.parse_args().s37_root),sort_keys=True,indent=2))
