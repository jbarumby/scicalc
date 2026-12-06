"""Exact rational, near-Chebyshev atom nodes; no floating certificate premises."""
import csv,io,json
from functools import lru_cache
from fractions import Fraction as F
from math import cos,pi
from pathlib import Path
from flint import ctx
import NUMERIA_P93V88.gram as G
from NUMERIA_P93V89 import ordinary as O,exceptional as X,low_couplings as K
from NUMERIA_P93V91 import joint as J
from NUMERIA_P93V85.prime23 import trial_width,check
from NUMERIA_P93V87.provenance import read_table
from NUMERIA_P93V87.refine import _subcells,SUBDIVISIONS
from NUMERIA_P93V87.localization import HEAVY,HEAVY_SUPPORTS
from NUMERIA_P93V92.exact_decimal import fraction_to_text
NODES=128
BITS=768
GRID=2**16
ORIGINAL_ERROR=G.interpolation_error

def node_offsets(length,n=NODES):
    # Binary64 is only a proposal of rational nodes. The rigorous error
    # below uses exclusively the verified range and distinctness.
    ticks=sorted(round(GRID*cos(pi*(2*i+1)/(2*n))) for i in range(n))
    check(len(set(ticks))==n and all(-GRID<t<GRID for t in ticks),'distinct interior rational nodes')
    return [length*F(t,2*GRID) for t in ticks]

def weights_exact(nodes,ms,j):
    n=len(nodes)
    check(len(set(nodes))==n and len(ms)>=n+j,'distinct nodes and full exact moments')
    poly=[F(1)]
    for t in nodes:poly=G.multiply_linear(poly,t)
    result=[]
    for t in nodes:
        # Synthetic division of the common nodal polynomial by (x-t).
        q=[F(0)]*n;q[-1]=poly[-1]
        for k in range(n-2,-1,-1):q[k]=poly[k+1]+t*q[k+1]
        check(poly[0]+t*q[0]==0,'exact polynomial division')
        value=F(0)
        for c in reversed(q):value=value*t+c
        check(value!=0,'nonzero cardinal denominator')
        result.append(sum((c*ms[k+j] for k,c in enumerate(q)),F(0))/value)
    # Replay exactness for all n powers without huge decimal conversions.
    powers=[F(1)]*n
    for k in range(n):
        check(sum((w*v for w,v in zip(result,powers,strict=True)),F(0))==ms[k+j],
              'exact moment check')
        powers=[x*t for x,t in zip(powers,nodes,strict=True)]
    return result

@lru_cache(maxsize=1)
def source():
    table={int(l):int(d) for l,r,d in list(csv.reader(io.StringIO(read_table().decode('ascii'))))[1:]}
    ref=json.loads((G.ARCH/'refine.json').read_text());width=trial_width()
    check(F(ref['width_exact'])==width and ref['grid_subdivisions_per_old_cell']==SUBDIVISIONS,'refined source')
    blocks=[]
    with ctx.workprec(192):
        for block,(l,r),record in zip(HEAVY,HEAVY_SUPPORTS,ref['blocks'],strict=True):
            check(record['block']==block and record['support_units_16']==[l,r],'block geometry')
            rows=_subcells([(i,table[i]) for i in range(l,r)],SUBDIVISIONS)
            mid=F(l+r,32);length=F(r-l,16)
            ms=G.moments(rows,mid,NODES-1+3)
            check(ms[0]==F(record['fine_mass_upper_exact']) and all(ms[k]==F(record['centered_even_moments_exact'][str(k)]) for k in (6,8)),'mass and centered moments')
            nodes=node_offsets(length)
            check(all(abs(t)<length/2 for t in nodes),'within interpolation interval')
            weights=[weights_exact(nodes,ms,j) for j in range(4)]
            errors=[ORIGINAL_ERROR(width,length,ms[0],j,NODES) for j in range(4)]
            # Rigorous derivative bound and product <= length^96, independent
            # of numerical accuracy of the Chebyshev proposal.
            blocks.append({'block':block,'left':F(l,16),'right':F(r,16),'mid':mid,'mass':ms[0],
                           'nodes':[mid+t for t in nodes],'weights':weights,'errors':errors})
            print('exact rational node weights checked',block,
                  'absolute weight sums', [float(sum(map(abs,w))) for w in weights],flush=True)
    return width,blocks

def configure():
    G.NODES=O.NODES=X.NODES=NODES
    G.BITS=BITS
    G.source=source
    X.interpolation_weights=weights_exact
    G.interpolation_error=lambda a,l,m,j,n=NODES:ORIGINAL_ERROR(a,l,m,j,n)
    O.ORDER=160
    K.NRECIP=64
    J.ORDER=24

def fresh_gram(out):
    configure()
    report=G.run()
    check(report['nodes_per_block']==NODES and report['bits']==BITS and report['both_gram_spaces_certified'] is True,'fresh Gram')
    (Path(out)/'refined-gram.json').write_text(json.dumps(report,indent=2)+'\n')
    width,src=source()
    info={'nodes':NODES,'proposal_grid':GRID,'bits':BITS,'ordinary_GL':J.ORDER,'ordinary_reciprocal_order':O.ORDER,
          'low_reciprocal_order':K.NRECIP,'width_exact':fraction_to_text(width),
          'blocks':[{'block':s['block'],'nodes_exact':list(map(fraction_to_text,s['nodes'])),
                     'weight_l1_exact':[fraction_to_text(sum(map(abs,w))) for w in s['weights']],
                     'source_errors_exact':list(map(fraction_to_text,s['errors']))} for s in src]}
    (Path(out)/'nodes.json').write_text(json.dumps(info,indent=2)+'\n')
    return report
