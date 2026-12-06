"""Independent tighter enclosures of the *same* exact V88 moment sources.

Only representation changes: all d(t)(t-mid)^j integrals remain identical.
No historical files are changed; process-local constants are explicit.
"""
import json
from pathlib import Path
from flint import ctx
import NUMERIA_P93V88.gram as G
from NUMERIA_P93V89 import ordinary as O,exceptional as X,low_couplings as K
from NUMERIA_P93V89.provenance import enclosure
from NUMERIA_P93V85.prime23 import check

NODES=64
BITS=768
ORDINARY_RECIPROCAL_ORDER=80
LOW_RECIPROCAL_ORDER=32

_original_error=G.interpolation_error

def refined_error(a,length,mass,j,n=NODES):
    return _original_error(a,length,mass,j,n)

def configure():
    G.NODES=NODES
    G.interpolation_error=refined_error
    G.BITS=BITS
    O.NODES=NODES
    O.ORDER=ORDINARY_RECIPROCAL_ORDER
    X.NODES=NODES
    K.NRECIP=LOW_RECIPROCAL_ORDER

def refined_gram(out):
    r=G.run()
    check(r['nodes_per_block']==NODES and r['bits']==BITS and r['both_gram_spaces_certified'] is True,
          'fresh Gram context')
    (Path(out)/'refined-gram.json').write_text(json.dumps(r,indent=2)+'\n')
    print('fresh 64-node moment Gram certified',flush=True)
    return r

def overlap_check(fresh,old):
    check(all(fresh[k]==old[k] for k in ('width_exact','table_sha256','blocks','moment_degree')),
          'same mathematical source')
    with ctx.workprec(BITS):
        for p,q in zip(fresh['parities'],old['parities'],strict=True):
            check(p['parity']==q['parity'],'same parity')
            for a,b in zip(p['projected'],q['projected'],strict=True):
                check(a['removed_legendre_modes']==b['removed_legendre_modes'],'same projection')
                for x,y in zip(a['gram_intervals'],b['gram_intervals'],strict=True):
                    check(all(enclosure(u).overlaps(enclosure(v)) for u,v in zip(x,y,strict=True)),
                          'independent Gram overlap')
    print('fresh Gram agrees with all four historical Gram enclosures',flush=True)
