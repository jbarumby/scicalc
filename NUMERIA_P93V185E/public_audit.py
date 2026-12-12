"""Seven-panel raw Fourier–Legendre Arb check. Not an enriched replay."""
import argparse,json
from pathlib import Path
from flint import arb,ctx
from NUMERIA_P93V185B import gl_audit as g
from NUMERIA_P93V185E.arb_pilot import PANELS, selection
from fractions import Fraction as F

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);args=ap.parse_args()
    with ctx.workprec(768):
        width=g.prime23.trial_width()
        a=g.ball(width)
        beta=g.historical_beta(replay_source=True)
        betas=tuple(F(r['beta_exact']) for r in beta['bands'])
        terms=[(arb(q).log(),2*arb(p).log()/arb(q).sqrt()) for q,p in g.PRIMES]
        nodes=[arb.legendre_p_root(144,i,weight=True) for i in range(144)]
        g.require(all(w>0 for _,w in nodes),'positive weights')
        rows=[]
        for panel in PANELS:
            products=sum(g.inspect_node(a,nodes,panel,k,terms,betas) for k in (0,143))
            rows.append({'panel':panel,'nodes':2,'raw_products':products})
        result={'precision_bits':768,'rows':rows,'nodes_checked':sum(r['nodes'] for r in rows),
                'raw_products_checked':sum(r['raw_products'] for r in rows),
                'independent_enriched_integrand_replayed':False,'head650_release':False,
                'crossing_certified':False,'RH_certified':False}
    args.out.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':main()
