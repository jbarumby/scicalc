"""Replay the original V97 edge coefficients and all 24 enriched responses."""
import sys, json, hashlib
from pathlib import Path
from fractions import Fraction as F
from flint import arb, arb_mat, ctx
from NUMERIA_P93V95A.nodes import configure, source
from NUMERIA_P93V89 import low_couplings as K
from NUMERIA_P93V85.prime23 import ball, scalar_budget, prime_terms, OMEGA, endpoint
from NUMERIA_P93V93B.joint import budget
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V88.gram import matrix_bounds
from NUMERIA_P93V92.exact_decimal import fraction_from_text

def need(x, msg):
    if not x: raise ArithmeticError(msg)
def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def bounds(x):
    return [str(endpoint(x.lower())), str(endpoint(x.upper()))]
def write(p, obj):
    Path(p).write_text(json.dumps(obj, sort_keys=True, indent=2)+'\n')
def main():
    sys.set_int_max_str_digits(0)
    out=Path("edge-results");out.mkdir(exist_ok=True)
    need(sha("prepared/refined-gram.json")=="04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a","gram digest")
    need(sha("prepared/nodes.json")=="1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a","nodes digest")
    gram=json.loads(Path("prepared/refined-gram.json").read_text())
    nodes=json.loads(Path("prepared/nodes.json").read_text())
    configure()
    width,blocks=source()
    need(F(nodes["width_exact"])==width and F(gram["width_exact"])==width,"width")
    need(len(blocks)==len(nodes["blocks"])==3 and nodes["nodes"]==128,"three 128-atom blocks")
    for s,r in zip(blocks,nodes["blocks"],strict=True):
        need(s["block"]==r["block"],"block")
        need(s["nodes"]==[fraction_from_text(x) for x in r["nodes_exact"]],"exact atom nodes")
        need([sum(map(abs,w)) for w in s["weights"]]==[fraction_from_text(x) for x in r["weight_l1_exact"]],"exact weight sums")
        need(s["errors"]==[fraction_from_text(x) for x in r["source_errors_exact"]],"source errors")
    with ctx.workprec(768):
        scalar,gamma,epsilon=scalar_budget(width,prime_terms())
        b=budget(width,gamma,epsilon)
        need(endpoint(gamma)>0 and endpoint(epsilon)>0 and b["mu"]>0,"positive historical coefficients")
        ae=gamma+ball(b["edge"])
        write(out/"scalar.json",{"width_exact":str(width),"gamma_exact":str(endpoint(gamma)),"epsilon_exact":str(endpoint(epsilon)),"mu_exact":str(b["mu"]),"betas_exact":[str(x) for x in b["betas"]],"outer_edge_exact":str(b["edge"]),"outer_pole_exact":str(b["pole"]),"edge_coefficient_bounds":bounds(ae),"gamma_cap_verified":endpoint(gamma)<F(2005,10**79),"source_commit":"f0be347e9bf33ce37e1e094308253d61df189557","precision":768,"head650_release":False,"crossing_certified":False,"RH_certified":False})
        print("Historical scalar coefficients replayed",flush=True)
        a=ball(width)
        _,raw=K.prepare_groups(a,blocks,width)
        inverse=K.inverse_bases(gram)
        legs=endpoint_coefficients(650,width=width,omega=OMEGA)
        result=[]
        for p in (0,1):
            m=inverse[p]*arb_mat(12,1,raw[p])
            need(len(legs[p])==650 and m.nrows()==12 and all(x.is_finite() for x in list(m.entries())+legs[p]),"finite response geometry")
            result.append({"parity":p,"legendre_edges":[bounds(x) for x in legs[p]],"enriched_edges":[bounds(x) for x in m.entries()],"raw_enriched_edges":[bounds(x) for x in raw[p]]})
        write(out/"edge-responses.json",{"parities":result,"source_nodes_sha256":sha("prepared/nodes.json"),"gram_sha256":sha("prepared/refined-gram.json"),"precision":768,"source_commit":"f0be347e9bf33ce37e1e094308253d61df189557","head650_release":False,"crossing_certified":False,"RH_certified":False})
        print("24 enriched and 1300 Legendre edge responses enclosed",flush=True)
if __name__=="__main__":main()
