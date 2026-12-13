"""Source-pinned V97 exceptional compression replay, including a fresh Gram enclosure."""
import gzip, hashlib, json, sys
from pathlib import Path
from fractions import Fraction as F
from flint import arb, arb_mat, ctx
from NUMERIA_P93V95A.nodes import configure,source
from NUMERIA_P93V89 import exceptional as X
from NUMERIA_P93V88.gram import sample_kernel
from NUMERIA_P93V93B.joint import sym
from NUMERIA_P93V93A.stable import stable_bounds,frob,maxrad
from NUMERIA_P93V85.prime23 import ball,endpoint
from NUMERIA_P93V87.moment_budget import ETA
from NUMERIA_P93V92.exact_decimal import fraction_from_text

def need(x,m):
    if not x: raise ArithmeticError(m)
def pin(p,h):
    r=Path(p).read_bytes()
    need(hashlib.sha256(r).hexdigest()==h,'hash '+str(p))
    return r
def dy(x): return int(x[0])*F(2)**int(x[1])
def bounds(x):return [str(endpoint(x.lower())),str(endpoint(x.upper()))]
def write(p,x):Path(p).write_text(json.dumps(x,sort_keys=True,indent=2)+'\n')
def main():
    sys.set_int_max_str_digits(0)
    out=Path("exceptional-results");out.mkdir(exist_ok=True)
    prep=json.loads(gzip.decompress(pin("prepared/prepared.json.gz","1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82")))
    gram=json.loads(pin("prepared/refined-gram.json","04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a"))
    nodes0=json.loads(pin("prepared/nodes.json","1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a"))
    mom=json.loads(pin("historical-v97/NUMERIA_P93V87/moment_budget.json","db0f6410300552551ab35a4cc1ad5c9fc2942982571a49f8e43b5a7dd23f7e88"))
    configure();width,src=source()
    need(width==F(prep["width_exact"])==F(gram["width_exact"])==F(mom["width_exact"])==F(nodes0["width_exact"]),"width")
    need(ETA==F(mom["eta_exact"])==F(1,16) and prep["modes"]==600 and prep["rank"]==12,"geometry")
    for s,r in zip(src,nodes0["blocks"],strict=True):
        need(s["block"]==r["block"] and s["nodes"]==[fraction_from_text(x) for x in r["nodes_exact"]],"atoms")
        need([sum(map(abs,w)) for w in s["weights"]]==[fraction_from_text(x) for x in r["weight_l1_exact"]],"weights")
        need(s["errors"]==[fraction_from_text(x) for x in r["source_errors_exact"]],"errors")
    with ctx.workprec(768):
        a,nodes,errors,W,legs=X._kernel_geometry(width,src)
        _,density=X._densities(src)
        need(len(nodes)==384 and len(errors)==12,"atom dimensions")
        need(density[0][0]<src[0]["mass"] and all(m<=s["mass"] for (m,_),s in zip(density,src,strict=True)),"refined density masses")
        weights=[ball(w) for _,ws in density for w in ws]
        delta=ball(sum(X.interpolation_debit(width,s["right"]-s["left"],mass) for s,(mass,_) in zip(src,density,strict=True))).upper()
        d=ball(F(mom["refined_exceptional_combined_norm_upper_exact"])).upper()
        rows=[]
        for p in (0,1):
            g,inv=X._archive_cholesky(gram,p)
            q=len(nodes);K=arb_mat(q,q)
            for i,t in enumerate(nodes):
                for j,u in enumerate(nodes[:i+1]):K[i,j]=K[j,i]=sample_kernel(a,t,u,p)
            S=sym(K-legs[p]*legs[p].transpose())
            raw=W*S*W.transpose()
            fresh=X._error_matrix(raw,[raw[i,i].sqrt().upper() for i in range(12)],errors)
            need(all(g[i,j].overlaps(fresh[i,j]) for i in range(12) for j in range(12)),"Gram compatibility")
            e=frob(inv*arb_mat(12,1,[arb(0,v.upper()) for v in errors]))
            U0=inv*(W*S)
            V=arb_mat(612,q,[legs[p][j,i] if i<600 else U0[i-600,j] for i in range(612) for j in range(q)])
            WD=arb_mat(612,q,[V[i,j]*weights[j] for i in range(612) for j in range(q)])
            direct=sym(WD*V.transpose())
            action=WD*U0.transpose()
            completion=sym(WD*S*WD.transpose()-action*action.transpose())
            ed,ec=stable_bounds(d,delta,e)
            err=(ed+ball(1/ETA)*ec).upper()
            archived=dy(prep["parities"][p]["exceptional_error_upper_dyadic"])
            need(endpoint(err)<=archived,"V97 exceptional scalar loss")
            nominal=sym(direct+ball(1/ETA)*completion)
            # Save all nominal matrix endpoints; global error is recorded separately.
            target=out/f"exceptional-{p}.json.gz"
            payload={"parity":p,"dimension":612,"eta_exact":str(ETA),"global_error_upper_exact":str(endpoint(err)),
                     "nominal":[[bounds(nominal[i,j]) for j in range(612)] for i in range(612)]}
            target.write_bytes(gzip.compress((json.dumps(payload,separators=(',',':'))+'\n').encode(),mtime=0))
            rows.append({"parity":p,"atom_error_upper_exact":str(endpoint(delta)),"basis_error_upper_exact":str(endpoint(e)),"direct_error_upper_exact":str(endpoint(ed)),"completion_error_upper_exact":str(endpoint(ec)),"error_upper_exact":str(endpoint(err)),"archived_V97_error_exact":str(archived),"nominal_max_radius_exact":str(endpoint(maxrad(nominal))),"fresh_Gram_overlap":144,"matrix_sha256":hashlib.sha256(target.read_bytes()).hexdigest()})
            write(out/"summary.json",{"parities":rows,"source_commit":"f0be347e9bf33ce37e1e094308253d61df189557","precision":768,"norm_cap_premise":str(F(mom["refined_exceptional_combined_norm_upper_exact"])),"actual_density_masses_exact":[str(m) for m,_ in density],"head650_release":False,"crossing_certified":False,"RH_certified":False})
            print("exceptional",p,"error",float(err),"V97",float(archived),flush=True)
if __name__=="__main__":main()
