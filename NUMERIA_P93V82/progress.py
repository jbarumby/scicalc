"""Resume authenticated V81 pilots without changing their hashed source files."""
import argparse,hashlib,json
from fractions import Fraction
from math import factorial
from pathlib import Path
from time import perf_counter
from flint import arb,arb_mat,ctx
from NUMERIA_P93V81.audit import plan,write
from NUMERIA_P93V81.source import require
from NUMERIA_P93V81.quadrature import ball
from NUMERIA_P93V81.pilot import (_spectral,_gram,_band_endpoints,context as pilot_context,
                                  BITS,LABELS,ENCLOSURE_SOURCES,_canonical_digest)
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V55_ADAPTIVE.checkpoint import load_checkpoint,save_checkpoint
from NUMERIA_P93V55_ADAPTIVE.gate import gate,decode
from NUMERIA_P93V55_ADAPTIVE.join_gate import shifted_schur
LOCALIZATION=600
STAGES=(600,800,1000,1250,1500,1750,2000,2250,2500,2750,3000,3250,3450)
ROOT=Path(__file__).resolve().parents[1]
SOURCE_FILES=ENCLOSURE_SOURCES+("NUMERIA_P93V82/progress.py",
                               "NUMERIA_P93V55_ADAPTIVE/gate.py","NUMERIA_P93V55_ADAPTIVE/join_gate.py")

def context(data,n):
    c=pilot_context(data,n)
    c["plan_sha256"]=_canonical_digest({"analytic":data,"sources":{
        s:hashlib.sha256((ROOT/s).read_bytes()).hexdigest() for s in SOURCE_FILES},
        "localization":LOCALIZATION})
    return c

def localized_columns(endpoints,modes,width,previous):
    stop=min(modes,LOCALIZATION)
    if previous>=stop:return None
    return _gram(endpoints,stop,width,previous)

def diagonal_penalty(j,outer):
    return ball(outer["localization_cap_exact"]) if j>=LOCALIZATION else arb(0)

def assemble(modes, analytic, endpoints, prior=()):
    require(analytic["analytical_budgets_verified"] is True and modes in STAGES,
            "analytic gates and V82 dimensions")
    previous = prior[0].nrows() if prior else 0
    require(not prior or (len(prior) == 2 and previous < modes
                          and all(m.nrows() == m.ncols() == previous for m in prior)), "inherited shape")
    outer = analytic["coupling"]
    width = Fraction(outer["width_exact"])
    raw = _spectral(modes, previous, width)
    print("GL120 blocks assembled", flush=True)
    weighted = localized_columns(endpoints, modes, width, previous)
    print("localized deficit blocks assembled", flush=True)
    debit = _gram(_band_endpoints(outer), modes, width, previous)
    edge = ball(outer["edge_total_coefficient_upper_exact"])
    border = endpoint_coefficients(modes, width=width, omega=outer["edge_cutoff"])
    a = ball(width)
    z = a/2
    pole_scale = (arb.pi()/(2*z)).sqrt()
    poles = [pole_scale*(2*a*(2*n+1)).sqrt()*z.bessel_i(arb(2*n+1)/2) for n in range(2*modes)]
    scalar = ball(outer["edge_epsilon_upper_exact"])
    pole_schur = outer["pole_schur_debit"]
    scalar += ball(Fraction(pole_schur["numerator"], factorial(pole_schur["factorial_argument"])**2)
                   / Fraction(pole_schur["denominator_scale_exact"]))
    quadrature_error = arb(0, ball(analytic["quadrature"]["entry_error_upper_exact"]).upper())
    heads = [arb_mat(modes, modes) for _ in LABELS]
    for p, head in enumerate(heads):
        for j in range(previous):
            for i in range(j+1):
                head[i, j] = head[j, i] = prior[p][i, j]
        for j in range(previous, modes):
            col = j-previous
            for i in range(j+1):
                value = raw[p][i, col]
                if i >= previous:
                    value = value.intersection(raw[p][j, i-previous])
                value += quadrature_error + 2*(-1)**p*poles[2*i+p]*poles[2*j+p]
                value -= debit[p][i, col] + edge*border[p][i]*border[p][j]
                if j < LOCALIZATION:
                    value -= weighted[p][i, col]
                if i == j:
                    value += 2-scalar-diagonal_penalty(j, outer)
                require(value.is_finite(), "finite Arb entry")
                head[i, j] = head[j, i] = value
    return tuple(heads)



def certify(heads,prior=()):
    rows=[]
    for p,h in enumerate(heads):
        r=shifted_schur(h,prior[p]["dimension"],prior[p]["whole_head_floor_lower_dyadic"]) if prior else None
        if not r or r["status"]!="certified":
            r=gate(h,arb_mat(h.nrows(),0),arb(1))
        if r["status"]=="certified":
            require(decode(r["whole_head_floor_lower_dyadic"])>0,"positive certified floor")
        rows.append({"parity":p,**r})
    return rows

def checkpoint(directory,heads,data,n):
    f=directory/f"prime19-v82-{n}-p{BITS}.gz"
    c=context(data,n);m=dict(zip(LABELS,heads,strict=True))
    sha=save_checkpoint(f,m,context=c,symmetric=LABELS)
    _,restored=load_checkpoint(f,context=c,shapes={x:(n,n) for x in LABELS},
                               expected_sha256=sha,symmetric=LABELS,live=m)
    side={"file":f.name,"data_sha256":restored,"context":c,"gzip_bytes":f.stat().st_size}
    write(f.with_suffix(".json"),side)
    return side

def run(source,report,target,out,directory):
    require(target in STAGES,"target")
    out.mkdir(exist_ok=True,parents=True);directory.mkdir(exist_ok=True,parents=True)
    with ctx.workprec(BITS):
        data,endpoints=plan(scheme=3)
        require(data==json.loads((ROOT/"NUMERIA_P93V81/analytic.json").read_text()),"V81 exact analytic replay")
        write(out/"analytic.json",data)
        r=json.loads(report.read_text())
        cp=r["checkpoint"]
        require(r["schema"]=="NUMERIA.P93V81.PILOT.1" and r["both_pilot_parities_passed"] is True
                and r["context"]==cp["context"]==pilot_context(data,400)
                and cp["file"]==source.name and cp["gzip_bytes"]==source.stat().st_size
                and json.loads(source.with_suffix(".json").read_text())==cp
                and cp["data_sha256"]=="fcb9ab0b5b461cfdcded132603bb927d6beb86019e355542ce3de87f0cb59895",
                "authenticated V81 checkpoint and plan")
        m,sha=load_checkpoint(source,context=cp["context"],shapes={x:(400,400) for x in LABELS},
                              expected_sha256=cp["data_sha256"],symmetric=LABELS)
        heads=tuple(m[x] for x in LABELS)
        prior=certify(heads)
        write(out/"resumed_from.json",{"modes":400,"data_sha256":sha,"sectors":prior})
        require(all(x["status"]=="certified" for x in prior),"restore and recertify V81 400")
        stages=[]
        for n in (x for x in STAGES if x<=target):
            t=perf_counter()
            heads=assemble(n,data,endpoints,heads)
            rows=certify(heads,prior)
            passed=all(x["status"]=="certified" for x in rows)
            s={"modes":n,"sectors":rows,"certified":passed}
            if passed:s["checkpoint"]=checkpoint(directory,heads,data,n)
            stages.append(s);write(out/f"stage_{n}.json",s)
            write(out/"progression.json",{"schema":"NUMERIA.P93V82.HEAD.1","cut":3450,
                  "bits":BITS,"plan_sha256":context(data,n)["plan_sha256"],"stages":stages,
                  "head_at_cut_certified":n==3450 and passed,"crossing_certified":False})
            print(json.dumps({"modes":n,"statuses":[x["status"] for x in rows],
                              "certified":passed,"seconds":round(perf_counter()-t,3)}),flush=True)
            if not passed:return False
            prior=rows
        return True

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path,required=True)
    p.add_argument("--report",type=Path,required=True);p.add_argument("--target",type=int,choices=STAGES,default=1000)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--checkpoints",type=Path,required=True)
    a=p.parse_args()
    raise SystemExit(0 if run(a.source,a.report,a.target,a.out,a.checkpoints) else 2)
