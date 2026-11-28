"""Exact rational inner-tail floor for the fixed 3309 directional condition."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
A = F(1387,1000)
T = 4500
N0 = 3309
CANDIDATES = ((3135,F(1121,1000),F(9,10000),F(102,1000)),
              (3137,F(563,500),F(36,100000),F(111,1000)),
              (3150,F(1159,1000),F(4,10**7),F(1183,10000)))

def check(ok, label):
    if not ok:
        raise ArithmeticError(label)

def decode(pair):
    m,e = pair
    return F(int(m))*F(2)**e

def ceil_grid(x, scale):
    x *= scale
    return F(-(-x.numerator//x.denominator),scale)

# The exponential remainder is bounded by a geometric series of ratio 1/27.
E_UP = ceil_grid(sum((F(1,factorial(j)) for j in range(26)),F(0))
                + F(1,factorial(26))*F(27,26),10**18)

def expup(z):
    check(z>=0,"negative exponent")
    k=z.numerator//z.denominator
    return E_UP**k*(1+(E_UP-1)*(z-k))

def concentration(n,rho,t=T,*,refined=True):
    dr=rho-1/rho
    z=A*t*dr
    den=dr*(1-rho**-4)
    check(den>0,"invalid ellipse")
    if refined:
        # actual a > 1, so actual z>1; exp(z)/z increases on z>=1.
        check(t*dr>1,"need actual z>1")
        factor=expup(z/2)+F(11,7)*expup(z)/z
    else:
        factor=expup(z)
    return 2*rho**(-4*n)*factor/den

def run():
    budget=json.loads((ROOT/"NUMERIA_P93V40/edge_schur_complement.json").read_text())
    old=json.loads((ROOT/"NUMERIA_P93V39/hybrid39.json").read_text())
    c=F(old["c"])
    check(c==F(34164906632832863,18157142016000000),"historical c changed")
    check(F(1)<F(budget["width_exact"])<A and F(budget["rho_exact"])==F(33,25)
          and budget["omega"]==1600000 and budget["hybrid_theta_exact"]=="0","historical parameters")
    rows=[r for r in budget["results"] if r["modes"]==N0]
    check(len(rows)==2 and {r["parity"] for r in rows}=={0,1},"both parities")
    for r in rows:
        check(r["tail_certified_by_bound"],"outer tail gate")
        check(0<=decode(r["cross_majorant_multiplier_upper_dyadic"])<9,"outer cross multiplier")
        check(0<=decode(r["required_head_endpoint_weight_upper_dyadic"])<F(2,10**75),"edge multiplier")
    check(0<=decode(budget["edge_scalar_remainder_upper_dyadic"])<F(1,10**207),"epsilon")
    g0=F(3,10**71)
    check(concentration(N0,F(33,25),refined=False)<g0,"outer band concentration")
    w=8*(18**2*g0+F(48,factorial(2*N0))**2)
    check(18+9*8*18**2*g0<19,"effective band cap")
    records=[]
    for n,rho,g,mu in CANDIDATES:
        check(concentration(n,rho)<g,"inner concentration")
        # Full-line sinc norm squared = Omega/pi < 600000; use both parities.
        loss=18*g+F(72,factorial(2*n)**2)+9*w+F(2,10**75)*600000+F(1,10**207)
        check(2-c-loss>mu,"inner tail floor")
        records.append({"inner_split":n,"outer_split":N0,"rho":str(rho),
                        "concentration_upper":str(g),"tail_floor_lower":str(mu),
                        "remaining_modes_per_parity":N0-n,"certified":True})
    return {"schema":"NUMERIA.P93V45.INNER_TAIL.1",
            "scope":"tail compression of fixed corrected directional head; inner cross and head positivity still required",
            "conditional_on_historical_analytic_bounds":True,
            "outer_band_concentration_upper":str(g0),"c":str(c),"rows":records,
            "full_crossing_certified":False}

if __name__=="__main__":
    print(json.dumps(run(),indent=2))
