"""Refined tail floor using the verified candidate table's negative support."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
from hashlib import sha256
import csv,json,argparse
from NUMERIA_P93V57.budget import band,run as old_budget,W,check
from .trace_budget import trace,ratio
SHA='58d1e0010ffd264b7d99b28b432a5221fb82156483f801f90acb933eef7c0561'

def run(table):
    raw=Path(table).read_bytes();check(sha256(raw).hexdigest()==SHA,'candidate table identity')
    reader=csv.reader(raw.decode().splitlines());check(next(reader)==['left16','right16','deficit_micro'],'columns')
    rows=[tuple(map(int,x)) for x in reader];check(all(25600<=l<r==l+1 and d>0 for l,r,d in rows) and all(a[1]<=b[0] for a,b in zip(rows,rows[1:])),'ordered cells')
    early=[x for x in rows if x[0]<72000];check(all(r<=72000 for l,r,d in early),'no crossing T')
    r=F(max(x[1] for x in early),16);peak=F(max(x[2] for x in early),10**6)
    check(r==F(71659,16) and peak==F(5446902,10**6),'negative support')
    old=old_budget();rows=[]
    for n in (3175,3180,3185,3190,3195,3200,3205,3210,3220,3230):
        q=ratio(n,r);g,_=trace(n,1600,r,q)
        loss=peak*g+19*band(n,0,1600,F(4))
        extra=F(old['gamma_upper'])*old['edge_norm_upper']+F(old['epsilon_upper_exact'])+F(72,factorial(2*n)**2)
        check(extra<F(1,10**64),'pole and edge')
        lower=F(51,100)-loss-F(1,10**64)
        mu=max((v for v in (F(0),F(1,4),F(48,100),F(1,2),F(509,1000),F(50999,100000),F(509999999999,10**12)) if v<lower),default=F(0))
        rows.append({'N':n,'negative_support_trace_upper':str(g),'loss_display':float(loss),'floor_lower_display':float(lower),'floor_used':str(mu)})
    n=3230; rec=next(x for x in old['candidates'] if x['N']==n)
    mu=F(rows[-1]['floor_used']);check(mu>F(1,2),'improved floor')
    g,_=trace(n,4250,4500,ratio(n,4500));last=rec['bands'][-1]
    check(g<F(last['g_upper']),'last-band gain')
    oldcoeff=19**2*F(last['g_upper'])/(W[6]*F(1,2));newcoeff=19**2*g/(W[6]*mu)
    return {'schema':'NUMERIA.P93V59.DEFICIT_FLOOR.1','scope':'conditional on V58 table replay and Schur cap; no matrix certificate','table_sha256':SHA,'negative_support_stop':str(r),'peak':str(peak),'rows':rows,'cut3230':{'floor':str(mu),'last_g':str(g),'old_coefficient':str(oldcoeff),'new_coefficient':str(newcoeff),'old_display':float(oldcoeff),'new_display':float(newcoeff),'ratio':float(newcoeff/oldcoeff)},'crossing_certified':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('table');a=p.parse_args();print(json.dumps(run(a.table),indent=2))
