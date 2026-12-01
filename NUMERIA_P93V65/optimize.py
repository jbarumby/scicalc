"""V65: exact reweighting preserving pointwise dominance over V63."""
from fractions import Fraction as F
from math import factorial
import json,argparse
from NUMERIA_P93V57.budget import run as budget, log, amp, up, W, ETA, PI_L, OMEGA, check

NEW=(F(1,1024),)*6+(F(127,128),F(1,1024),F(1,1024))
MU=F(509999999999,10**12)

def optimize(chords,panels):
    check(chords['schema']=='NUMERIA.P93V62.CHORDS.1' and panels['schema']=='NUMERIA.P93V63.PANELS.1','source schema')
    check(chords['table_sha256']==panels['table_sha256'] and panels['cut']==3230,'source binding')
    check(sum(NEW)==sum(W)==1 and min(NEW)>0,'external weights')
    base=budget();a=F(base['width_exact']);dl,dh=log(17);delta=2*a-dl
    check(0<2*a-dh<=delta,'crossing width')
    kap=amp(17,17)[1];gamma=up(4*kap*(1+ETA)*delta)
    eps=up(4*kap*(1+ETA)*delta**3*OMEGA**3/(9*PI_L))
    oldgamma=F(base['gamma_upper']);oldeps=F(base['epsilon_upper_exact']);norm=base['edge_norm_upper']
    edge=gamma+gamma**2*norm/(NEW[8]*MU);oldedge=oldgamma+oldgamma**2*norm/(W[8]*MU)
    pole=F(48,factorial(6460))**2/MU
    check(edge<oldedge and eps+pole/NEW[7]<oldeps+pole/W[7],'total edge and scalar dominance')
    check(gamma<oldgamma and eps<oldeps,'improved tail reserve')
    rec=next(x for x in base['candidates'] if x['N']==3230)
    early=[]
    for i,b in enumerate(rec['bands'][:6]):
        c=361*F(b['g_upper'])/(MU*NEW[i]);old=361*F(b['g_upper'])/(MU*W[i])
        check(c<=old,'early band dominance');early.append(str(c))
    oldtrace=F(panels['old_trace_upper']);parts=[]
    for c,p in zip(chords['panels'],panels['panels'],strict=True):
        check((c['left'],c['right'])==(p['left'],p['right']),'partition')
        g=F(p['trace_upper']);m=F(c['uniform_max']);w=F(p['weight'])
        check(g>0 and m>0 and w>0,'positive inputs')
        parts.append((c,g,m,w))
    check(len(parts)==17 and sum(x[3] for x in parts)==1,'internal weights')
    lower=[W[6]/NEW[6]*w for c,g,m,w in parts]
    b=[g*m/(oldtrace*361) for c,g,m,w in parts]
    def required(t):return [max(l,v/t) for l,v in zip(lower,b,strict=True)]
    lo,hi=F(0),F(1);check(sum(required(hi))<=1,'initial feasibility')
    for _ in range(80):
        mid=(lo+hi)/2
        if sum(required(mid))<=1:hi=mid
        else:lo=mid
    ws=required(hi);ws[-1]+=1-sum(ws)
    check(sum(ws)==1 and min(ws)>0,'new internal weights')
    rows=[]
    for (c,g,m,w),v in zip(parts,ws,strict=True):
        old=g/(MU*W[6]*w);new=g/(MU*NEW[6]*v)
        check(new<=old,'pointwise chord dominance')
        rows.append({'left':c['left'],'right':c['right'],'trace_upper':str(g),'old_weight':str(w),'new_weight':str(v),'old_coefficient':str(old),'new_coefficient':str(new),'old_uniform':str(old*m),'new_uniform':str(new*m),'ratio_display':float(new/old)})
    before=max(F(r['old_uniform']) for r in rows);after=max(F(r['new_uniform']) for r in rows)
    check(after<before,'minimax improvement')
    return {'schema':'NUMERIA.P93V65.WEIGHTS.1','scope':'conditional on replayed V63 inputs and historical analytic lemmas; no finite-head or crossing certificate','cut':3230,'table_sha256':panels['table_sha256'],'mu':str(MU),'width_exact':str(a),'outer_weights_old':[str(w) for w in W],'outer_weights_new':[str(w) for w in NEW],'early_coefficients':early,'gamma_upper':str(gamma),'epsilon_upper':str(eps),'edge_total_upper':str(edge),'edge_ratio_display':float(edge/oldedge),'epsilon_ratio_display':float(eps/oldeps),'pole_weight':str(NEW[7]),'scalar_descriptor':{'epsilon':str(eps),'factorial_argument':6460,'numerator':48**2*1024,'tail_floor':str(MU)},'old_max_absolute':str(before),'new_max_absolute':str(after),'old_max_display':float(before),'new_max_display':float(after),'max_ratio_display':float(after/before),'minimax_bracket':[str(lo),str(hi)],'panels':rows,'dominates_v63':True,'crossing_certified':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('chords');p.add_argument('panels');a=p.parse_args()
    with open(a.chords) as c,open(a.panels) as g:print(json.dumps(optimize(json.load(c),json.load(g)),indent=2))
