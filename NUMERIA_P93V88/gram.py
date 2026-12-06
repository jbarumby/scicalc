"""Quantitative Gram of V87 refined frequency moments, without building heads.

Compress the fine step-density integrals by an exact rational interpolation
formula. Only a small number of certified Bessel evaluations is needed.
"""
import argparse,csv,io,json
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import ball,trial_width
from NUMERIA_P93V87.enriched import _cholesky
from NUMERIA_P93V87.provenance import read_table,V86_CSV_SHA
from NUMERIA_P93V87.refine import _subcells,SUBDIVISIONS,DENSITY_SCALE
from NUMERIA_P93V87.localization import HEAVY,HEAVY_SUPPORTS
from NUMERIA_P93V87.phase import require,PI_LO
from NUMERIA_P93V86.directional import block_geometry
from NUMERIA_P93V92.exact_decimal import fraction_to_text

ROOT=Path(__file__).resolve().parents[1]
ARCH=ROOT/'NUMERIA_P93V87'
NODES=40
BITS=512
DEGREE=3
SCALE=1024

def ceil(x):return -(-x.numerator//x.denominator)

def moments(rows,mid,last):
    """Exact integrals d(t)(t-mid)^k dt on the fine grid."""
    center=mid*SCALE
    require(center.denominator==1,'integer center on fine grid')
    center=int(center)
    result=[]
    for k in range(last+1):
        numerator=sum(d*((i+1-center)**(k+1)-(i-center)**(k+1)) for i,d in rows)
        result.append(F(numerator,DENSITY_SCALE*(k+1)*SCALE**(k+1)))
    return result

def multiply_linear(coeff,root):
    out=[F(0)]*(len(coeff)+1)
    for i,c in enumerate(coeff):
        out[i]-=root*c;out[i+1]+=c
    return out

def interpolation_weights(nodes,ms,j):
    result=[]
    for i,x in enumerate(nodes):
        poly=[F(1)];den=F(1)
        for k,y in enumerate(nodes):
            if k!=i:poly=multiply_linear(poly,y);den*=x-y
        result.append(sum((v*ms[k+j] for k,v in enumerate(poly)),F(0))/den)
    # Exactness check, including signed odd moments.
    require(all(sum((w*x**k for w,x in zip(result,nodes,strict=True)),F(0))==ms[k+j]
                for k in range(len(nodes))),'moment interpolation exactness')
    return result

def interpolation_error(a,length,mass,j,n=NODES):
    # Real Hilbert-space interpolation remainder via scalar duality.
    # ||k_t^(n)|| <= sqrt(2a/pi)*a^n <= 2*a^n for a<2, pi>3.
    # Every factor |t-t_i| <= block length. Multiply by |t-mid|^j.
    return 2*mass*(length/2)**j*(a*length)**n/factorial(n)

def source():
    raw=read_table()
    table={int(l):int(d) for l,r,d in list(csv.reader(io.StringIO(raw.decode('ascii'))))[1:]}
    ref=json.loads((ARCH/'refine.json').read_text());width=trial_width()
    require(F(ref['width_exact'])==width and ref['grid_subdivisions_per_old_cell']==SUBDIVISIONS,'refined source')
    result=[]
    with ctx.workprec(192):
        for block,(l,r),record in zip(HEAVY,HEAVY_SUPPORTS,ref['blocks'],strict=True):
            require(record['block']==block and record['support_units_16']==[l,r],'block binding')
            rows=_subcells([(i,table[i]) for i in range(l,r)],SUBDIVISIONS)
            mid=F(l+r,32);length=F(r-l,16)
            ms=moments(rows,mid,NODES-1+DEGREE)
            require(ms[0]==F(record['fine_mass_upper_exact']) and all(ms[k]==F(record['centered_even_moments_exact'][str(k)]) for k in (6,8)),
                    'refined density moment replay')
            nodes=[-length/2+length*F(i,NODES-1) for i in range(NODES)]
            result.append({'block':block,'left':F(l,16),'right':F(r,16),'mid':mid,'mass':ms[0],
                           'nodes':[mid+x for x in nodes],'weights':[interpolation_weights(nodes,ms,j) for j in range(DEGREE+1)],
                           'errors':[interpolation_error(width,length,ms[0],j) for j in range(DEGREE+1)]})
    return width,result

def sample_kernel(a,t,u,p):
    x=ball(t-u);y=ball(t+u)
    first=a if x.is_zero() else (a*x).sin()/x
    return (first+(-1)**p*(a*y).sin()/y)/arb.pi()

def bound(x):return [dyadic(x.lower()),dyadic(x.upper())]
def matrix_bounds(m):return [[bound(m[i,j]) for j in range(m.ncols())] for i in range(m.nrows())]
def identity(n):
    m=arb_mat(n,n)
    for i in range(n):m[i,i]=1
    return m

def gram_floor(gram):
    lower,pivots=_cholesky(gram)
    inv=lower.solve(identity(gram.nrows()))
    frob=sum((abs(x).upper()**2 for x in inv.entries()),arb(0)).upper()
    floor=(1/frob).lower()
    require(floor>0,'positive Gram floor')
    return lower,floor,pivots

def raw_ordinary_bounds(src,loc):
    raw=read_table()
    groups=[]
    for l,r,d in (tuple(map(int,line)) for line in list(csv.reader(io.StringIO(raw.decode('ascii'))))[1:]):
        if not groups or l>groups[-1][-1][1]+32:groups.append([])
        groups[-1].append((l,r,d))
    ordinary=[g for i,g in enumerate(groups) if i not in HEAVY]
    factors=loc['ordinary_young_factors']
    require(len(ordinary)==len(factors) and len(groups)==loc['blocks'],'ordinary block factors')
    # Uncompressed head multiplier O=sum k_i E_i*E_i <=
    # max(k_i-1) sum (k_i/(k_i-1)) E_i*E_i in Loewner order.
    op=max(k-1 for k in factors)*max(F(v) for v in loc['ordinary_caps_exact'].values())
    result=[]
    lattice=2**80
    for s in src:
        for j in range(4):
            mass_abs=s['mass']*((s['right']-s['left'])/2)**j
            total=0
            for g,k in zip(ordinary,factors,strict=True):
                l,r=F(g[0][0],16),F(g[-1][1],16)
                gap=max(l-s['right'],s['left']-r)
                require(gap>0,'separated ordinary and refined supports')
                m=F(sum(v for _,_,v in g),16*DENSITY_SCALE)
                cap=mass_abs/PI_LO*(1/gap+1/(l+s['left']))
                total+=ceil(lattice*k*m*cap**2)
            result.append(F(total,lattice))
    return op,result

def run():
    width,src=source()
    loc=json.loads((ARCH/'localization.json').read_text())
    require(loc['table_sha256']==V86_CSV_SHA and F(loc['width_exact'])==width,'ordinary identity')
    op,ordinary=raw_ordinary_bounds(src,loc)
    nodes=[t for s in src for t in s['nodes']]
    errors=[e for s in src for e in s['errors']]
    size=len(errors);nn=len(nodes)
    require(size==12 and nn==3*NODES,'source rank')
    with ctx.workprec(BITS):
        a=ball(width);W=arb_mat(size,nn)
        for i,s in enumerate(src):
            for j,weights in enumerate(s['weights']):
                for k,v in enumerate(weights):W[4*i+j,i*NODES+k]=ball(v)
        # Fourier–Legendre coefficient samples with exact-point Bessel
        # enclosures and derivative <=1/2 for j_n (integral representation).
        samples=[arb_mat(nn,3675),arb_mat(nn,3675)]
        normalizers=[(-1)**(n//2)*(2*a*(2*n+1)/arb.pi()).sqrt() for n in range(7350)]
        for i,t in enumerate(nodes):
            x=a*ball(t)
            values=bessels_at_point(x.mid(),7349)
            err=arb(0,(x.rad()/2).upper())
            for p in (0,1):
                for j,n in enumerate(range(p,7350,2)):
                    samples[p][i,j]=normalizers[n]*(values[n]+err)
        parities=[]
        for p in (0,1):
            K=arb_mat(nn,nn)
            for i,t in enumerate(nodes):
                for j,u in enumerate(nodes[:i+1]):K[i,j]=K[j,i]=sample_kernel(a,t,u,p)
            approx_raw=W*K*W.transpose()
            norms=[approx_raw[i,i].sqrt().upper() for i in range(size)]
            # Error on any orthogonal compression is no larger than the
            # full Hilbert error, so raw and projected Grams use same debit.
            def corrected(m):
                g=arb_mat(size,size)
                for i in range(size):
                    for j in range(i+1):
                        debit=ball(errors[i])*norms[j]+ball(errors[j])*norms[i]+ball(errors[i]*errors[j])
                        value=m[i,j]+arb(0,debit.upper())
                        g[i,j]=g[j,i]=value
                return g
            raw=corrected(approx_raw)
            _,raw_floor,_=gram_floor(raw)
            projected=W*samples[p]
            sectors=[]
            for n in (600,3675):
                P=arb_mat(size,n,[projected[i,j] for i in range(size) for j in range(n)])
                G=corrected(approx_raw-P*P.transpose())
                L,floor,pivots=gram_floor(G)
                # Bound the ordinary weighted operator on Q_n w_i using
                # ||O^1/2 Q_n w|| <= ||O^1/2 w|| + sqrt(||O||)||P_n w||.
                # This is a conservative diagnostic, not the final head debit.
                norms_proj=[(sum((abs(P[i,j]).upper()**2 for j in range(n)),arb(0)).sqrt()+ball(errors[i])).upper()
                            for i in range(size)]
                qbounds=[(ball(v).sqrt()+ball(op).sqrt()*pr).upper() for v,pr in zip(ordinary,norms_proj,strict=True)]
                inv=L.solve(identity(size))
                # Orthonormal basis columns are QW L^-T.
                # Triangle inequality for each normalized direction.
                costs=[sum((abs(inv[i,j]).upper()*qbounds[j] for j in range(size)),arb(0)).upper() for i in range(size)]
                tr=sum((c*c for c in costs),arb(0)).upper()
                upper=min(ball(op).upper(),tr)
                sectors.append({'removed_legendre_modes':n,'gram_intervals':matrix_bounds(G),
                                'gram_floor_lower_dyadic':dyadic(floor),'cholesky_pivots_lower_dyadic':[dyadic(x) for x in pivots],
                                'projection_norm_upper_dyadic':[dyadic(v) for v in norms_proj],
                                'ordinary_debit_on_normalized_extra_space_upper_dyadic':dyadic(upper),
                                'ordinary_debit_raw_trace_upper_dyadic':dyadic(tr),
                                'ordinary_legendre_to_extra_cross_norm_upper_dyadic':dyadic((ball(op)*upper).sqrt().upper())})
            parities.append({'parity':p,'raw_gram_floor_lower_dyadic':dyadic(raw_floor),'projected':sectors})
    return {'schema':'NUMERIA.P93V88.REFINED_MOMENT_GRAM.1','width_exact':fraction_to_text(width),'table_sha256':V86_CSV_SHA,
            'blocks':list(HEAVY),'moment_degree':DEGREE,'nodes_per_block':NODES,'bits':BITS,
            'source_interpolation_errors_exact':[fraction_to_text(e) for e in errors],
            'ordinary_operator_norm_upper_exact':fraction_to_text(op),'ordinary_raw_direction_debits_upper_exact':[fraction_to_text(x) for x in ordinary],
            'parities':parities,'both_gram_spaces_certified':True,
            'ordinary_debit_full_head_certified':False,'finite_head_certified':False,'crossing_certified':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    result=run();a.out.write_text(json.dumps(result,indent=2)+'\n')
    for p in result['parities']:
        for s in p['projected']:
            def display(k):
                m,e=s[k];return float(F(int(m))*F(2)**e)
            print(json.dumps({'parity':p['parity'],'removed_legendre_modes':s['removed_legendre_modes'],
                              'gram_floor':display('gram_floor_lower_dyadic'),
                              'ordinary_debit_upper':display('ordinary_debit_on_normalized_extra_space_upper_dyadic'),
                              'ordinary_mixed_upper':display('ordinary_legendre_to_extra_cross_norm_upper_dyadic')}),flush=True)
