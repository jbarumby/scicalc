"""Exact inputs and directed Arb bounds for a V85-tail preflight at N=1050."""
import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import comb, factorial
import json
from pathlib import Path
from zipfile import ZipFile

from flint import acb, arb, ctx, fmpq

ROOT = Path(__file__).resolve().parents[1]
HERE = Path(__file__).resolve().parent
M, S, J = 15, 31, 75
N, T = 1050, 4500
# 75 sections of length 60, each provisionally covered by half-unit cells.
CELLS_PER_SECTION = 120
EDGES = (0, 500, 1000, 2000, 3000, 4000, 4250, T)
PRIME_TERMS = ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7), (8, 2),
               (9, 3), (11, 11), (13, 13), (16, 2), (17, 17), (19, 19))
B0 = F(4, 25)
BETA_SHA = '6b3d0923571b9fd66031ce918b121e1adbf7fa426d139fd3f5fad145f2cf3adf'
V85_SHA = '9ee25e9c153bb1376805c55ce6ab92e217ff6e6dd85dddadafb1cc439bd55410'
S30_SHA = 'f711e5799648df08143c8fec082c1b9d15e9617eb1ded76b34eaed86189822f2'
PREPARED_SHA = 'e7e9db934bb073dcc7d01019ff89bc967af7abb1ce0915a160306053ca9c5f8a'
NODES_SHA = '1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a'
GRAM_SHA = '04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a'


def need(ok, message):
    if not ok:
        raise ArithmeticError(message)


def digest(raw):
    return sha256(raw).hexdigest()


def read_pinned(path, pin):
    data = path.read_bytes()
    need(digest(data) == pin, f'SHA-256 mismatch for {path.name}')
    return json.loads(data)


def ball(value):
    v = F(value)
    return arb(fmpq(v.numerator, v.denominator))


def dyadic(value):
    need(value.is_exact() and value.is_finite(), 'finite exact endpoint')
    m, e = value.man_exp()
    return [str(m), int(e)]


def decimal(value, *, upper):
    m, e = dyadic(value)
    with localcontext() as context:
        context.prec = 5
        context.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        # Compute the exact decimal before rounding, including for negative values.
        if e < 0:
            context.prec = len(str(abs(int(m)))) + 1 + 3*(-e)//4
            exact = Decimal(int(m)*5**(-e)).scaleb(e)
        else:
            exact = Decimal(int(m)<<e)
        context.prec = 5
        return format(+exact, 'E')


def upper(value):
    value = value.upper()
    return {'dyadic': dyadic(value), 'decimal_up': decimal(value, upper=True)}


def lower(value):
    value = value.lower()
    return {'dyadic': dyadic(value), 'decimal_down': decimal(value, upper=False)}


def check_prepared(path, width):
    need(digest(path.read_bytes()) == PREPARED_SHA, 'V97 prepared transport SHA-256')
    with ZipFile(path) as archive:
        need(sorted(archive.namelist()) == ['nodes.json', 'refined-gram.json'], 'prepared membership')
        for name, pin in [('nodes.json',NODES_SHA),('refined-gram.json',GRAM_SHA)]:
            raw = archive.read(name)
            need(digest(raw) == pin and F(json.loads(raw)['width_exact']) == width, f'{name}: width/bytes')


def inputs(prepared):
    v85 = read_pinned(ROOT/'NUMERIA_P93V85'/'prime23.json', V85_SHA)
    s30 = read_pinned(ROOT/'NUMERIA_V186S30'/'RESULTS_V186S30.json', S30_SHA)
    b = read_pinned(HERE/'evidence'/'beta-v129.json', BETA_SHA)
    need(v85['regular_prime_powers'] == [q for q,_ in PRIME_TERMS], 'V85 prime support')
    need(s30['N'] == 1000 and s30['far_cut_retained'] == 3600, 'S30 domain')
    width = F(v85['width_exact'])
    check_prepared(prepared,width)
    need(arb(23).log() < 2*ball(width) < arb(25).log(), 'prime 23 is boundary only; 25 inactive')
    need([r['j'] for r in b['coefficients']] == list(range(7)), 'directional beta order')
    return width, [ball(F(r['beta_exact_fraction'])) for r in b['coefficients']]


def prime_data(max_order):
    """One list per prime power containing a_q (log(q))^k, k=0,... ."""
    out=[]
    for q,p in PRIME_TERMS:
        frequency=arb(q).log()
        coeff=[2*arb(p).log()/arb(q).sqrt()]
        for _ in range(max_order):
            coeff.append(coeff[-1]*frequency)
        out.append((frequency,coeff))
    return out


def arch(t):
    return acb(arb(1)/4,t/2).digamma().real - arb.pi().log() - 2


def midpoint_derivatives(center, terms):
    current=[arb(0) for _ in range(M+S)]
    for frequency, coeff in terms:
        phase=center*frequency
        c,s=phase.cos(),phase.sin()
        trig=(c,-s,-c,s)
        for j in range(M+S):
            current[j]+=coeff[j]*trig[j%4]
    return current


def scan_symbol(beta):
    terms=prime_data(M+S)
    masses=[sum((c[k] for _,c in terms),arb(0)).upper() for k in range(M+S+1)]
    inv_factorial=[1/arb(factorial(i)) for i in range(S)]
    delta=arb(0,arb((1,-2)))
    errors=[(masses[d+S] * arb((1,-2))**S/factorial(S)).upper() for d in range(M+1)]
    arch_left=arch(arb(0)).lower()
    max_abs=[arb(0) for _ in range(M+1)]
    band_abs=[arb(0) for _ in beta]
    band_def=[arb(0) for _ in beta]
    deficit=[]
    band=0
    for chunk in range(J):
        for i in range(chunk*CELLS_PER_SECTION,(chunk+1)*CELLS_PER_SECTION):
            l,r=F(i,2),F(i+1,2)
            if l==EDGES[band+1]:
                band+=1
            need(EDGES[band]<=l<r<=EDGES[band+1], 'symbol band cover')
            co=midpoint_derivatives(arb((2*i+1,-2)),terms)
            values=[]
            for d in range(M+1):
                val=co[d+S-1]*inv_factorial[-1]
                for k in range(S-2,-1,-1):
                    val=val*delta+co[d+k]*inv_factorial[k]
                val+=arb(0,errors[d])
                values.append(val)
                max_abs[d]=max(max_abs[d],val.abs_upper())
            a_end=arch(ball(r))
            a=arch_left.union(a_end.upper())
            prime_range=values[0].intersection((-masses[0]).union(masses[0]))
            regular=a-prime_range
            directional=regular-beta[band]
            loss=max(arb(0),-directional.lower())
            deficit.append(loss)
            band_abs[band]=max(band_abs[band],regular.abs_upper())
            band_def[band]=max(band_def[band],loss)
            arch_left=a_end.lower()
    need(len(deficit)==2*T and max(band_abs)<21, f'V85 cap 21 or frequency cover failed: {max(band_abs)}')
    return deficit, {'parameters':{'M_max_derivative':M,'S_taylor_remainder_order':S,'J_macro_sections':J,
            'cells_per_section':CELLS_PER_SECTION,'maximum_cell_radius':'1/4'},'derivatives':[
            {'order':d,'mass_majorant':upper(masses[d]),'signed_cell_cover_bound':upper(max_abs[d]),
             'local_taylor_remainder_upper':upper(errors[d])} for d in range(M+1)],
            'bands':[{'left':EDGES[i],'right':EDGES[i+1],'regular_abs_upper':upper(band_abs[i]),
                      'directional_negative_part_upper':upper(band_def[i])} for i in range(7)]}


def spherical(n,x):
    return (arb.pi()/(2*x)).sqrt()*x.bessel_j(arb(n)+arb(1)/2)


def envelope(width, end, p, cut=N):
    """V85 evanescent trace envelope, with a cylindrical Arb anchor."""
    n=2*cut+p
    a=ball(width)
    X=(a*end).upper()
    need(0<X<n,'band extends past first evanescent degree')
    turn=(2*n+3)/X
    q=(2/(turn+(turn**2-4).sqrt())).upper()
    slope=(n/X-q).lower()
    need(0<q<1 and slope>0,'backward Bessel ratio')
    with ctx.workprec(4608):
        # X stays a point. Retain the exact outward high-precision endpoint.
        anchor=spherical(n,X)
        need(anchor.is_finite() and anchor>0,'positive cylindrical Bessel anchor not enclosed')
        amplitude=anchor.abs_upper()
    z=q**4
    W=(2*n+1)/(1-z)+4*z/(1-z)**2
    factor=amplitude**2*W/(arb.pi()*slope)
    decay=2*slope*a
    return q,slope,amplitude,factor,decay


def low_absorption(width, deficits, end, p, cut=N):
    number_of_cells=int(2*end)
    need(F(number_of_cells,2)==end,'cut must coincide with a symbol cell boundary')
    q,s,amp,prefactor,decay=envelope(width,ball(end),p,cut)
    full=(-(-decay*ball(end)).expm1()*prefactor).upper()
    # Sum the exponential envelope from right to left on positive cells.
    step=decay/2
    ratio=(-step).exp()
    kernel=(-(-step).expm1())*prefactor
    accum=arb(0)
    for loss in reversed(deficits[:number_of_cells]):
        accum+=kernel*loss
        kernel*=ratio
    claim=min(21*full,accum.upper()) if max(deficits[:number_of_cells])<21 else accum.upper()
    return {'band':[0,str(end)],'parity':p,'first_degree':2*cut+p,'trace_upper':upper(full),'simple_V85_cap_times_trace':upper(21*full),
            'signed_frequency_weighted_loss_upper':upper(claim),'anchor_abs_upper':upper(amp),'ratio_upper':upper(q),
            'slope_lower':lower(s)} , claim


def binet(a, mass, beta):
    # V85 outer-frequency comparison, with the directional beta included once.
    stop, omega = 21_000_000,150_000_000
    kappa=arb(23).log()/arb(23).sqrt()
    eta=ball(F(8,15))
    def margin(t):
        t=arb(t)
        return (t/(2*arb.pi())).log()-2/t**2-1/(3*t)-mass-2-beta
    delta=2*a-arb(23).log()
    gamma=4*kappa*(1+eta)*delta
    epsilon=gamma*delta**2*omega**3/(9*arb.pi())
    need(delta>0 and margin(stop)>ball(F(1,200)) and margin(omega)-kappa*(1+1/eta)>ball(F(9,100)),
         'V85 outer Binet or edge hypothesis')
    need(arb(omega)/arb.pi()<48_000_000,'V85 evaluation norm')
    edge=(gamma*48_000_000+epsilon).upper()
    return {'regular_no_deficit_start':stop,'regular_margin_lower':lower(margin(stop)),
            'edge_cut':omega,'edge_margin_after_young_lower':lower(margin(omega)-kappa*(1+1/eta)),
            'unweighted_regular_deficit_cap_from_T_to_stop':upper(max(arb(0),-margin(T).lower())),
            'gamma_upper':upper(gamma),'epsilon_upper':upper(epsilon),'edge_norm_debit_if_unpaid':upper(edge),
            'far_diagonal_bridge_to_S30_certified':False},edge


def poles(width):
    a=ball(width)
    whole=(2*a.sinh()).sqrt()
    cut=2*N
    tail=(2*a).sqrt()*(a/2).exp()*(a/2)**cut/arb(factorial(cut))
    diagonal=(2*tail**2).upper()
    return {'normalization':'signed 2(-1)^p v_p v_p^*, v_p=P_p(exp(x/2))',
            'physical_cut_per_parity':N,'tail_vector_norm_upper':upper(tail),
            'odd_unpaid_negative_diagonal_upper':upper(diagonal),'even_full_pole_negative_diagonal_upper':upper(arb(0)),
            'physical_cross_norm_upper_before_head_congruence':upper(2*whole*tail),
            'link_to_V97_localized_pole_certified':False}, diagonal


def check_fourier(width):
    """Rational Taylor integration versus cylindrical Arb values, independent of the V85 energy recurrence."""
    trials=0
    for n in range(8):
        polynomial={n-2*j:F((-1)**j*comb(n,j)*comb(2*n-2*j,n),2**n) for j in range(n//2+1)}
        p=n%2
        for t in (F(1,8),F(1),F(3)):
            x=width*t
            integrated=F(0)
            for k in range(p,J,2):
                moment=sum((2*c/F(d+k+1) for d,c in polynomial.items() if (d+k)%2==0),F(0))
                integrated+=(-1)**((k-p)//2)*x**k*moment/factorial(k)
            rem=2*ball(abs(x)**J/factorial(J))
            check=ball(integrated)+arb(0,rem.upper())
            exact=(-1)**((n-p)//2)*2*spherical(n,ball(x))
            need(check.overlaps(exact),'Fourier–Legendre phase or normalization')
            trials+=1
    return trials


def legendre_blocks(width, deficits):
    end=F(2679,2)
    rows=[]
    for p in (0,1):
        _,first=low_absorption(width,deficits,end,p)
        for cut in (1058,1066,1082):
            _,rest=low_absorption(width,deficits,end,p,cut)
            # Weighted Cauchy–Schwarz across disjoint spaces of Legendre indices.
            near=(ball(F(33,32))*first).upper()
            far=(33*rest).upper()
            rows.append({'parity':p,'frequency_cut':str(end),'first_mode_interval':[N,cut],
                         'remaining_modes_start':cut,'near_loewner_coefficient':upper(near),
                         'far_loewner_coefficient':upper(far)})
    return rows


def certify(prepared,bits):
    need(bits>=256,'precision must resolve the historical rational width')
    with ctx.workprec(bits):
        width,beta=inputs(prepared)
        a=ball(width)
        deficits,symbol=scan_symbol(beta)
        prime_mass=sum((c[0] for _,c in prime_data(0)),arb(0))
        edge_data,edge=binet(a,prime_mass,max(x.upper() for x in beta))
        pole_data,odd=poles(width)
        rows=[]
        for end in (1200,1280,1300,1320,1330,1333,1335,1336,1337,1338,1339,F(2679,2),1340):
            for p in ((1,) if end==1340 else (0,1)):
                r,loss=low_absorption(width,deficits,end,p)
                budget=(ball(B0)-loss-edge-(odd if p else 0)).lower()
                r['remaining_allowance_lower_conditional_on_B_4_over_25']=lower(budget)
                r['low_band_and_unpaid_V85_pole_edge_fit']=bool(budget>0)
                r['uncancelled_deficit_cap_between_cut_and_T']=upper(max(deficits[int(2*end):]))
                rows.append(r)
        return {'schema':'NUMERIA.V186S31.V85_TAIL_PREFLIGHT.1','precision_bits':bits,'width_exact':str(width),
                'V85_sha256':V85_SHA,'S30_receipt_sha256':S30_SHA,'prepared_sha256':PREPARED_SHA,'beta_sha256':BETA_SHA,
                'reference_floor_exact':str(B0),'reference_floor_original_S27B_certificate_recovered':False,
                'binding_to_S28_Birman_Schwinger_operator_certified':False,'original_absorption_requirements_recovered':False,
                'original_S31_report_recovered':False,'normalization_control_cases':check_fourier(width),
                'symbol':symbol,'low_band':rows,'legendre_block_majorants':legendre_blocks(width,deficits),
                'pole':pole_data,'V85_edge_and_binet':edge_data,
                'external_residual_bound_for_current_cut_certified':False,'intermediate_head_1000_to_1050_certified':False,
                'N1050_complement_certified':False,'L2_certified':False,'L3_certified':False,'RH_certified':False}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepared',type=Path,required=True)
    parser.add_argument('--bits',type=int,default=384)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    args.out.write_text(json.dumps(certify(args.prepared,args.bits),sort_keys=True,indent=2)+'\n')
