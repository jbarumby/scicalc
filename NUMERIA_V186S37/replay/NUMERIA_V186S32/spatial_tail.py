"""Directed weighted Schur bound for translations and the physical Weil tail."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx

from NUMERIA_V186S31.certify import (
    N, PRIME_TERMS, ball, check_fourier, envelope, inputs, lower, need, poles, upper,
)

WEIGHT_SCALE = 2**40
COEFFICIENT_SCALE = 2**48


def lattice_translations(width, cells, terms=PRIME_TERMS):
    """Enclose every translated cell using Arb only for the shifts."""
    a = ball(width)
    records = []
    for q, p in terms:
        coefficient = arb(p).log()/arb(q).sqrt()
        upper_integer = int((coefficient * COEFFICIENT_SCALE).upper().ceil().unique_fmpz())
        for direction in (-1, 1):
            displacement = direction * arb(q).log() * cells/(2*a)
            offset = int(displacement.lower().floor().unique_fmpz())
            need(arb(offset)<displacement and displacement<arb(offset+1), 'ambiguous translated cell')
            records.append({'q':q,'p':p,'sign':direction,'offset':offset,'coefficient_upper_integer':upper_integer})
    return records


def row_sums(weights, translations):
    n = len(weights)
    need(all(type(w) is int and w>0 for w in weights),'strictly positive integer weights')
    totals = [0]*n
    for record in translations:
        d, c = record['offset'], record['coefficient_upper_integer']
        for i in range(max(0,-d-1),min(n,n-d)):
            j=i+d
            left=weights[j] if 0<=j<n else 0
            right=weights[j+1] if 0<=j+1<n else 0
            totals[i]+=c*max(left,right)
    return totals


def propose(cells, translations, iterations):
    weights=[WEIGHT_SCALE]*cells
    for _ in range(iterations):
        values=[r+COEFFICIENT_SCALE*w for r,w in zip(row_sums(weights,translations),weights,strict=True)]
        normalization=max(values)
        weights=[max(1,(v*WEIGHT_SCALE+normalization//2)//normalization) for v in values]
    return weights


def translation_bound(width, cells=256, iterations=96, terms=PRIME_TERMS):
    need(type(cells) is int and cells>=2 and type(iterations) is int and iterations>=0,'weight parameters')
    shifts=lattice_translations(width,cells,terms)
    w=propose(cells,shifts,iterations)
    totals=row_sums(w,shifts)
    rows=[F(s,COEFFICIENT_SCALE*v) for s,v in zip(totals,w,strict=True)]
    exact=max(rows)
    return exact, {'cells':cells,'iterations':iterations,'coefficient_lattice':COEFFICIENT_SCALE,
                   'weights':w,'row_sums':totals,'translated_cell_offsets':shifts,
                   'cap_exact':str(exact),'plain_cap_exact':str(F(max(row_sums([1]*cells,shifts)),COEFFICIENT_SCALE)),
                   'worst_row_zero_based':rows.index(exact)}


def arch_binet(t):
    t=ball(t)
    return (t/(2*arb.pi())).log()-2/t**2-1/(3*t)


def tail_bounds(width, cap):
    a=ball(width)
    eta=ball(F(8,15))
    omega=150_000_000
    kappa=arb(23).log()/arb(23).sqrt()
    delta=2*a-arb(23).log()
    need(delta>0 and 2*a<arb(25).log(),'23 is the unique active boundary term')
    gamma=4*kappa*(1+eta)*delta
    epsilon=gamma*delta**2*omega**3/(9*arb.pi())
    need(arb(omega)/arb.pi()<48_000_000,'edge evaluation norm')
    edge=(gamma*48_000_000+epsilon).upper()
    high_arch=(arch_binet(omega)-kappa*(1+1/eta)).lower()
    need(high_arch>arch_binet(4500),'edge high frequency debit preserves the 4500 floor')
    alpha_zero=((arb(1)/4).digamma()-arb.pi().log()).lower()
    pole_data, odd_diagonal=poles(width)
    out=[]
    for end in (1200,1250,1280,1300,1310,1320,1325,1330,1333):
        alpha=(arch_binet(end)).lower()
        need(alpha_zero<alpha<=high_arch,'uniform spectral floor after Young at Omega')
        for parity in (0,1):
            _,_,_,prefactor,rate=envelope(width,ball(end),parity)
            concentration=(-(-rate*end).expm1()*prefactor).upper()
            penalty=odd_diagonal if parity else arb(0)
            low_loss=((alpha-alpha_zero)*concentration).upper()
            margin=(alpha-ball(cap)-edge-penalty-low_loss).lower()
            out.append({'parity':parity,'frequency_cut':end,'trace_concentration_upper':upper(concentration),
                        'low_arch_loss_upper':upper(low_loss),'tail_floor_lower':lower(margin),
                        'positive_compression':bool(margin>0)})
    return {'parities_by_frequency_cut':out,'arch_zero_lower':lower(alpha_zero),
            'cap_subtracted_at_each_frequency_via_parseval':True,
            'floor_above_4500_after_shift_and_high_edge_lower':lower(arch_binet(4500)-ball(cap)),
            'floor_above_Omega_after_shift_and_high_edge_lower':lower(high_arch-ball(cap)),
            'Omega':omega,'edge_once_scalar_equivalent_upper':upper(edge),'pole':pole_data,
            'scope':'physical Weil form on the Legendre orthogonal tail; not the bounded S30 minorant'}


def coercive_split(width):
    """Alternative physical B and compact negative factor for Birman–Schwinger."""
    cap,witness=translation_bound(width,cells=512,terms=PRIME_TERMS+((23,23),))
    beta=F(5)-cap
    need(beta>F(4,25) and arch_binet(1000)>5,'coercivity of the clipped physical operator')
    a_zero=((arb(1)/4).digamma()-arb.pi().log()).lower()
    _,odd=poles(width)
    moments=[]
    for parity in (0,1):
        _,_,_,prefactor,rate=envelope(width,arb(1000),parity)
        concentration=(-(-rate*1000).expm1()*prefactor).upper()
        negative=(5-a_zero)*concentration+(odd if parity else 0)
        moments.append({'parity':parity,'Q1050_concentration_upper':upper(concentration),
                        'negative_factor_tail_squared_upper':upper(negative),
                        'Birman_Schwinger_tail_factor_norm_upper':upper((negative/ball(beta)).sqrt())})
    return {'clip_exact':'5','clipped_negative_frequency_support_upper':1000,
            'translations_include_prime_23_once':True,'translation_certificate':witness,
            'B_coercivity_exact':str(beta),'B_coercivity_lower':lower(ball(beta)),
            'B_4_over_25_independent_for_new_operator':True,
            'historical_S27B_B_recovered':False,'historical_S28_channels_recovered':False,
            'tail_contribution':moments,'head_weighted_inverse_certified':False}


def certify(prepared, bits=384):
    need(bits>=256,'precision must bind the historical width')
    with ctx.workprec(bits):
        width,_=inputs(prepared)
        cap,witness=translation_bound(width)
        need(cap<F(24,5),'weighted spatial translation witness did not close')
        result=tail_bounds(width,cap)
        selected=[x for x in result['parities_by_frequency_cut'] if x['frequency_cut']==1325]
        need(len(selected)==2 and all(x['positive_compression'] for x in selected),'direct physical tail did not close')
        return {'schema':'NUMERIA.V186S32.SPATIAL_WEIL_TAIL.1','precision_bits':bits,'width_exact':str(width),
                'legendre_cut_per_parity':N,'normalization_controls':check_fourier(width),
                'translation_certificate':witness,'upper_4500_and_infinite_tail':result,
                'independent_coercive_Birman_Schwinger_split':coercive_split(width),
                'physical_Q1050_diagonal_tail_positive':True,'enriched_tail_subspace_positive':True,
                'full_infinite_schur_certified':False,'historical_operator_L2_link_certified':False,
                'N1050_full_operator_certified':False,'L2_certified':False,'L3_certified':False,'RH_certified':False}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepared',required=True,type=Path)
    parser.add_argument('--bits',type=int,default=384)
    parser.add_argument('--out',required=True,type=Path)
    args=parser.parse_args()
    args.out.write_text(json.dumps(certify(args.prepared,args.bits),indent=2,sort_keys=True)+'\n')
