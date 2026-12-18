"""Physical Weil tail via a parity-resolved Fourier kernel and spatial Schur."""
import argparse
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path

from flint import arb, ctx

from NUMERIA_V186S31.certify import (
    N,
    PRIME_TERMS,
    ball,
    check_fourier,
    envelope,
    inputs,
    lower,
    need,
    poles,
    upper,
)
from NUMERIA_V186S32.spatial_tail import (
    COEFFICIENT_SCALE,
    WEIGHT_SCALE,
    arch_binet,
    translation_bound,
)


def threshold_data(width, cells):
    """Compute exact shift offsets and a directed order of fractional jumps."""
    records = []
    a = ball(width)
    for q, p in PRIME_TERMS + ((23, 23),):
        kappa_scaled = COEFFICIENT_SCALE * arb(p).log() / arb(q).sqrt()
        coefficient = int(kappa_scaled.upper().ceil().unique_fmpz())
        need(coefficient > 0 and arb(coefficient) >= kappa_scaled, "coefficient")
        for sign in (-1, 1):
            shift = sign * cells * arb(q).log() / (2 * a)
            offset = int(shift.lower().floor().unique_fmpz())
            threshold = offset + 1 - shift
            need(0 < threshold < 1, "shift must have a unique integer cell offset")
            records.append({
                "q": q, "p": p, "sign": sign, "offset": offset,
                "coefficient": coefficient, "threshold": threshold,
            })
    records.sort(key=lambda x: x["threshold"].mid())
    need(all(a["threshold"] < b["threshold"] for a, b in zip(records, records[1:])),
         "ambiguous threshold ordering")
    return records


def shared_threshold_rows(weights, records):
    """Majorize the entire weighted shift sum at each common threshold."""
    size = len(weights)
    offsets = [r["offset"] for r in records]
    coefficients = [r["coefficient"] for r in records]
    padding = max(abs(x) for x in offsets) + 1
    padded = [0] * padding + list(weights) + [0] * padding
    rows = []
    for i in range(padding, padding + size):
        targets = [i + d for d in offsets]
        total = sum(c * padded[j] for c, j in zip(coefficients, targets, strict=True))
        maximum = total
        for c, j in zip(coefficients, targets, strict=True):
            total += c * (padded[j + 1] - padded[j])
            maximum = max(total, maximum)
        rows.append(maximum)
    return rows


def shift_cap(width, cells):
    records = threshold_data(width, cells)
    _, proposal = translation_bound(width, cells=cells, terms=PRIME_TERMS+((23,23),))
    weights = proposal["weights"]
    need(len(weights) == cells and all(type(w) is int and w > 0 for w in weights),
         "invalid replay weights")
    rows = shared_threshold_rows(weights, records)
    ratios = [F(s, COEFFICIENT_SCALE * w) for s, w in zip(rows, weights, strict=True)]
    cap = max(ratios)
    need(cap <= F(proposal["cap_exact"]), "shared ordering cannot worsen separate maxima")

    # Encode exact weights without requiring a stored double-precision proposal.
    encoded = [{
        **{key: value for key, value in r.items() if key != "threshold"},
        "threshold_lower": lower(r["threshold"]),
        "threshold_upper": upper(r["threshold"]),
    } for r in records]
    return cap, {
        "cells": cells, "coefficient_lattice": COEFFICIENT_SCALE,
        "proposal_weight_scale": WEIGHT_SCALE,
        "separate_maxima_cap_exact": proposal["cap_exact"], "common_threshold_cap_exact": str(cap),
        "ordinary_plus_boundary_prime_powers": [q for q, _ in PRIME_TERMS] + [23],
        "active_boundary_prime_23_included_in_spatial_cap": True,
        "boundary_young_charge": None,
        "thresholds": encoded, "weights": weights, "maximum_rows": rows,
    }


def gram_kernel(width, t, s, parity):
    a = ball(width)
    x, y = a * (ball(t) - ball(s)), a * (ball(t) + ball(s))
    return a / arb.pi() * (x.sinc() + (-1)**parity * y.sinc())


def trig_polynomial(frequency, parity, terms=40):
    return [(k, (-1)**((k-parity)//2) * frequency**k / factorial(k))
            for k in range(parity, terms, 2)]


def kernel_controls(width):
    checks = 0
    a = ball(width)
    for t, s in ((F(0), F(0)), (F(0), F(7,3)), (F(11,5), F(11,5)), (F(7,8), F(11,4))):
        x, y = width*t, width*s
        for p in (0, 1):
            c, d = trig_polynomial(x, p), trig_polynomial(y, p)
            exact = sum(2*u*v/F(i+j+1) for i,u in c for j,v in d)
            eps_t, eps_s = abs(x)**40/factorial(40), abs(y)**40/factorial(40)
            error = ball(2*(eps_t+eps_s+eps_t*eps_s))*a/arb.pi()
            integral = a * ball(exact) / arb.pi() + arb(0, error.upper())
            analytic = gram_kernel(width, t, s, p)
            need(analytic.overlaps(integral), "parity kernel/formal integral mismatch")
            need(all((i+j) % 2 == 1 for i,_ in c for j,_ in trig_polynomial(y,1-p)),
                 "different parity must have vanishing spatial Gram")
            checks += 1
    return checks


def directed_margin(width, spatial_cap, parity, end, start, odd_pole):
    alpha_r = arch_binet(end).lower()
    alpha_zero = ((arb(1)/4).digamma() - arb.pi().log()).lower()
    _, _, _, mass, rate = envelope(width, ball(end), parity)
    half_width = arb(end - start)
    tail_exp = (-rate*half_width).exp()
    start_arb = arb(start)
    derivative_upper = 1/start_arb + 4/start_arb**3 + 1/(3*start_arb**2)
    # For t in [0,start], integrate a constant majorant against the exponential.
    low = (alpha_r-alpha_zero) * mass * tail_exp * (-(-rate*start).expm1())
    # For t in [start,end], integrate the mean-value theorem bound times the exponential.
    high = mass * derivative_upper / rate * (1-(1+rate*half_width)*tail_exp)
    need(low>=0 and high>=0, "archimedean loss majorant")
    pole = odd_pole if parity else arb(0)
    floor = (alpha_r-ball(spatial_cap)-(low+high).upper()-pole).lower()
    need(floor>0, 'positive tail margin')
    return {
        "parity": ("even", "odd")[parity],
        "r": end, "s": start,
        "weighted_deficit_trace_upper": upper(low+high),
        "lower_band_deficit_upper": upper(low),
        "upper_band_deficit_upper": upper(high),
        "pole_debit_upper": upper(pole),
        "compression_floor_lower": lower(floor),
    }


def certify(prepared, cells, precision):
    need(N==1050 and precision>=320, "fixed cut and directed precision")
    with ctx.workprec(precision):
        width,_ = inputs(prepared)
        cap, spatial = shift_cap(width, cells)
        _, pole = poles(width)
        margins = [directed_margin(width, cap, p, r, 1300, pole)
                   for r in (1325, 1330, 1334, 1336, 1338, 1339) for p in (0, 1)]
        return {
            "schema":"NUMERIA.S32_REPLAY.HYBRID.1",
            "width_exact":str(width), "cut_per_parity":N, "precision_bits":precision,
            "parity_kernel_checks_against_direct_rational_integration":kernel_controls(width),
            "fourier_legendre_phase_controls":check_fourier(width),
            "spatial_schur":spatial, "positive_compression_candidates":margins,
            "selected_frequency_cut":1338,
            "scope":"analytic physical Weil compression on the infinite Q1050; S36 files are not required",
            "S36_source_authenticated":False,
            "cross_block_certified":False, "full_infinite_schur_certified":False,
            "L2_certified":False, "L3_certified":False, "RH_certified":False,
        }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepared", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cells", type=int, default=4096)
    p.add_argument("--bits", type=int, default=384)
    args = p.parse_args()
    result = certify(args.prepared, args.cells, args.bits)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n", encoding="utf-8")
