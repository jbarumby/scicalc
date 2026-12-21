"""Modewise evanescent test of the physical compression Q_543."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx
from NUMERIA_V186S31.certify import N, ball, envelope, inputs, lower, spherical, upper

from .intermediate_tail import HYBRID_SHA256, HYBRID_SOURCE, arch, authenticate, pole_debit, replay_cap


J = 543
INDIVIDUAL = 16
OFFSETS = tuple(F(x) for x in ("1/64", "1/32", "1/16", "1/8", "1/4", "1/2", "3/4", "1"))
SPANS = (16, 24, 32, 40, 48, 64)


def individual_envelope(a, X, n):
    turn = arb(2*n + 3)/X
    ratio = (2/(turn+(turn**2-4).sqrt())).upper()
    slope = (n/X-ratio).lower()
    if not (0 < X < n and 0 < ratio < 1 and slope > 0):
        raise ArithmeticError("evanescent individual Bessel envelope")
    with ctx.workprec(4608):
        value = spherical(n, X)
        if not (value.is_finite() and value > 0):
            raise ArithmeticError("cylindrical anchor is not enclosed positively")
        amplitude = value.abs_upper()
    return (2*n+1)*amplitude**2/(arb.pi()*slope), 2*slope*a


def derivative_upper(s, r):
    B = ball(s)/2
    if not (B > 0 and r > s):
        raise ArithmeticError("positive differentiation band")
    return (ball(r)/2*(1/(2*B**2)+9/(8*arb(3).sqrt()*B**3))).upper()


def sector(width, cap, parity):
    a = ball(width)
    turning = F(2*J+parity)/width
    pole = pole_debit(width, J, parity)
    alpha_zero = arch(0).lower()
    best = None
    checked = 0
    rejected_plateau = 0
    for off in OFFSETS:
        r = F((64*(turning-off)).__floor__(),64)
        rb = ball(r)
        alpha_r = arch(r).lower()
        plateau = alpha_r-ball(cap)
        if not plateau > 0:
            rejected_plateau += 1
            continue
        X = (a*rb).upper()
        pieces = [individual_envelope(a, X, 2*(J+k)+parity) for k in range(INDIVIDUAL)]
        _, _, _, mass, rate = envelope(width, rb, parity, cut=J+INDIVIDUAL)
        pieces.append((mass, rate))
        for span in SPANS:
            s = r-span
            sb = ball(s)
            deriv = derivative_upper(s, r)
            loss = arb(0)
            for mass, rate in pieces:
                e = (-rate*span).exp()
                low = (alpha_r-alpha_zero)*e*-(-rate*sb).expm1()
                high = deriv/rate*(1-(1+rate*span)*e)
                if not (low >= 0 and high >= 0):
                    raise ArithmeticError("nonnegative weighted tail majorant")
                loss += mass*(low+high)
            loss = loss.upper()
            floor = (plateau-loss-pole).lower()
            checked += 1
            if best is None or floor > best[0]:
                best = (floor, r, s, plateau, deriv, loss)
    if best is None:
        raise ArithmeticError("no candidate had a positive scalar reserve")
    floor, r, s, plateau, deriv, loss = best
    return {
        "parity": ("even", "odd")[parity],
        "r_exact": str(r),
        "s_exact": str(s),
        "degree_of_first_individual_anchor": 2*J+parity,
        "degree_of_first_grouped_anchor": 2*(J+INDIVIDUAL)+parity,
        "plateau_minus_spatial_cap_lower": lower(plateau),
        "arch_derivative_on_upper_band_upper": upper(deriv),
        "total_arch_frequency_debit_upper": upper(loss),
        "negative_pole_debit_upper": upper(pole),
        "physical_compression_floor_lower": lower(floor),
        "compression_certified": bool(floor > 0),
        "nontrivial_rational_pairs_checked": checked,
        "frequency_cuts_skipped_without_positive_plateau": rejected_plateau,
    }


def certify(root, bits):
    if bits < 384 or N != 1050:
        raise ValueError("S37 width requires at least 384 bits and the retained N=1050")
    authenticate(root)
    raw = (root/HYBRID_SOURCE).read_bytes()
    if sha256(raw).hexdigest() != HYBRID_SHA256:
        raise ArithmeticError("S37 hybrid SHA-256")
    source = json.loads(raw)
    with ctx.workprec(bits):
        width, _ = inputs(root/"NUMERIA_V186S32/sources/v97-prepared.zip")
        if width != F(source["width_exact"]) or source["cut_per_parity"] != N:
            raise ArithmeticError("S37 width or historical cut mismatch")
        cap, replay = replay_cap(width, source["spatial_schur"])
        rows = [sector(width, cap, p) for p in (0, 1)]
    return {
        "schema": "NUMERIA.V186S44.TIGHT_TAIL.1",
        "historical_cut_N_per_parity": N,
        "compression_cut_J": J,
        "width_exact": str(width),
        "precision_bits": bits,
        "individual_anchors_per_parity": INDIVIDUAL,
        "rational_offsets": [str(off) for off in OFFSETS],
        "band_widths": list(SPANS),
        "spatial_replay": replay,
        "parities": rows,
        "compression_certified_in_both_parities": all(row["compression_certified"] for row in rows),
        "head_tail_coupling_certified": False,
        "full_N1050_schur_certified": False,
        "L2_certified": False,
        "L3_certified": False,
        "RH_certified": False,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--s37", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--bits", type=int, default=384)
    args = cli.parse_args()
    report = certify(args.s37, args.bits)
    args.out.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
