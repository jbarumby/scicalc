"""Replay the S37 shift cap and certify physical intermediate tail compressions."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from flint import acb, arb, ctx
from AUDIT_REPLAY_FULL.hybrid_tail import shared_threshold_rows, threshold_data
from NUMERIA_V186S31.certify import N, PRIME_TERMS, ball, envelope, inputs, lower, upper
from NUMERIA_V186S32.spatial_tail import COEFFICIENT_SCALE, arch_binet


MANIFEST_SHA256 = "90da7973246c814551be165d4f78f93a89e64141fb82dccb24e97fec09f255e7"
HYBRID_SOURCE = "AUDIT_REPLAY_FULL/results/HYBRID.json"
HYBRID_SHA256 = "1b65691a8fef56aa2546206007d5065971dc2bf14f1d7af8bfca1e1c3c3639a0"
CUTS = (1050, 900, 800, 700, 650, 625, 600, 575, 560, 550, 546, 545, 544, 543, 542)
OFFSETS = tuple(F(i, 8) for i in range(1, 49)) + (F(8), F(12), F(16), F(24), F(32))
BAND_WIDTHS = (16, 32, 48, 64, 80)


def authenticate(root):
    manifest = (root/"SHA256SUMS").read_bytes()
    if sha256(manifest).hexdigest() != MANIFEST_SHA256:
        raise ArithmeticError("S37 manifest not authenticated")
    for line in manifest.decode().splitlines():
        pin, name = line.split("  ", 1)
        if sha256((root/name).read_bytes()).hexdigest() != pin:
            raise ArithmeticError(f"changed S37 member {name}")


def endpoint(record):
    m, e = record["dyadic"]
    return arb((int(m), int(e)))


def replay_cap(width, source):
    """Recheck a fixed weight witness by exact row maxima, with no new proposal."""
    weights = source["weights"]
    cells = source["cells"]
    powers = [q for q, _ in PRIME_TERMS] + [23]
    if not (cells == 4096 and len(weights) == cells
            and all(type(w) is int and w > 0 for w in weights)
            and source["ordinary_plus_boundary_prime_powers"] == powers
            and source["coefficient_lattice"] == COEFFICIENT_SCALE
            and source["active_boundary_prime_23_included_in_spatial_cap"]
            and source["boundary_young_charge"] is None):
        raise ArithmeticError("incompatible S37 spatial weight witness")
    records = threshold_data(width, cells)
    for r, old in zip(records, source["thresholds"], strict=True):
        keys = ("q", "p", "sign", "offset", "coefficient")
        if any(r[k] != old[k] for k in keys):
            raise ArithmeticError("S37 shift metadata mismatch")
        low, high = endpoint(old["threshold_lower"]), endpoint(old["threshold_upper"])
        if not low <= r["threshold"].lower() <= r["threshold"].upper() <= high:
            raise ArithmeticError("recomputed thresholds leave their authenticated enclosures")
    rows = shared_threshold_rows(weights, records)
    if rows != source["maximum_rows"]:
        raise ArithmeticError("S37 exact row maxima mismatch")
    cap = max(F(row, COEFFICIENT_SCALE*w) for row, w in zip(rows, weights, strict=True))
    if cap != F(source["common_threshold_cap_exact"]):
        raise ArithmeticError("S37 spatial cap changed")
    return cap, {
        "spatial_cap_exact": str(cap),
        "cells_verified": cells,
        "shift_thresholds_verified": len(records),
        "prime_powers": powers,
        "stored_positive_weights_replayed": True,
        "boundary_23_charged_in_spatial_cap": True,
    }


def arch(t):
    return acb(arb(1)/4, ball(t)/2).digamma().real - arb.pi().log()


def pole_debit(width, cut, parity):
    if parity == 0:
        return arb(0)
    a = ball(width)
    return (4*a*a.exp()*(a/2)**(4*cut)/arb(factorial(2*cut))**2).upper()


def margin(r, s, cap, alpha_r, alpha_zero, binet_r, mass, rate, pole):
    span = ball(r-s)
    tail = (-rate*span).exp()
    sb = ball(s)
    derivative = 1/sb + 4/sb**3 + 1/(3*sb**2)
    # Use the exact endpoint of alpha(r); pay any gap above the Binet envelope.
    gap = max(arb(0), (alpha_r-binet_r).upper())
    low = (alpha_r-alpha_zero)*mass*tail*-(-rate*sb).expm1()
    high_gap = mass*gap*-(-rate*span).expm1()
    high_slope = mass*derivative/rate*(1-(1+rate*span)*tail)
    if not (0 <= low and 0 <= high_gap and 0 <= high_slope):
        raise ArithmeticError("nonnegative integrated majorants required")
    loss = (low+high_gap+high_slope).upper()
    floor = (alpha_r-ball(cap)-loss-pole).lower()
    return floor, (alpha_r, gap, low, high_gap, high_slope, loss, pole)


def search(width, cut, parity, cap, alpha_zero):
    pole = pole_debit(width, cut, parity)
    turning = F(2*cut+parity)/width
    best = None
    checked = 0
    for off in OFFSETS:
        r = F((8*(turning-off)).__floor__(), 8)
        rb = ball(r)
        if not ball(width)*rb < 2*cut+parity:
            raise ArithmeticError("outside the evanescent band")
        _, _, _, mass, rate = envelope(width, rb, parity, cut=cut)
        alpha_r = arch(r).lower()
        binet_r = arch_binet(r).lower()
        for span in BAND_WIDTHS:
            s = r-span
            floor, debits = margin(r, s, cap, alpha_r, alpha_zero, binet_r, mass, rate, pole)
            checked += 1
            if best is None or floor > best[0]:
                best = (floor, r, s, debits)
    if best is None:
        raise ArithmeticError("missing rational candidate grid")
    upper_from_scalar_cap = (arch(turning)-ball(cap)).upper()
    floor, r, s, (alpha_r, gap, low, high_gap, high_slope, loss, pole) = best
    return {
        "parity": ("even", "odd")[parity],
        "legendre_cut_per_parity": cut,
        "first_degree": 2*cut + parity,
        "r_exact": str(r),
        "s_exact": str(s),
        "alpha_at_r_lower": lower(alpha_r),
        "excess_over_Binet_at_r_upper": upper(gap),
        "low_frequency_debit_upper": upper(low),
        "upper_band_constant_debit_upper": upper(high_gap),
        "upper_band_slope_debit_upper": upper(high_slope),
        "total_arch_frequency_debit_upper": upper(loss),
        "negative_pole_debit_upper": upper(pole),
        "physical_compression_floor_lower": lower(floor),
        "compression_certified": bool(floor > 0),
        "plateau_minus_spatial_cap_upper_at_turning": upper(upper_from_scalar_cap),
        "scalar_cap_route_cannot_give_a_positive_margin": bool(upper_from_scalar_cap <= 0),
        "rational_candidates_checked": checked,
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
        alpha_zero = arch(0).lower()
        rows = [search(width, cut, p, cap, alpha_zero) for cut in CUTS for p in (0, 1)]
    simultaneous = [cut for cut in CUTS if all(
        row["compression_certified"]
        for row in rows if row["legendre_cut_per_parity"] == cut
    )]
    return {
        "schema": "NUMERIA.V186S44.INTERMEDIATE_TAIL.1",
        "historical_cut_N_per_parity": N,
        "scope": "Coercividade das compressões físicas Q_J por paridade na mesma janela.",
        "width_exact": str(width),
        "precision_bits": bits,
        "spatial_replay": replay,
        "hybrid_source_sha256": HYBRID_SHA256,
        "rational_offsets": [str(x) for x in OFFSETS],
        "subband_widths": BAND_WIDTHS,
        "smallest_simultaneously_certified_J_on_grid": min(simultaneous),
        "compression_certificates": rows,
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
    result = certify(args.s37, args.bits)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
