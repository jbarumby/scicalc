"""Replay the improved prime-19 Schur budget without computing matrix entries."""

import argparse
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path

from flint import ctx

from NUMERIA_P93V46_BANDS.bands import up
from NUMERIA_P93V81.coupling import CUT, EDGES, SMALL_WEIGHT, _upper_sqrt, coupling
from NUMERIA_P93V81.source import require

from .bessel_tail import band_concentrations_upper
from .localization import run as localization_replay
from .symbol_bounds import CELLS_PER_UNIT, verify_symbol_caps


def _dyadic_fraction(point):
    mantissa, exponent = point.man_exp()
    # Some early bands are smaller than any useful Schur debit. Round
    # those bounds upward to keep the serialized rationals compact.
    return max(F(2)**-4096, F(int(mantissa)) * F(2)**int(exponent))


def _sector(old, caps, bessel_caps, parity, c):
    rows = old["bands"]
    previous = [F(row["concentration_upper_exact"]) for row in rows]
    concentrations = [min(archived, bessel) for archived, bessel in zip(previous, bessel_caps, strict=True)]
    require(0 < concentrations[-1] < previous[-1], "strict dominant-band improvement")
    old_floor = F(old["tail_floor_lower_exact"])
    new_loss = up(sum(cap * mass for cap, mass in zip(caps, concentrations, strict=True)))
    floor = 2 - c - new_loss - F(old["tail_extra_loss_upper_exact"])
    require(floor > old_floor > 0, "tail floor must improve")
    bands = []
    for row, cap, mass in zip(rows, caps, concentrations, strict=True):
        coefficient = up(cap**2 * mass / (F(row["young_weight_exact"]) * floor))
        previous_coefficient = F(row["schur_gram_coefficient_upper_exact"])
        require(0 < coefficient <= previous_coefficient, "bandwise Loewner comparison")
        bands.append({
            "left": row["left"], "right": row["right"], "symbol_cap_exact": str(cap),
            "concentration_upper_exact": str(mass), "weight_exact": row["young_weight_exact"],
            "new_gram_coefficient_upper_exact": str(coefficient),
            "old_gram_coefficient_upper_exact": str(previous_coefficient),
        })
    pole = old["pole_schur_debit"]
    pole_factor = F(pole["numerator"], factorial(pole["factorial_argument"])**2)
    new_pole_scale = SMALL_WEIGHT * floor
    require(new_pole_scale > F(pole["denominator_scale_exact"]), "pole debit must decrease")
    endpoint_norm = old["edge_norm_squared_upper"]
    gamma = F(old["edge_gamma_upper_exact"])
    edge = up(gamma**2 * endpoint_norm / new_pole_scale)
    require(0 < edge < F(old["edge_cross_coefficient_upper_exact"]), "edge debit must decrease")
    certified_cross_norm = up(max(F(row["new_gram_coefficient_upper_exact"]) for row in bands)
                              + pole_factor / new_pole_scale + edge * endpoint_norm)
    # Scaling the V81 integer-square-root routine by 2^64 before using it
    # gives 144 absolute fractional bits for this smaller norm.
    scale = 2**64
    elimination = _upper_sqrt(certified_cross_norm * scale**2 / floor) / scale
    require(elimination < F(old["elimination_norm_upper_exact"]), "elimination improved")
    return {
        "parity": parity,
        "bands": bands,
        "new_low_tail_loss_upper_exact": str(new_loss),
        "tail_floor_lower_exact": str(floor),
        "pole_denominator_scale_exact": str(new_pole_scale),
        "edge_cross_coefficient_upper_exact": str(edge),
        "cross_norm_squared_over_floor_upper_exact": str(certified_cross_norm),
        "elimination_norm_upper_exact": str(elimination),
        "bridge_factor_lower_exact": str(1 / (1 + elimination)**2),
        "dominant_gram_improvement_factor_lower_exact": str(
            F(bands[-1]["old_gram_coefficient_upper_exact"])
            / F(bands[-1]["new_gram_coefficient_upper_exact"])),
    }


def replay():
    old = coupling(F(71, 40))
    width = F(old["width_exact"])
    localization = localization_replay()
    c = F(localization["joint_assembly_cap_exact"])
    changed_blocks = localization["joint"]["changed_block_factors"]
    require(F(localization["width_exact"]) == width and F(localization["joint"]["c_exact"]) < c < F(71, 40)
            and changed_blocks and all(1 < new <= previous for _, previous, new in changed_blocks),
            "joint localization must lower the head Gram debit and the tail cap")
    caps = verify_symbol_caps()
    with ctx.workprec(256):
        parity_bounds = [tuple(_dyadic_fraction(x) for x in band_concentrations_upper(width, CUT, left, right))
                         for left, right in zip(EDGES[:-1], EDGES[1:], strict=True)]
    return {
        "schema": "NUMERIA.P93V85.PRIME19_SCHUR.1",
        "width_exact": str(width), "cut_per_parity": CUT, "localization_c_exact": str(c),
        "young_factors_changed_per_block": changed_blocks,
        "symbol_cover_cells_per_unit": CELLS_PER_UNIT, "symbol_cover_cell_count": EDGES[-1] * CELLS_PER_UNIT,
        "old_elimination_norm_upper_exact": old["elimination_norm_upper_exact"],
        "old_tail_floor_lower_exact": old["tail_floor_lower_exact"],
        "states": [_sector(old, caps, bounds, parity, c)
                   for parity, bounds in enumerate(zip(*parity_bounds, strict=True))],
        "loewner_dominates_v81_sufficient_head": True, "prime_19_crossing_certified": False,
        "scope": "analytic comparison at the V81 width and cut with new localization; no new matrix entries",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    report = replay()
    if args.verify:
        require(report == json.loads(args.verify.read_text()), "V85 Schur certificate differs")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
