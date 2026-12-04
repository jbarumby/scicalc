"""Directed concentration bounds from the spherical Bessel tail."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V81.quadrature import ball


V81 = Path(__file__).resolve().parents[1] / "NUMERIA_P93V81" / "analytic.json"


def _band_bound(a, left, right, degree, anchor, endpoint):
    # For all later degrees and every argument x <= endpoint, the backward
    # ratio map sends [0,q] into itself. Use the stable small-root expression.
    turn = (2 * degree + 3) / endpoint
    q = (2 / (turn + (turn**2 - 4).sqrt())).upper()
    slope = (degree / endpoint - q).lower()
    if not (0 < q < 1 and slope > 0 and anchor.is_finite()):
        raise ArithmeticError("failed to bound the evanescent Bessel tail")
    z = q**4
    sum_weights = (2 * degree + 1) / (1 - z) + 4 * z / (1 - z)**2
    integration_factor = -(-2 * slope * a * ball(right - left)).expm1()
    estimate = (abs(anchor).upper()**2 * sum_weights * integration_factor / (arb.pi() * slope)).upper()
    return min(arb(1), estimate), q, slope


def _band_data(width, split, left, right):
    width, left, right = map(Fraction, (width, left, right))
    if not (type(split) is int and split > 0 and width > 0 and 0 <= left < right):
        raise ValueError("require a positive cut and width and a nonempty nonnegative band")
    a = ball(width)
    endpoint = (a * ball(right)).upper()
    if not (0 < endpoint < 2 * split):
        raise ValueError("the whole band must be below the first evanescent degree")
    values = bessels_at_point(endpoint, 2 * split + 1)
    rows = []
    for parity in (0, 1):
        degree = 2 * split + parity
        anchor = values[degree]
        bound, ratio, slope = _band_bound(a, left, right, degree, anchor, endpoint)
        rows.append((bound, ratio, slope, anchor))
    return rows


def band_concentrations_upper(width, split, left, right):
    """Return the even and odd outward trace bounds for [left,right]."""
    return tuple(row[0] for row in _band_data(width, split, left, right))


def reproduce(bits=256):
    source = V81.read_bytes()
    previous = json.loads(source)["coupling"]
    if previous["schema"] != "NUMERIA.P93V81.COUPLING.1":
        raise ValueError("unexpected V81 analytic schema")
    split = previous["cut_per_parity"]
    width = Fraction(previous["width_exact"])
    low_cut = previous["low_frequency_cutoff"]
    with ctx.workprec(bits):
        g_full = max(band_concentrations_upper(width, split, 0, low_cut))
        old_full = ball(Fraction(previous["full_low_band_concentration_upper_exact"]))
        symbol_cap = previous["symbol_absolute_cap"]
        tail_floor = (2 - ball(Fraction(previous["localization_cap_exact"]))
                      - symbol_cap * g_full - ball(Fraction(previous["tail_extra_loss_upper_exact"]))).lower()
        old_floor = ball(Fraction(previous["tail_floor_lower_exact"]))
        if not (g_full < old_full and tail_floor > old_floor > 0):
            raise ArithmeticError("the proposed concentration and tail floor must improve on V81")
        rows = []
        for band in previous["bands"]:
            left, right = band["left"], band["right"]
            old = ball(Fraction(band["concentration_upper_exact"]))
            young = ball(Fraction(band["young_weight_exact"]))
            previous_coefficient = ball(Fraction(band["schur_gram_coefficient_upper_exact"]))
            by_parity = []
            for parity, (g, q, slope, anchor) in enumerate(_band_data(width, split, left, right)):
                improved = bool(g < old)
                chosen = g if improved else old.upper()
                coefficient = (symbol_cap**2 * chosen / (young * tail_floor)).upper()
                row = {
                    "parity": parity,
                    "bessel_concentration_upper_dyadic": dyadic(g),
                    "certified_improvement_over_v81": improved,
                    "schur_gram_coefficient_upper_dyadic": dyadic(coefficient),
                    "schur_debit_improved_over_v81": bool(coefficient < previous_coefficient),
                }
                if right == low_cut:
                    row.update(
                        max_successive_ratio_upper_dyadic=dyadic(q),
                        log_derivative_lower_dyadic=dyadic(slope),
                        bessel_anchor_interval_dyadic=[dyadic(anchor.lower()), dyadic(anchor.upper())],
                        concentration_gain_lower_dyadic=dyadic((old / g).lower()),
                    )
                by_parity.append(row)
            rows.append({"left": left, "right": right, "parities": by_parity})

        comparison = []
        observed = previous["bands"][-1]
        old = ball(Fraction(observed["concentration_upper_exact"]))
        for candidate in (split - 13, split - 12):
            g = band_concentrations_upper(width, candidate, observed["left"], observed["right"])
            comparison.append({
                "test_cut": candidate,
                "top_band_bounds_upper_dyadic": [dyadic(x) for x in g],
                "our_upper_bound_below_v81_top_band_bound": [bool(x < old) for x in g],
            })
        return {
            "schema": "NUMERIA.P93V85.BESSEL_TAIL.1",
            "scope": "conditional analytic outer Schur budget; no sign claim for the assembled head",
            "v81_analytic_sha256": sha256(source).hexdigest(),
            "precision_bits": bits,
            "width_exact": str(width),
            "cut_per_parity": split,
            "bessel_full_concentration_upper_dyadic": dyadic(g_full),
            "v81_full_concentration_lower_dyadic": dyadic(old_full.lower()),
            "revised_tail_floor_lower_dyadic": dyadic(tail_floor),
            "tail_floor_improvement_lower_dyadic": dyadic((tail_floor - old_floor).lower()),
            "bands": rows,
            "top_band_cut_comparison": comparison,
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=256)
    io = parser.add_mutually_exclusive_group(required=True)
    io.add_argument("--out", type=Path)
    io.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        expected = json.loads(args.verify.read_text())
        if expected != reproduce(expected["precision_bits"]):
            raise ValueError("Bessel-tail certificate does not match the directed replay")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(reproduce(args.bits), indent=2) + "\n")
