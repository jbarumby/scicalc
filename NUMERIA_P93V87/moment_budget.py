"""Separate refined exceptional blocks without a multiplicative Young overcharge."""

import argparse
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path

from flint import ctx

from NUMERIA_P93V85.prime23 import MODES, endpoint, prime_terms, quadrature, scalar_budget, schur_budget

from .phase import PI_LO, WIDTH_HIGH, require
from .refine import replay as refined_replay


ROOT = Path(__file__).resolve().parent
ETA = F(1, 16)
TARGET = F(49, 25)


def exceptional_norm(blocks):
    """Bound the refined exceptional sum using exact interband separation."""
    norms = [F(r["both_parities_operator_norm_upper_exact"]) for r in blocks]
    masses = [F(r["fine_mass_upper_exact"]) for r in blocks]
    endpoints = [tuple(F(x, 16) for x in r["support_units_16"]) for r in blocks]
    cross = [[F(0) for _ in blocks] for _ in blocks]
    for i, (left, right) in enumerate(endpoints):
        for j, (other, _) in enumerate(endpoints[i+1:], start=i+1):
            require(other > right, "exceptional blocks must be strictly separated")
            # Use arithmetic mean in place of sqrt(m_i*m_j).
            cap = (masses[i]+masses[j])/(2*PI_LO)*(1/(other-right)+1/(left+other))
            cross[i][j] = cross[j][i] = cap
    bound = max(n+sum(row) for n, row in zip(norms, cross, strict=True))
    return bound, cross


def outer_budget(width, cap, extra):
    """A larger finite space can only decrease the exterior concentration."""
    with ctx.workprec(512):
        terms = prime_terms()
        _, gamma, epsilon = scalar_budget(width, terms)
        outer = schur_budget(endpoint(gamma), endpoint(epsilon), cap)
        entry = F(quadrature(terms)["entry_error_upper_exact"])
    # The scalar GL envelope controls any unit vector supported in [-a,a],
    # via |F(z)| <= sqrt(2a)*exp(a|Im z|), including normalized moments.
    return {
        "base_modes_per_parity": MODES,
        "dimension_upper_per_parity": MODES+extra,
        "gauss_legendre_120_norm_remainder_upper_exact": str((MODES+extra)*entry),
        "tail_floor_lower_dyadic": outer["tail_floor_lower_dyadic"],
        "outer_schur_norm_debit_upper_dyadic": outer["total_schur_norm_debit_upper_dyadic"],
        "outer_elimination_norm_upper_dyadic": outer["elimination_norm_upper_dyadic"],
        "outer_bridge_factor_lower_dyadic": outer["bridge_factor_lower_dyadic"],
        "scope": "conditional on assembling the orthonormalized moment head and certifying its floor",
    }


def budget(refined, ordinary):
    bounds = {p: F(value) for p, value in ordinary.items()}
    require(set(bounds) == {"even", "odd"} and all(0 < d < TARGET-ETA for d in bounds.values()),
            "ordinary directed localization caps")
    blocks = refined["blocks"]
    norm, cross = exceptional_norm(blocks)
    rows = []
    for degree in (2, 3):
        r = degree+1
        moment = sum(F(block["centered_even_moments_exact"][str(2*r)]) for block in blocks)
        residual = 2*WIDTH_HIGH**(2*r+1)*moment/(PI_LO*(2*r+1)*factorial(r)**2)
        exterior = {p: d+residual+ETA for p, d in bounds.items()}
        debit = norm*(1+residual/ETA)
        rows.append({
            "maximum_frequency_polynomial_degree": degree,
            "extra_dimensions_upper_per_parity": r*len(blocks),
            "exceptional_exterior_norm_upper_exact": str(residual),
            "exceptional_finite_debit_norm_upper_exact": str(debit),
            "exceptional_finite_debit_below_two": debit < 2,
            "parity_exterior_caps_exact": {p: str(c) for p, c in exterior.items()},
            "global_exterior_cap_upper_exact": str(max(exterior.values())),
            "global_exterior_cap_below_1_96": max(exterior.values()) < TARGET,
        })
    require(rows[-1]["exceptional_finite_debit_below_two"] and rows[-1]["global_exterior_cap_below_1_96"],
            "degree-three replacement budget did not close")
    selected = rows[-1]
    return {
        "schema": "NUMERIA.P93V87.REFINED_MOMENT_BUDGET.1",
        "width_exact": refined["width_exact"], "eta_exact": str(ETA),
        "ordinary_caps_exact": {p: str(d) for p, d in bounds.items()},
        "refined_exceptional_combined_norm_upper_exact": str(norm),
        "refined_exceptional_cross_caps_exact": [list(map(str, row)) for row in cross],
        "trials": rows,
        "conditional_outer_budget": outer_budget(F(refined["width_exact"]),
                                                F(selected["global_exterior_cap_upper_exact"]),
                                                selected["extra_dimensions_upper_per_parity"]),
        "finite_head_certified": False, "enriched_moment_gram_certified": False,
        "crossing_certified": False,
    }


def replay():
    official = json.loads((ROOT/"localization.json").read_bytes())
    refined = refined_replay()
    require(official["exceptional_blocks"] == [block["block"] for block in refined["blocks"]]
            and F(official["width_exact"]) == F(refined["width_exact"]),
            "same partition and width as directed localization")
    return budget(refined, official["ordinary_caps_exact"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    app = cli.add_mutually_exclusive_group(required=True)
    app.add_argument("--verify", type=Path)
    app.add_argument("--out", type=Path)
    args = cli.parse_args()
    data = replay()
    if args.verify:
        require(data == json.loads(args.verify.read_bytes()), "refined moment budget differs")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8")
