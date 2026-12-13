"""Search rational physical shifts with a directed scalar Schur minorant."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import ceil
from pathlib import Path
from zipfile import ZipFile

from flint import ctx

from NUMERIA_P93V183.assembly import RESPONSES, historical_scalar_report, metric, metric_report
from NUMERIA_P93V183.schur import _ball, _dyadic, _identity, _positive_floor, _sym, lattice_matrix
from NUMERIA_P93V185B.physical import (
    HEAD_SUMMARY_BLOB, HEAD_SUMMARY_COMMIT, HEAD_SUMMARY_SHA, SHIFT_FRACTIONS, TRANSFORMED_FLOORS,
    V97_FLOORS, V97_ROUNDED_FLOORS, _exact_dyadic, verify_head_summary,
)
from NUMERIA_P93V185B.replay_v182 import (
    BETA, BITS, EDGE, MEMBER_SHA, R_SHA, ZIP_SHA, ZIP_SIZE, document, exact_center_gram, file_hash, require,
)


SCALE = 10**12
HEAD_SUMMARY = Path(__file__).resolve().parents[1]/"NUMERIA_P93V185B"/"v108-head-summary.json"
GRAM_NAMES = ("arb_gram", "integer_gram")


def search_theta(base, cross_squares, alpha, gamma, debit, *, scale=SCALE):
    """Locate a strict pass and adjacent upper trial on an exact rational grid.

    A negative determinant refers only to the sufficient Schur minorant. An
    inconclusive upper trial does not establish an upper spectral threshold.
    """
    require(len(cross_squares) == len(GRAM_NAMES) and type(scale) is int and scale > 0,
            "two Gram routes and a positive integer grid scale are required")
    alpha, gamma, debit = F(alpha), F(gamma), F(debit)
    require(alpha > 0 and gamma > debit >= 0, "positive old floors and admissible debit")
    identity = _identity(base.nrows())

    def trial(index):
        theta = F(index, scale)
        shift = theta*alpha
        leading = (1-theta)*gamma-debit
        if leading <= 0:
            return [], [], "outside_leading_minorant_domain"
        shifted_tail = base-_ball(shift+debit)*identity
        minors = [_sym(shifted_tail-square/_ball(leading)) for square in cross_squares]
        outcomes = [_positive_floor(minor) for minor in minors]
        return minors, outcomes, (
            "certified_positive" if all(floor is not None and floor > 0 for floor, _ in outcomes)
            else "inconclusive"
        )

    lo, hi = 0, ceil(scale*(1-debit/gamma))
    _, passing, status = trial(lo)
    require(status == "certified_positive", "unshifted scalar Schur minorant not certified")
    trials = 1
    while hi-lo > 1:
        mid = (hi+lo)//2
        _, outcomes, status = trial(mid)
        trials += 1
        if status == "certified_positive":
            lo, passing = mid, outcomes
        else:
            hi = mid
    minors, upper_outcomes, upper_status = trial(hi)
    require(upper_status != "certified_positive", "adjacent upper trial unexpectedly passed")
    determinants = [minor.det() for minor in minors] if upper_status == "inconclusive" else []
    negative_proof = {
        name: _dyadic(det.upper()) for name, det in zip(GRAM_NAMES, determinants)
        if det.is_finite() and det < 0
    }
    if negative_proof:
        upper_status = "negative_scalar_schur_minorant"
    theta = F(lo, scale)
    return {
        "largest_certified_theta_on_search_path_exact": str(theta),
        "conditional_strict_physical_floor_exact": str(theta*alpha),
        "positivity_methods": {name: method for name, (_, method) in zip(GRAM_NAMES, passing, strict=True)},
        "positive_schur_floors_lower_dyadic": {
            name: _dyadic(floor) for name, (floor, _) in zip(GRAM_NAMES, passing, strict=True)
        },
        "adjacent_upper_trial_theta_exact": str(F(hi, scale)),
        "upper_trial_status": upper_status,
        "upper_trial_methods": {name: method for name, (_, method) in zip(GRAM_NAMES, upper_outcomes)},
        "upper_trial_negative_determinant_upper_dyadic": negative_proof,
        "scalar_minorant_threshold_bracketed": bool(negative_proof),
        "theta_bracket_width_exact": str(F(hi-lo, scale)),
        "directed_trial_count": trials+1,
    }


def evaluate(total):
    require(total["schema"] == "NUMERIA.P93V182.CD_SUM.1" and total["source_R_sha256"] == R_SHA
            and total["coordinates"] == "diag(R,I); C=R^T B; D unchanged", "V182 coordinate context")
    omission = F(total["omission_debit_strict_upper"])
    require(omission == F(1, 10**8), "historical one-time omission bound")
    debit = omission+EDGE+BETA
    geometry = metric_report()
    scalars = historical_scalar_report(geometry)["sectors"]
    sources = json.loads(RESPONSES.read_text(encoding="utf-8"))["geometry"]
    rows = []
    with ctx.workprec(BITS):
        for p, (head, leading) in enumerate(zip(V97_FLOORS, TRANSFORMED_FLOORS, strict=True)):
            alpha, gamma = _exact_dyadic(head), _exact_dyadic(leading)
            raw_cross = total["blocks"][f"{p}_C"]
            cross = lattice_matrix(raw_cross)
            trailing = lattice_matrix(total["blocks"][f"{p}_D"])
            require((cross.nrows(), cross.ncols()) == (612, 50)
                    and trailing.nrows() == trailing.ncols() == 50, "physical search block shapes")
            j = lattice_matrix(sources[p]["J_intervals_lattice"])
            gram, _, _ = metric(j)
            base = _sym(trailing+_ball(scalars[p]["scalar_coefficient_if_same_operator_exact"])*gram)
            cross_squares = (_sym(cross.transpose()*cross), lattice_matrix(exact_center_gram(raw_cross)))
            result = search_theta(base, cross_squares, alpha, gamma, debit)
            prior = SHIFT_FRACTIONS[p]*V97_ROUNDED_FLOORS[p]
            require(F(result["conditional_strict_physical_floor_exact"]) > prior,
                    "new rational search did not improve the prior physical floor")
            rows.append({"parity": p, "old_physical_head_floor_dyadic": head,
                         "preconditioned_head_floor_dyadic": leading, "prior_physical_floor_exact": str(prior),
                         **result})
    return {
        "schema": "NUMERIA.P93V185B.PHYSICAL_THETA_SEARCH.1",
        "arithmetic_bits": BITS,
        "rational_grid_scale": SCALE,
        "v182_archive_sha256": ZIP_SHA,
        "v182_cumulative_sum_sha256": MEMBER_SHA["final/sum-CD.json.gz"],
        "reported_R_sha256": R_SHA,
        "v108_summary_git_commit": HEAD_SUMMARY_COMMIT,
        "v108_summary_git_blob": HEAD_SUMMARY_BLOB,
        "v108_summary_sha256": HEAD_SUMMARY_SHA,
        "coordinate_debit_exact": str(debit),
        "parities": rows,
        "conditional_on": [
            "the V182 integrands and archived blocks use the same physical V97 head, R and geometry",
            "the historical one-time omission, beta and edge budgets apply in these coordinates",
        ],
        "upper_trial_is_bound_on_full_physical_floor": False,
        "head650_release": False,
        "crossing_certified": False,
        "RH_certified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip", type=Path, required=True)
    parser.add_argument("--head-summary", type=Path, default=HEAD_SUMMARY)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    verify_head_summary(args.head_summary)
    require(args.zip.stat().st_size == ZIP_SIZE and file_hash(args.zip) == ZIP_SHA, "V182 archive pin")
    with ZipFile(args.zip) as bundle:
        name = "final/sum-CD.json.gz"
        require(sha256(bundle.read(name)).hexdigest() == MEMBER_SHA[name], "V182 cumulative file pin")
        total = document(bundle, name)
    result = json.dumps(evaluate(total), indent=2, sort_keys=True)+"\n"
    if args.output is None:
        print(result, end="")
    else:
        args.output.write_text(result, encoding="utf-8")


if __name__ == "__main__":
    main()
