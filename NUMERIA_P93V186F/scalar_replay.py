"""Directed physical scalar comparison on the pinned V182 cumulative blocks."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from flint import arb, ctx

from NUMERIA_P93V183.assembly import RESPONSES, historical_scalar_report, metric, metric_report
from NUMERIA_P93V183.schur import _positive_floor, lattice_matrix
from NUMERIA_P93V185B import physical
from NUMERIA_P93V185B.replay_v182 import (
    BETA, BITS, EDGE, GAMMA, MEMBER_SHA, R_SHA, ZIP_SHA, ZIP_SIZE, document, exact_center_gram, file_hash,
)
from NUMERIA_P93V186F.schur import identity, interval_ldl, rational, require, scalar_schur, symmetric


V186_B_THETA = (F(7947, 8000), F(993551, 1000000))
# Outward rational rounding of the V186-E reported discrete spectral caps.
# The original endpoint package is a premise of this comparison.
V186_E_OMISSION = (F(2474765781, 10**18), F(1720262543, 10**18))
V186_E_ANALYTIC = F(2, 10**29)
ROUNDS = 32


def dyadic(value):
    mantissa, exponent = value.man_exp()
    return [str(mantissa), int(exponent)]


def exact_dyadic(pair):
    return int(pair[0]) * F(2) ** pair[1]


def isolate(predicate):
    """The retained values passed. A failed test supplies no spectral upper bound."""
    ok, trial = F(0), F(1)
    require(predicate(ok), "directed unshifted scalar test unresolved")
    for _ in range(ROUNDS):
        middle = (ok + trial) / 2
        if predicate(middle):
            ok = middle
        else:
            trial = middle
    return ok, trial


def run(path, head_summary):
    require(path.stat().st_size == ZIP_SIZE and file_hash(path) == ZIP_SHA, "exact V182 archive")
    physical.verify_head_summary(head_summary)
    member = "final/sum-CD.json.gz"
    with ZipFile(path) as bundle:
        require(sha256(bundle.read(member)).hexdigest() == MEMBER_SHA[member], "exact cumulative member")
        total = document(bundle, member)
    require(total["source_R_sha256"] == R_SHA and total["coordinates"] == "diag(R,I); C=R^T B; D unchanged",
            "same preconditioned C coordinates as the V108 summary")
    archived_omission = F(total["omission_debit_strict_upper"])
    historical_geometry = metric_report()
    sources = json.loads(RESPONSES.read_text(encoding="utf-8"))["geometry"]
    scalars = historical_scalar_report(historical_geometry)["sectors"]
    records = []
    with ctx.workprec(BITS):
        for p in (0, 1):
            alpha = exact_dyadic(physical.V97_FLOORS[p])
            gamma = GAMMA
            require(0 < gamma <= exact_dyadic(physical.TRANSFORMED_FLOORS[p]), "same archived head floor")
            cross_data = total["blocks"][f"{p}_C"]
            cross = lattice_matrix(cross_data)
            tail = lattice_matrix(total["blocks"][f"{p}_D"])
            gram, metric_floor, _ = metric(lattice_matrix(sources[p]["J_intervals_lattice"]))
            coefficient = F(scalars[p]["scalar_coefficient_if_same_operator_exact"])
            base = symmetric(tail + arb(rational(coefficient)) * gram)
            square = symmetric(cross.transpose() * cross)
            independent_square = lattice_matrix(exact_center_gram(cross_data))
            previous_eta = physical.SHIFT_FRACTIONS[p]
            previous_h = previous_eta * physical.V97_ROUNDED_FLOORS[p]
            old_debit = archived_omission + EDGE + BETA
            new_debit = V186_E_OMISSION[p] + V186_E_ANALYTIC + EDGE + BETA
            prior, _ = scalar_schur(square, base, identity(50), previous_h, physical.V97_ROUNDED_FLOORS[p],
                                    gamma, old_debit, old_debit)
            prior_floor, _ = _positive_floor(prior)
            require(prior_floor is not None and prior_floor > 0, "repeat actual V185B physical point")

            def test(theta, debit, product=square):
                value, _ = scalar_schur(product, base, gram, theta * alpha, alpha, gamma, debit, debit)
                return value is not None and interval_ldl(value).certified

            modes = []
            for label, debit in (("archived_v182_reserve", old_debit), ("reported_v186e_caps", new_debit)):
                theta, unresolved = isolate(lambda t: test(t, debit))
                for product in (square, independent_square):
                    require(test(theta, debit, product), "both directed Gram routes agree at the reported point")
                s, b = scalar_schur(square, base, gram, theta * alpha, alpha, gamma, debit, debit)
                floor, method = _positive_floor(s)
                require(floor is not None and floor > 0, "directed scalar Schur floor")
                modes.append({
                    "case": label, "norm_debit_exact": str(debit), "theta_exact": str(theta),
                    "physical_floor_exact": str(theta * alpha), "unresolved_comparison_theta_exact": str(unresolved),
                    "leading_floor_exact": str(b), "schur_floor_lower_dyadic": dyadic(floor), "floor_method": method,
                    "ratio_over_v185b_physical_floor_exact": str(theta * alpha / previous_h),
                    "ratio_over_v186bc_reported_theta_floor_exact": str(theta / V186_B_THETA[p]),
                    "verified_two_directed_gram_routes": True,
                })
            records.append({
                "parity": p, "metric_floor_lower_dyadic": dyadic(metric_floor), "old_head_physical_floor_exact": str(alpha),
                "v185b_physical_floor_exact": str(previous_h), "v185b_schur_floor_reproduced_dyadic": dyadic(prior_floor),
                "v186bc_reported_theta_exact": str(V186_B_THETA[p]),
                "v186bc_archived_alpha_times_theta_exact": str(alpha * V186_B_THETA[p]), "scalar": modes,
            })
    return {
        "schema": "NUMERIA.P93V186F.CONDITIONAL_SCALAR_REPLAY.1",
        "precision_bits": BITS, "v182_archive_sha256": ZIP_SHA, "v182_cumulative_member_sha256": MEMBER_SHA[member],
        "v108_head_summary_sha256": physical.HEAD_SUMMARY_SHA, "reported_original_R_sha256": R_SHA,
        "v126_responses_sha256": historical_geometry["v126_response_sha256"],
        "conditional_on": ["same historical V97 head and R as the V182 accumulated C coordinates",
                           "same fixed-localization geometry in the V126 metric and V182 accumulation",
                           "applicability of the declared analytic and omitted-block bounds"],
        "bisection_rounds": ROUNDS, "parities": records, "original_R_bytes_replayed": False,
        "full_head_residual_replayed": False, "head650_release": False, "crossing_certified": False,
        "RH_certified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v182", type=Path, required=True)
    parser.add_argument("--head-summary", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.v182, args.head_summary), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
