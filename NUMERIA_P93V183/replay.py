"""Replay the available historical pieces without promoting a gate."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from .assembly import audit_nonquadrature
from .audit import reconstruct_partition
from .beta import audit_omissions, historical_beta
from .schur import CANDIDATE_SHIFT, HISTORIC_RESERVE, HISTORIC_SHIFT


def replay(historical_v97):
    beta = historical_beta(replay_source=historical_v97)
    omissions = audit_omissions()
    partition = reconstruct_partition()
    if omissions["reported_assembled_panel_ids"] != partition["assembled_reported"]:
        raise ArithmeticError("independent panel enumerations disagree")

    reported_omission_cap = Fraction(1, 10**8)
    beta_cap = Fraction(1, 10**214)
    nonquadrature = audit_nonquadrature(replay_source=historical_v97)
    edge_cap = Fraction(nonquadrature["edge"]["conditional_cross_and_tail_upper_decimal_cap"])
    available = HISTORIC_RESERVE - reported_omission_cap - beta_cap
    if available <= 0:
        raise ArithmeticError("reported candidate reserve is exhausted")

    return {
        "beta": beta,
        "omissions": omissions,
        "nonquadrature": nonquadrature,
        "conditional_budget": {
            "tau": str(HISTORIC_SHIFT),
            "tau_prime": str(CANDIDATE_SHIFT),
            "tau_prime_minus_tau": str(HISTORIC_RESERVE),
            "analytic_and_localized_single_reported_cap": str(reported_omission_cap),
            "beta_separate_cap": str(beta_cap),
            "remaining_before_other_errors": str(available),
            "remaining_if_using_optional_edge_cap": str(available - edge_cap),
            "candidate_floor_replayed": False,
            "final_operator_floor_certified": False,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--historical-v97", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(replay(args.historical_v97), indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
