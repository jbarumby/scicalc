#!/usr/bin/env python3
"""Exact-rational checks for the conditional V130 beta and Bessel-tail bounds.

The Bessel argument assumes the normalized Legendre expansion on [-1,1],
projection onto degrees < 1200, positive quadrature weights summing to the
panel interval length, |s-beta| <= 22, and response norms <= 2. These are
explicit gates, not inferred from this script.
"""
import argparse
import json
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def decimal_exponent_below(value, base=10, max_exponent=10000):
    require(value >= 0, "bound must be nonnegative")
    exponent = 0
    while exponent < max_exponent and value < F(1, base ** (exponent + 1)):
        exponent += 1
    return exponent


def floor_sqrt_fraction_scaled(value, scale):
    require(value >= 0, "square-root argument must be nonnegative")
    q = value.numerator * scale * scale // value.denominator
    return isqrt(q)


def beta_bridge(path):
    data = json.loads(Path(path).read_text())
    require(data["schema"] == "NUMERIA.P93V129.BETA_MPFR_CROSSCHECK.2",
            "unexpected beta crosscheck schema")
    rows = data["coefficients"]
    require(len(rows) == 7, "expected seven beta coefficients")
    deltas = []
    for j, row in enumerate(rows):
        require(row["j"] == j, "beta indices are not in order")
        beta = F(row["beta_exact_fraction"])
        lower = F(row["mpfr_lower_exact_binary_fraction"])
        upper = F(row["mpfr_upper_exact_binary_fraction"])
        require(lower <= beta <= upper, f"MPFR interval misses beta[{j}]")
        deltas.append(max(beta - lower, upper - beta))
    delta = max(deltas)
    require(delta < F(1, 2**910), "beta interval radius exceeds 2^-910")
    # Conditional panel sensitivity: sum(weights)=6, ||a0||<=2, ||v||<=2.
    delta_B = 24 * delta
    delta_D = 24 * delta
    # Congruence by diag(R,I): ||R||_2 <= ||R||_F < 1e57.
    full_operator = 48 * delta * 10**114
    require(full_operator < F(1, 2**526), "preconditioned beta perturbation bound failed")
    require(full_operator < F(23, 8192), "beta perturbation could consume the 23/8192 floor")
    return {
        "beta_count": 7,
        "all_exact_beta_inside_mpfr_interval": True,
        "max_interval_radius_lt_2_neg_910": True,
        "conditional_delta_B_le_24_delta": True,
        "conditional_delta_D_le_24_delta": True,
        "conditional_preconditioned_full_block_lt_2_neg_526": True,
        "conditional_preconditioned_full_block_lt_23_over_8192": True,
        "delta_B_exact_fraction": str(delta_B),
        "delta_D_exact_fraction": str(delta_D),
        "full_operator_exact_fraction": str(full_operator),
        "critical_assumptions": [
            "panel GL weights are positive and sum to exactly 6",
            "sup_t ||a0(t)|| <= 2 and sup_t ||v(t)|| <= 2",
            "the same 768-bit interval coefficient is the only changed input",
            "the congruence map is diag(R,I) with ||R||_F < 1e57",
        ],
    }


def bessel_tail(T, degree_cut=1200, sqrt_scale=10**6):
    require(isinstance(T, int) and T > 0, "T must be a positive integer")
    # 1.568 = 196/125; Z is the largest scaled plane-wave argument.
    Z = F(196, 125) * T
    nu0 = F(2 * degree_cut + 1, 2)
    x0 = Z / nu0
    require(x0 < 1, "large-order Bessel inequality requires Z/nu0 < 1")
    s2 = 1 - x0 * x0
    s_floor = F(floor_sqrt_fraction_scaled(s2, sqrt_scale), sqrt_scale)
    require(s_floor > 0 and s_floor * s_floor <= s2,
            "invalid rational lower bound for sqrt(1-x0^2)")
    # e < 11/4 and 1+s >= 1+s_floor.
    C = F(11, 4) / (1 + s_floor)
    rho = C * x0
    require(rho < 1, "geometric tail ratio is not below one")
    q = rho * rho
    N = degree_cut
    # Sum_{n=N}^infty 2(n+1/2) rho^(2n+1), evaluated exactly.
    weighted_tail = 2 * rho ** (2 * N + 1) * (
        (F(2 * N + 1, 2)) / (1 - q) + q / (1 - q) ** 2
    )
    # pi < 22/7 < 338/100, hence sqrt(pi/2) < 13/10.
    tau2 = F(169, 100) * weighted_tail / Z
    k = 0
    while tau2 < F(1, 10 ** (2 * (k + 1))):
        k += 1
    tau = F(1, 10**k)
    B = 44 * T * tau
    D = 22 * T * tau * tau
    preconditioned = 10**57 * B + 10**114 * D
    return {
        "T": T,
        "Z_exact": str(Z),
        "s_lower_exact": str(s_floor),
        "rho_exact": str(rho),
        "tau_squared_upper_formula": (
            "(169/100)/Z * 2*rho^(2N+1) * "
            "((N+1/2)/(1-rho^2) + rho^2/(1-rho^2)^2)"
        ),
        "tau_lt_10_neg": k,
        "B_lt_10_neg": decimal_exponent_below(B),
        "D_lt_10_neg": decimal_exponent_below(D),
        "preconditioned_exact_upper": str(preconditioned),
        "preconditioned_lt_10_neg": decimal_exponent_below(preconditioned),
        "preconditioned_lt_1e_minus_22": preconditioned < F(1, 10**22),
        "B_strictly_below_v127_cap": B < F(1, 10**80),
        "D_strictly_below_v127_cap": D < F(1, 10**165),
    }


def run(beta_json):
    beta = beta_bridge(beta_json)
    at_240 = bessel_tail(240)
    at_432 = bessel_tail(432)
    at_433 = bessel_tail(433)
    require(at_240["preconditioned_lt_1e_minus_22"], "T=240 bound failed")
    require(at_432["preconditioned_lt_1e_minus_22"], "T=432 bound failed")
    require(not at_433["preconditioned_lt_1e_minus_22"],
            "expected T=433 to exceed the conservative 1e-22 budget")
    # On each fixed s_floor interval, rho is proportional to Z and the tail
    # contains rho^(2N+1)/Z, so it increases. At a floor drop, rho jumps up.
    # The decimal tau ceiling and both prefactors are nondecreasing as well.
    return {
        "schema": "NUMERIA.P93V130.RATIONAL_BETA_BESSEL.1",
        "beta_bridge": beta,
        "bessel_tail_at_T_240": at_240,
        "bessel_tail_at_T_432": at_432,
        "bessel_tail_at_T_433": at_433,
        "largest_integer_T_with_this_bound_below_1e_minus_22": 432,
        "head650_release": False,
        "certified_global_positivity": False,
        "RH_certified": False,
        "caveat": "T cutoff is conditional on the listed operator, basis, response, positive-weight, symbol, and historical R assumptions; it does not prove a 349-panel partition or certify omitted non-GL terms.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--beta-json", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.beta_json)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
