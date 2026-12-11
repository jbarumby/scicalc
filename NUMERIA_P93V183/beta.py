"""Replay historical directional coefficients and budget fixed-head omissions."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import prod
from pathlib import Path

from flint import arb, ctx, fmpq


ROOT = Path(__file__).resolve().parents[1]
BETA_PATH = ROOT / "NUMERIA_P93V129/evidence/beta-mpfr-crosscheck.json"
BETA_SHA = "6b3d0923571b9fd66031ce918b121e1adbf7fa426d139fd3f5fad145f2cf3adf"
JOINT_SHA = "b93d71c2bcc7a455679143c25da3816107fd59d64e8785b0485ce8221a1cb337"
MOMENT_SHA = "db0f6410300552551ab35a4cc1ad5c9fc2942982571a49f8e43b5a7dd23f7e88"
SCALAR_SHA = "2c4fc6f1b2798d7a6de669af7047fc7adf8da63fe6af1bd3a910dfdcfae33c7a"
LOG_SHA = "5fcebe8dcb4423de9232c310a5c227253403d0cf70259c1dc54f6f518cf3fd47"
SOURCE_COMMIT = "f0be347e9bf33ce37e1e094308253d61df189557"
BANDS = (0, 500, 1000, 2000, 3000, 4000, 4250, 4500)
WEIGHTS = (F(1, 1024),) * 6 + (F(127, 128),)
BITS = 768
R_CAP = 10**57
ANALYTIC = (*range(93), 96, 97)
LOCALIZED = tuple(range(103, 109))


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def _dyadic(value):
    mantissa, exponent = value.man_exp()
    return F(int(mantissa)) * F(2)**int(exponent)


def _as_fmpq(value):
    return fmpq(value.numerator, value.denominator)


def _sha(path):
    return sha256(path.read_bytes()).hexdigest()


def historical_replay():
    """Recompute beta from the V97 scalar and exterior routines on PYTHONPATH."""
    from NUMERIA_P93V76 import stability
    from NUMERIA_P93V85 import prime23
    from NUMERIA_P93V93B import joint

    require(_sha(Path(joint.__file__)) == JOINT_SHA, "historical directional source digest")
    require(_sha(joint.ROOT / "NUMERIA_P93V87/moment_budget.json") == MOMENT_SHA,
            "historical moment budget digest")
    require(_sha(Path(prime23.__file__)) == SCALAR_SHA and _sha(Path(stability.__file__)) == LOG_SHA,
            "historical width and scalar source digests")
    with ctx.workprec(BITS):
        width = prime23.trial_width()
        _, gamma, epsilon = prime23.scalar_budget(width, prime23.prime_terms())
        data = joint.budget(width, gamma, epsilon)
    return data["mu"], tuple(data["betas"])


def historical_beta(path=BETA_PATH, *, replay_source=False):
    """Check exact coefficients, archived MPFR enclosures and conditional bridge."""
    raw = Path(path).read_bytes()
    require(sha256(raw).hexdigest() == BETA_SHA, "historical beta artifact digest")
    data = json.loads(raw)
    require(data["schema"] == "NUMERIA.P93V129.BETA_MPFR_CROSSCHECK.2"
            and data["source_commit"] == SOURCE_COMMIT
            and data["source_joint_py_sha256"] == JOINT_SHA
            and data["source_moment_budget_sha256"] == MOMENT_SHA
            and data["flint_workprec_bits"] == data["MPFR_precision_bits"] == BITS,
            "historical beta source context")
    records = data["coefficients"]
    require([r["j"] for r in records] == list(range(7)), "complete sequence of beta bands")
    require(sum(WEIGHTS) + F(2, 1024) == 1, "directional Young partition")

    rows, values = [], []
    mu = None
    cross = diagonal = F(0)
    with ctx.workprec(BITS):
        for (left, right), weight, record in zip(zip(BANDS, BANDS[1:]), WEIGHTS, records, strict=True):
            beta = F(record["beta_exact_fraction"])
            concentration = F(record["concentration_upper_exact"])
            require(beta > 0 and concentration > 0 and weight == F(record["band_weight_exact"]),
                    "positive beta formula inputs")
            implied_mu = 441 * concentration / (weight * beta)
            mu = implied_mu if mu is None else mu
            fq_concentration, fq_weight, fq_mu = map(_as_fmpq, (concentration, weight, mu))
            exact = 441 * fq_concentration / (fq_weight * fq_mu)
            require(exact == _as_fmpq(beta), "common positive V97 tail floor for all coefficients")
            interval = (441 * arb(fq_concentration)) / (arb(fq_weight) * arb(fq_mu))
            require(_dyadic(interval.lower()) <= beta <= _dyadic(interval.upper()),
                    "fresh Arb coefficient interval excludes exact historical fraction")

            low = F(record["mpfr_lower_exact_binary_fraction"])
            high = F(record["mpfr_upper_exact_binary_fraction"])
            for endpoint in (low, high):
                denominator = endpoint.denominator
                require(endpoint > 0 and (denominator & (denominator-1)) == 0,
                        "positive binary MPFR endpoint")
            require(low <= beta <= high, "recorded MPFR interval excludes exact coefficient")
            radius = max(beta-low, high-beta)
            length = right-left
            # For a fixed old block and ||a||, ||v|| <= 2, only C=R*B scales by R.
            cross += 4 * length * radius * R_CAP
            diagonal += 4 * length * radius
            values.append(beta)
            rows.append({"band": record["j"], "range": [left, right], "beta_exact": str(beta),
                         "mpfr_radius_exact": str(radius)})

    require(cross+diagonal < F(1, 10**214), "historical bandwise bridge exceeds V133 budget")
    if replay_source:
        require(historical_replay() == (mu, tuple(values)), "historical source recomputation differs")
    return {"historical_beta_sha256": BETA_SHA, "common_tail_floor_exact": str(mu), "bands": rows,
            "exact_arb_and_archived_mpfr_checks": True, "historical_v97_routines_replayed": replay_source,
            "conditional_preconditioned_cross_upper_exact": str(cross),
            "conditional_diagonal_upper_exact": str(diagonal),
            "conditional_joint_upper_exact": str(cross+diagonal),
            "conditional_joint_upper_decimal_cap": "1e-214",
            "assumptions": ["identical old head, responses and positive GL weights",
                            "norms of both response vectors at most 2",
                            "operator norm of R at most 10^57", "only beta varies inside its MPFR intervals"],
            "v182_coefficient_binding_verified": False}


def _riccati_integral(degree, z):
    coefficients = [F(1, 2*degree+3)]
    for k in range(1, 8):
        coefficients.append(sum(coefficients[i]*coefficients[k-1-i] for i in range(k)) / (2*degree+2*k+3))
    return sum(c*z**(2*k+2)/(2*k+2) for k, c in enumerate(coefficients))


def riccati_tail_squared(cutoff):
    """Exact V135 upper bound on the squared historical Q600 response."""
    require(type(cutoff) is int and 0 < cutoff <= 544, "historical analytic omission cutoff")
    first = 1200
    z = F(196, 125) * cutoff
    require(z*z < first*(first+1), "positive Riccati region")
    # The positive Taylor sum for exp(7/10) ends above 2.
    require(1 + F(7, 10) + F(49, 200) + F(343, 6000) > 2, "rational log(2) bound")
    term = 4 * (2*first+1) * (z**first/prod(range(1, 2*first+2, 2)))**2
    total = F(0)
    for degree in range(first, first+32*8, 8):
        ratio = z*z / ((2*degree+1)*(2*degree+3))
        require(ratio < 1, "positive geometric tail ratio")
        exponent = int(F(20, 7)*_riccati_integral(degree+7, z))
        total += term * (1-ratio**8) / (1-ratio) / 2**exponent
        for n in range(degree, degree+8):
            term *= z*z / ((2*n+1)*(2*n+3))
    last = first+32*8
    return total + term / (1-z*z/((2*last+1)*(2*last+3)))


def panel_schedule():
    """Reconstruct the historical GL panels from quarter, 16, and band cuts."""
    cuts = sorted({*(F(i, 4) for i in range(65)), *range(16, 4500, 16), *BANDS})
    return tuple(zip(cuts, cuts[1:]))


def audit_omissions():
    """Recompute analytic caps and placement, without V140/V141 node receipts."""
    panels = panel_schedule()
    remaining = tuple(i for i in range(len(panels)) if i not in ANALYTIC and i not in LOCALIZED)
    require(len(panels) == 349 and len(remaining) == 248
            and panels[92][1] == 480 and panels[96][0] == 512 and panels[97][1] == 544
            and panels[103][0] == 624 and panels[108][1] == panels[109][0] == 720,
            "historical panel partition geometry")
    budgets = []
    for ids, cross_cap, diag_cap in ((tuple(range(93)), F(1, 10**76), F(1, 10**271)),
                                     ((96, 97), F(15, 10**30), F(1, 10**175))):
        length = sum(panels[i][1]-panels[i][0] for i in ids)
        cutoff = int(panels[ids[-1]][1])
        tail_squared = riccati_tail_squared(cutoff)
        require((44*length*R_CAP)**2*tail_squared < cross_cap**2,
                "Riccati cross bound exceeds the historical cap")
        require(22*length*tail_squared < diag_cap, "Riccati diagonal bound exceeds the historical cap")
        budgets.append({"first_panel": ids[0], "last_panel": ids[-1], "length_exact": str(length),
                        "cross_upper_exact": str(cross_cap), "diagonal_upper_exact": str(diag_cap)})
    analytic = sum(F(row["cross_upper_exact"])+F(row["diagonal_upper_exact"]) for row in budgets)
    require(analytic < F(2, 10**29), "combined V135 omission cap")
    return {"analytic_panel_ids": list(ANALYTIC), "localized_panel_ids": list(LOCALIZED),
            "reported_assembled_panel_ids": list(remaining), "total_panels": len(panels),
            "analytic_history_bounds_replayed": True, "analytic_budgets": budgets,
            "analytic_joint_upper_exact": str(analytic), "localized_node_receipts_replayed": False,
            "localized_plus_analytic_reported_cap_exact": "1/100000000",
            "v182_ledger_binding_verified": False, "historical_full_gl_error_retained": True,
            "assumptions": ["positive GL weights sum to each omitted panel length",
                            "unchanged head, new directions are a contraction into Q600",
                            "old response norm at most 2 and |symbol-beta| at most 22",
                            "operator norm of R at most 10^57"],
            "placement": {"affected_blocks": ["preconditioned_cross", "trailing_diagonal"],
                          "unchanged_blocks": ["historical_head"],
                          "apply_joint_debit_once_in_coordinates": "diag(R,I)"}}


def localized_debits(receipts):
    """Recompute the debit from already authenticated per-node 2^-768 norm caps.

    Map (parity, panel) to the 144 triples (|w(s-beta)|, ||R^*a||, ||v||),
    represented by nonnegative integer upper caps on the common lattice.
    """
    expected = {(p, i) for p in (0, 1) for i in LOCALIZED}
    require(set(receipts) == expected, "complete localized receipts for both parities")
    totals = [0, 0]
    for (parity, _), rows in receipts.items():
        require(len(rows) == 144, "all GL144 nodes required for each localized panel")
        for weight, head, trailing in rows:
            require(all(type(n) is int and n >= 0 for n in (weight, head, trailing)),
                    "nonnegative integer lattice caps")
            totals[parity] += weight * trailing * (head+trailing)
    analytic = F(audit_omissions()["analytic_joint_upper_exact"])
    result = tuple(analytic + F(total, 2**(3*BITS)) for total in totals)
    require(all(value < F(1, 10**8) for value in result), "combined omission cap exceeded")
    return result
