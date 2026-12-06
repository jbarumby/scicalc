"""Test the sufficient head on its twelve normalized Q600 directions."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from flint import arb_mat, ctx

from NUMERIA_P93V40.precondition import certify_by_congruence
from NUMERIA_P93V88.gram import identity

from .basis import ball, decode, require
from .provenance import SOURCE_SHA, enclosure


SIZE = 12
ROOT = Path(__file__).resolve().parent


def symmetric(data):
    require(len(data) == SIZE and all(len(row) == SIZE for row in data), "12x12 matrix enclosure")
    out = arb_mat([[enclosure(item) for item in row] for row in data])
    for i in range(SIZE):
        for j in range(i):
            out[i, j] = out[j, i] = out[i, j].intersection(out[j, i])
    require(all(x.is_finite() for x in out.entries()), "finite symmetric matrix")
    return out


def _lower_test(matrix, margin):
    return certify_by_congruence(matrix, [SIZE], margin, absolute_bound=True)


def floor_search(matrix):
    """Find a dyadic trial floor with directed interval congruence."""
    low, high = F(0), F(3)
    proof = _lower_test(matrix, low)
    if proof["status"] != "certified":
        # The assembled enclosure may represent a conservative lower form.
        # Its negative witness cannot be promoted to the undecreased head.
        return {"certified": False, "test_status": proof["status"], "proof": proof}
    for _ in range(16):
        mid = (low+high)/2
        attempt = _lower_test(matrix, mid)
        if attempt["status"] == "certified":
            low, proof = mid, attempt
        else:
            high = mid
    return {"certified": True, "floor_lower_exact": str(low), "proof": proof}


def spectral_upper(matrix, error):
    """Bound a positive Gram by an exact scalar using directed congruence."""
    # First obtain a rigorous endpoint by maximum absolute row sum.
    cap = max(sum(decode(tuple(map(int, abs(matrix[i, j]).upper().man_exp()))) for j in range(SIZE))
              for i in range(SIZE))+error
    require(cap > 0, "ordinary spectral upper endpoint")
    eye = identity(SIZE)
    low, high = error, cap
    for _ in range(14):
        mid = (low+high)/2
        if _lower_test(eye*ball(mid-error)-matrix, F(0))["status"] == "certified":
            high = mid
        else:
            low = mid
    return high


def ordinary_matrix(source, record):
    """Read signed GL entries and pay the quadrature and omitted PSD tail."""
    omitted = decode(source["omitted_trace_upper_dyadic"])
    quadrature = decode(source["active_quadrature_error_norm_upper_dyadic"])
    require(min(omitted, quadrature) >= 0, "ordinary quadrature and PSD tail")
    return symmetric(record["active_gauss_gram_dyadic_intervals"]), quadrature+omitted


def _case(ordinary, exceptional, regular, *, outer_schur):
    rows = []
    eye = identity(SIZE)
    serror = F(regular["regular_operator_analytic_remainder_exact"])
    epsilon = decode(regular["scalar_edge_epsilon_upper_dyadic"])
    for p in (0, 1):
        ort, oerr = ordinary_matrix(ordinary, ordinary["parities"][p])
        o_cap = spectral_upper(ort, oerr)
        exc = exceptional[p]
        low = regular["parities"][p]
        require(ordinary["parities"][p]["parity"] == exc["parity"] == low["parity"] == p
                and low["pole_sign"] == (-1)**p and min(serror, epsilon, outer_schur, oerr) >= 0,
                "compatible Q600 sectors and directed losses")
        # The positive pole for even parity needs no debit. For odd parity
        # its exact sign and norm give the scalar lower enclosure.
        # Keep the certificate compact while retaining an upper bound on
        # the factorial-size error, whose exact source is the low certificate.
        pole = max(F(2)**-512, decode(low["pole_norm_upper_dyadic"])) if p else F(0)
        diagonal_error = serror+epsilon+outer_schur+oerr+pole
        k = symmetric(low["regular_matrix_without_analytic_remainder_dyadic_intervals"])
        d = symmetric(exc["debit_dyadic_intervals"])
        edge = symmetric(low["edge_debit_dyadic_intervals"])
        test = 2*eye+k-ort-d-edge-eye*ball(diagonal_error)
        rows.append({
            "parity": p, "ordinary_spectral_norm_upper_exact": str(o_cap),
            "scalar_debit_exact": {"ordinary": str(oerr), "regular_quadrature": str(serror),
                                    "pole": str(pole), "edge_epsilon": str(epsilon),
                                    "exterior_schur": str(outer_schur)},
            "lower_form_test": floor_search(test),
        })
    return rows


def replay():
    names = ("ordinary.json", "exceptional.json", "low_couplings.json")
    raw = {name: (ROOT/name).read_bytes() for name in names}
    o, e, k = (json.loads(raw[name]) for name in names)
    require(F(o["width_exact"]) == F(e["width_exact"]) == F(k["width_exact"])
            and o["removed_legendre_modes"] == e["removed_legendre_modes"]
            == k["discarded_legendre_modes_per_parity"] == 600 and F(e["eta_exact"]) == F(1, 16),
            "common width, projection and exterior Young parameter")
    require(o["v88_gram_artifact_sha256"] == e["v88_sha256"] == SOURCE_SHA
            and e["block_68_refinement"]["pointwise_dominated_by_v88"] is True
            and F(e["eta_comparison"]["baseline_exterior_cap_exact"])
            == F(k["exterior_localization_cap_assumed_exact"]),
            "common V88 basis and preserved exterior cap")
    with ctx.workprec(512):
        r = decode(k["conditional_outer_schur_debit_upper_dyadic"])
        normal = _case(o, e["parities"], k, outer_schur=r)
        refined = _case(o, e["block_68_refinement"]["parities"], k, outer_schur=r)
    return {
        "schema": "NUMERIA.P93V89.REDUCED_HEAD.1", "width_exact": o["width_exact"],
        "projected_out_legendre_modes": 600, "reduced_moment_dimensions": SIZE, "precision_bits": 512,
        "components_sha256": {name: sha256(data).hexdigest() for name, data in raw.items()},
        "v88_density": normal, "refined_block_68_density": refined,
        "both_parities_reduced_head_certified": all(row["lower_form_test"]["certified"] for row in refined),
        "legendre_moment_joint_head_certified": False, "crossing_certified": False,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    args = cli.add_mutually_exclusive_group(required=True)
    args.add_argument("--out", type=Path)
    args.add_argument("--verify", type=Path)
    options = cli.parse_args()
    data = replay()
    if options.verify:
        require(data == json.loads(options.verify.read_bytes()), "reduced head replay differs")
        print(f"Verified {options.verify}")
    else:
        options.out.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8")
