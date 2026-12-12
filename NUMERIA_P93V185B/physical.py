"""Conditional physical Schur margins from the authenticated V182 C/D blocks."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from flint import ctx

from NUMERIA_P93V183.assembly import RESPONSES, historical_scalar_report, metric, metric_report
from NUMERIA_P93V183.schur import _ball, _dyadic, _identity, _positive_floor, _sym, lattice_matrix
from .replay_v182 import (
    BETA, BITS, EDGE, GAMMA, MEMBER_SHA, R_SHA, ZIP_SHA, ZIP_SIZE, document, exact_center_gram,
    file_hash, require,
)


# PR #122 records the V97 612-dimensional floors for the same R named in V182.
V97_ARCHIVE_SHA = "453d0897c288ac3334a16170a809686534b6d1c24ed341cf5a0b367a3c9b9cc4"
V97_JOINT_SHA = "79305a3f26ce86e22ea7debce0942b078908d32819b4b0d6a875dd914bdc9ec4"
V97_COMMIT = "f0be347e9bf33ce37e1e094308253d61df189557"
HEAD_SUMMARY_COMMIT = "df99cff24814f9cbd4e78b494a2122d63595f0eb"
HEAD_SUMMARY_BLOB = "7d60011964b713cfbb7ee2c5a9a483e724789ebc"
HEAD_SUMMARY_SHA = "1285400cf97dc97e42641df8a58d16c84d32e1f17178aee9d8f776d2cd7a10cb"
HEAD_SUMMARY_PATH = "NUMERIA_P93V112_ADAPTATIVA/v108-reusable-congruence-summary.json"
V97_FLOORS = (
    ("1159788966371798625836480552900296133716217877633961114197389509018479821648336123288690662727911693260478983331421845354350214510590725499118893512408974863854414060685666150635325309293417628691536411609567342013187111131639847641", -1140),
    ("1082679958447873203235076669401880149420041408168923449575819622861857774081270724669137117367582489288621855423946856864163530241071177125029988839880488927082276083223383832999045633983018198717073425805949574265998528778126122941", -1125),
)
TRANSFORMED_FLOORS = (
    ("1552518092300708935148979488462502555256886017116696611139052037856526938918207319521555461739469616965329856218337181547890745022200693894025133299495052468156221663328021438974765064534650722739559825844822495235604854716659888355", -768),
    ("1552518092300708935148979488462502555256886017116696611139052038026050099110269414831378211646796419790641867402242964105397560221563061652312432384380353134710128977856281961858482040390867836197634365746747737054957638798450159443", -768),
)
V97_ROUNDED_FLOORS = (F(77, 10**114), F(237, 10**110))
SHIFT_FRACTIONS = (F(12, 25), F(49, 100))
COUPLING_CAPS = (F(13, 25), F(51, 100))


def _exact_dyadic(pair):
    mantissa, exponent = pair
    return int(mantissa)*F(2)**exponent


def verify_head_summary(path):
    """Cross-check the copied exact floors and their R binding at the pinned commit."""
    raw = Path(path).read_bytes()
    require(sha256(raw).hexdigest() == HEAD_SUMMARY_SHA, "historical reusable-congruence summary digest")
    record = json.loads(raw)
    require(record["schema"] == "NUMERIA.P93V112.V108_REUSABLE_CONGRUENCE.1"
            and record["source_commit"] == V97_COMMIT and record["source_joint_sha256"] == V97_JOINT_SHA
            and record["factor_artifact_sha256"] == R_SHA and record["precision_bits"] == BITS
            and record["GL_debit_reapplied"] is False, "historical V97 head and V182 R binding")
    sectors = record["parities"]
    require([row["parity"] for row in sectors] == [0, 1], "V97 parity order")
    for row, original, transformed in zip(sectors, V97_FLOORS, TRANSFORMED_FLOORS, strict=True):
        require(row["dimension"] == 612 and tuple(row["absolute_eigenvalue_floor_lower_dyadic"]) == original
                and tuple(row["baseline_transformed_gershgorin_floor_lower_dyadic"]) == transformed,
                "historical physical and transformed head floor endpoints")


def evaluate_physical_schur(total, omission, *, old_head_floors=V97_ROUNDED_FLOORS, gamma=GAMMA):
    """Evaluate physical shifts using R*R <= A_R/alpha when A0 >= alpha I.

    The caller is responsible for authenticating `total` and establishing that
    the preconditioned leading block is R*A0R for the same physical V97 head.
    """
    require(total["schema"] == "NUMERIA.P93V182.CD_SUM.1" and total["source_R_sha256"] == R_SHA
            and total["coordinates"] == "diag(R,I); C=R^T B; D unchanged", "V182 coordinate context")
    omission, gamma = F(omission), F(gamma)
    require(0 <= omission and gamma > 0, "nonnegative debit and positive leading bound")
    debit = omission+EDGE+BETA
    geometry = metric_report()
    scalars = historical_scalar_report(geometry)["sectors"]
    sources = json.loads(RESPONSES.read_text(encoding="utf-8"))["geometry"]
    sectors = []
    with ctx.workprec(BITS):
        for p, (alpha, archived, transformed, theta, rho) in enumerate(zip(
                old_head_floors, V97_FLOORS, TRANSFORMED_FLOORS, SHIFT_FRACTIONS, COUPLING_CAPS, strict=True)):
            alpha = F(alpha)
            require(0 < alpha <= _exact_dyadic(archived), "V97 absolute physical floor lower bound")
            require(rho+debit < gamma <= _exact_dyadic(transformed), "historical leading bound scope")
            h = theta*alpha
            leading = (1-theta)*gamma-debit
            require(leading > 0, "positive shifted leading minorant")
            raw_cross = total["blocks"][f"{p}_C"]
            cross = lattice_matrix(raw_cross)
            trailing = lattice_matrix(total["blocks"][f"{p}_D"])
            require((cross.nrows(), cross.ncols()) == (612, 50)
                    and trailing.nrows() == trailing.ncols() == 50, "physical trial block shapes")
            j = lattice_matrix(sources[p]["J_intervals_lattice"])
            gram, _, _ = metric(j)
            identity = _identity(50)
            base = _sym(trailing+_ball(scalars[p]["scalar_coefficient_if_same_operator_exact"])*gram)
            cross_square = _sym(cross.transpose()*cross)
            exact_box = lattice_matrix(exact_center_gram(raw_cross))

            floors = []
            for square in (cross_square, exact_box):
                shifted = _sym(base-_ball(h+debit)*identity-square/_ball(leading))
                bound, _ = _positive_floor(shifted)
                require(bound is not None and bound > 0, "physical Schur trial not certified")
                floors.append(_dyadic(bound))
            coupling = _sym(base-_ball(debit)*identity-exact_box/_ball(rho))
            coupling_floor, _ = _positive_floor(coupling)
            require(coupling_floor is not None and coupling_floor > 0, "coupling cap not certified")
            sectors.append({
                "parity": p,
                "archived_v97_absolute_floor_dyadic": archived,
                "archived_transformed_leading_floor_dyadic": transformed,
                "old_head_physical_floor_used_exact": str(alpha),
                "fraction_of_old_head_floor_exact": str(theta),
                "conditional_physical_shift_exact": str(h),
                "conditional_preconditioned_leading_bound_exact": str(gamma),
                "directed_schur_floor_arb_gram_dyadic": floors[0],
                "directed_schur_floor_integer_gram_dyadic": floors[1],
                "coupling_coefficient_upper_exact": str(rho),
                "coupling_schur_floor_dyadic": _dyadic(coupling_floor),
                "sufficient_leading_bound_for_unshifted_positivity_exact": str(rho+debit),
            })
    return {
        "schema": "NUMERIA.P93V185B.CONDITIONAL_PHYSICAL_SCHUR.1",
        "v97_physical_floor_archive_sha256": V97_ARCHIVE_SHA,
        "v97_joint_member_sha256": V97_JOINT_SHA,
        "reusable_congruence_summary_commit": HEAD_SUMMARY_COMMIT,
        "reusable_congruence_summary_path": HEAD_SUMMARY_PATH,
        "reusable_congruence_summary_git_blob": HEAD_SUMMARY_BLOB,
        "reusable_congruence_summary_sha256": HEAD_SUMMARY_SHA,
        "reported_shared_R_sha256": R_SHA,
        "coordinate_debit_exact": str(debit),
        "parities": sectors,
        "conditional_on": [
            "V182 uses the same V97 physical head and historical fixed-localization geometry",
            "the V182 execution used the exact R identified by the shared historical hash",
            "the supplied omission, beta and edge upper bounds apply to these coordinates",
        ],
        "R_bytes_replayed": False,
        "head650_release": False,
        "crossing_certified": False,
        "RH_certified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip", type=Path, required=True)
    parser.add_argument("--head-summary", type=Path)
    args = parser.parse_args()
    require(args.zip.stat().st_size == ZIP_SIZE and file_hash(args.zip) == ZIP_SHA, "V182 archive pin")
    with ZipFile(args.zip) as bundle:
        name = "final/sum-CD.json.gz"
        require(sha256(bundle.read(name)).hexdigest() == MEMBER_SHA[name], "V182 cumulative file pin")
        total = document(bundle, name)
    if args.head_summary is not None:
        verify_head_summary(args.head_summary)
    result = evaluate_physical_schur(total, total["omission_debit_strict_upper"])
    result["historical_head_summary_bytes_rechecked"] = args.head_summary is not None
    result["v182_archive_sha256"] = ZIP_SHA
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
