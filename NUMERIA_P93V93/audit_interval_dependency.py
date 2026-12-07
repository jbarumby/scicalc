#!/usr/bin/env python3
"""Exact post-processing of archived V90/V91 interval matrices; no replay."""
from __future__ import annotations
import argparse
import hashlib
import json
from decimal import Decimal, localcontext
from fractions import Fraction
from math import factorial, isqrt
from pathlib import Path
from flint import arb, ctx

from NUMERIA_P93V92.exact_decimal import int_to_decimal, fraction_to_text
from NUMERIA_P93V89.provenance import read_gram

V90_RUN = 47593952439
V90_ARTIFACT = 15964846189
V90_HEAD_SHA = "401652bf95bf4b5d6ebf6a07df788518e84ad96e"
V91_RUN = 47595711254
V91_ARTIFACT = 15965098699
V91_HEAD_SHA = "e5d61ca148e749a4a72038ae8193897ae49d89f9"


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def verify_manifest(folder: Path) -> dict[str, str]:
    manifest = {}
    for line in (folder / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        name = name.lstrip("* ")
        path = folder / name.removeprefix("./")
        actual = file_sha256(path)
        if actual != digest:
            raise ValueError(f"input manifest mismatch: {path.name}")
        manifest[path.name] = actual
    return manifest


def dyadic(value: list) -> Fraction:
    if not isinstance(value, list) or len(value) != 2:
        raise ValueError(f"not a dyadic pair: {value!r}")
    mantissa, exponent = int(value[0]), int(value[1])
    return Fraction(mantissa << exponent, 1) if exponent >= 0 else Fraction(mantissa, 1 << -exponent)


def interval(bounds: list) -> tuple[Fraction, Fraction]:
    if not isinstance(bounds, list) or len(bounds) != 2:
        raise ValueError(f"not an interval endpoint pair: {bounds!r}")
    lo, hi = dyadic(bounds[0]), dyadic(bounds[1])
    if lo > hi:
        raise ValueError("reversed interval endpoints")
    return lo, hi


def encode_dyadic(x: Fraction) -> list[str | int]:
    if x == 0:
        return ["0", 0]
    den = x.denominator
    if den & (den - 1):
        raise ValueError("value is not dyadic")
    exponent = -(den.bit_length() - 1)
    mantissa = x.numerator
    while mantissa % 2 == 0:
        mantissa //= 2
        exponent += 1
    return [int_to_decimal(mantissa), exponent]


def sqrt_upper_dyadic(x: Fraction, precision: int = 768) -> list[str | int]:
    if x < 0:
        raise ValueError("cannot bound square root of a negative value")
    if x == 0:
        return ["0", 0]
    scaled_num = x.numerator << (2 * precision)
    quotient, remainder = divmod(scaled_num, x.denominator)
    ceil_value = quotient + (remainder != 0)
    n = isqrt(ceil_value)
    if n * n < ceil_value:
        n += 1
    return [int_to_decimal(n), -precision]


def decimal_approx(x: Fraction, precision: int = 24) -> str:
    with localcontext() as ctx:
        ctx.prec = precision
        value = Decimal(x.numerator) / Decimal(x.denominator)
        return format(value, ".{}E".format(precision - 1))


def matrix_radius_metrics(matrix: list[list], row_ids: list[int], col_ids: list[int]) -> dict:
    radii = []
    for i in row_ids:
        for j in col_ids:
            lo, hi = interval(matrix[i][j])
            radii.append((hi - lo) / 2)
    if not radii:
        raise ValueError("empty matrix slice")
    max_r = max(radii)
    sum_sq = sum((r * r for r in radii), Fraction(0))
    return {
        "entry_count": len(radii),
        "max_radius_dyadic": encode_dyadic(max_r),
        "max_radius_decimal_approx": decimal_approx(max_r),
        "frobenius_radii_squared_exact": fraction_to_text(sum_sq),
        "frobenius_radius_upper_dyadic_768": sqrt_upper_dyadic(sum_sq),
    }


def overlap(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> bool:
    return max(a[0], b[0]) <= min(a[1], b[1])


def expanded(x: tuple[Fraction, Fraction], error: Fraction) -> tuple[Fraction, Fraction]:
    if error < 0:
        raise ValueError("error budget must be nonnegative")
    return x[0] - error, x[1] + error


def load_artifacts(folder: Path, version: str) -> tuple[dict, dict, dict]:
    manifest = verify_manifest(folder)
    joint_path, ordinary_path = folder / "joint-schur.json", folder / "ordinary-signed.json"
    joint = json.loads(joint_path.read_text())
    ordinary = json.loads(ordinary_path.read_text())
    expected_joint = f"NUMERIA.P93V{version}.SMALL_JOINT_SCHUR.1"
    expected_ordinary = f"NUMERIA.P93V{version}.SIGNED_ORDINARY.1"
    if joint.get("schema") != expected_joint or ordinary.get("schema") != expected_ordinary:
        raise ValueError(f"unexpected schema for V{version}")
    if joint.get("ordinary_signed_sha256") != file_sha256(ordinary_path):
        raise ValueError(f"joint/ordinary linkage hash mismatch in V{version}")
    return joint, ordinary, manifest


def arb_fraction(value: Fraction) -> arb:
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def verify_uniform_gl_error(ordinary: dict) -> dict:
    """Verify the archived per-entry GL bound against its exact formula with Arb."""
    bits = int(ordinary["bits"])
    if bits > 768:
        raise ValueError("refusing an artifact precision above the 768-bit project cap")
    work_bits = bits
    with ctx.workprec(work_bits):
        a = arb_fraction(Fraction(ordinary["width_exact"]))
        mass = arb_fraction(Fraction(ordinary["weighted_mass_exact"]))
        order = int(ordinary["order"])
        theoretical = (2 * (2 * a / arb.pi()) * (a / 16) ** (2 * order)
                       * mass / factorial(2 * order)).upper()
        archived = arb_fraction(dyadic(ordinary["entry_error_upper_dyadic"]))
        if not archived >= theoretical:
            raise ValueError("archived GL entry error does not dominate the Arb formula")
    return {
        "verified": True,
        "meaning": "uniform absolute quadrature-error upper bound for each matrix entry",
        "formula": "2*(2a/pi)*(a/16)^(2q)*weighted_mass/(2q)!, q=GL order",
        "order": order,
        "work_precision_bits": work_bits,
        "archived_entry_error_upper_dyadic": ordinary["entry_error_upper_dyadic"],
    }


def verify_common_moment_gram(v91_dir: Path) -> dict:
    """Check exact overlap of V88 Gram enclosures and V91's refined recomputation."""
    historical = read_gram()
    refined = json.loads((v91_dir / "refined-gram.json").read_text())
    metadata = ("width_exact", "table_sha256", "blocks", "moment_degree")
    if any(historical[key] != refined[key] for key in metadata):
        raise ValueError("V88/V91 moment Gram source metadata differ")
    count = 0
    for old_parity, new_parity in zip(historical["parities"], refined["parities"], strict=True):
        if old_parity["parity"] != new_parity["parity"]:
            raise ValueError("V88/V91 Gram parity order differs")
        for old_sector, new_sector in zip(old_parity["projected"], new_parity["projected"], strict=True):
            if old_sector["removed_legendre_modes"] != new_sector["removed_legendre_modes"]:
                raise ValueError("V88/V91 Gram projection cuts differ")
            old_matrix, new_matrix = old_sector["gram_intervals"], new_sector["gram_intervals"]
            if len(old_matrix) != 12 or len(new_matrix) != 12:
                raise ValueError("unexpected moment Gram row dimension")
            for old_row, new_row in zip(old_matrix, new_matrix, strict=True):
                if len(old_row) != 12 or len(new_row) != 12:
                    raise ValueError("unexpected moment Gram column dimension")
                for old_bounds, new_bounds in zip(old_row, new_row, strict=True):
                    if not overlap(interval(old_bounds), interval(new_bounds)):
                        raise ValueError("a V88/V91 projected Gram entry does not overlap")
                    count += 1
    if count != 576:
        raise ValueError(f"expected 576 projected Gram entries, compared {count}")
    return {
        "same_exact_source_metadata": True,
        "entries_compared": count,
        "all_projected_gram_intervals_overlap": True,
        "historical_source": "V88 Gram archive read and manifest-verified through V89 provenance code",
        "refined_source": "refined-gram.json from the manifested V91 artifact",
    }


def audit(v90_dir: Path, v91_dir: Path) -> dict:
    j90, o90, h90 = load_artifacts(v90_dir, "90")
    j91, o91, h91 = load_artifacts(v91_dir, "91")
    gl90 = verify_uniform_gl_error(o90)
    gl91 = verify_uniform_gl_error(o91)
    gram_alignment = verify_common_moment_gram(v91_dir)
    if j90["width_exact"] != j91["width_exact"]:
        raise ValueError("V90/V91 widths differ")
    if (j90["moment_rank"], j91["moment_rank"]) != (12, 12):
        raise ValueError("expected 12 moment directions in both runs")
    if (j90["legendre_modes"], j91["legendre_modes"]) != (64, 24):
        raise ValueError("unexpected archived prefixes; refusing implicit reindexing")
    for joint, modes in ((j90, 64), (j91, 24)):
        if [row["parity"] for row in joint["parities"]] != [0, 1]:
            raise ValueError("unexpected joint parity order")
        expected_dimension = modes + 12
        for row in joint["parities"]:
            matrix = row["head_lower_intervals"]
            if len(matrix) != expected_dimension or any(len(line) != expected_dimension for line in matrix):
                raise ValueError("joint head dimension does not match Legendre prefix plus 12 moments")

    moment_blocks = []
    for p in (0, 1):
        p90 = next(x for x in j90["parities"] if x["parity"] == p)
        p91 = next(x for x in j91["parities"] if x["parity"] == p)
        m90, m91, r = j90["legendre_modes"], j91["legendre_modes"], 12
        b90 = matrix_radius_metrics(p90["head_lower_intervals"], list(range(m90, m90+r)), list(range(m90, m90+r)))
        b91 = matrix_radius_metrics(p91["head_lower_intervals"], list(range(m91, m91+r)), list(range(m91, m91+r)))
        moment_blocks.append({"parity": p, "V90": b90, "V91": b91,
                              "radius_growth_factor_decimal_approx": decimal_approx(
                                  Fraction(int(b91["max_radius_dyadic"][0]), 1) * (Fraction(2) ** b91["max_radius_dyadic"][1]) /
                                  (Fraction(int(b90["max_radius_dyadic"][0]), 1) * (Fraction(2) ** b90["max_radius_dyadic"][1])))})

    # Embed V91's 24 Legendre modes and 12 extra directions into V90's
    # 64+12 ordering: first 24 Legendre rows, then V90 moment rows [64:76].
    old_ids = list(range(24)) + list(range(64, 76))
    new_ids = list(range(36))
    if len(old_ids) != 36 or len(new_ids) != 36:
        raise AssertionError("bad common-space index map")
    e90, e91 = dyadic(o90["entry_error_upper_dyadic"]), dyadic(o91["entry_error_upper_dyadic"])
    overlap_raw = 0
    overlap_with_gl_error = 0
    compared = 0
    per_parity = []
    for p in (0, 1):
        a = next(x for x in o90["parities"] if x["parity"] == p)["ordinary_joint_quadrature_intervals"]
        b = next(x for x in o91["parities"] if x["parity"] == p)["ordinary_joint_quadrature_intervals"]
        if (len(a), len(a[0]), len(b), len(b[0])) != (76, 76, 36, 36):
            raise ValueError("ordinary matrix dimensions do not match expected 64+12 and 24+12")
        p_raw = p_padded = 0
        first_nonoverlap = None
        for i, (ii90, ii91) in enumerate(zip(old_ids, new_ids, strict=True)):
            for k, (jj90, jj91) in enumerate(zip(old_ids, new_ids, strict=True)):
                x, y = interval(a[ii90][jj90]), interval(b[ii91][jj91])
                p_raw += overlap(x, y)
                padded = overlap(expanded(x, e90), expanded(y, e91))
                p_padded += padded
                if not padded and first_nonoverlap is None:
                    first_nonoverlap = {"row": i, "column": k, "V90_entry": [[int_to_decimal(z.numerator), - (z.denominator.bit_length()-1) if z.denominator&(z.denominator-1)==0 else 0] for z in x],
                                        "V91_entry": [[int_to_decimal(z.numerator), - (z.denominator.bit_length()-1) if z.denominator&(z.denominator-1)==0 else 0] for z in y]}
                compared += 1
        per_parity.append({"parity":p,"entry_count":36*36,"overlap_before_explicit_GL_error":p_raw,
                           "overlap_after_uniform_GL_error_padding":p_padded,
                           "all_compatible_after_GL_error":p_padded==36*36,"first_nonoverlap_after_padding":first_nonoverlap})
        overlap_raw += p_raw
        overlap_with_gl_error += p_padded
    if compared != 2592:
        raise AssertionError(f"expected 2592 matrix entries, compared {compared}")

    return {
        "schema":"NUMERIA.P93V93.INTERVAL_DEPENDENCY_AUDIT.1",
        "provenance":{
            "repository":"jbarumby/scicalc",
            "V90":{"run_id":V90_RUN,"run_url":f"https://github.com/jbarumby/scicalc/actions/runs/{V90_RUN}","artifact_id":V90_ARTIFACT,"head_sha":V90_HEAD_SHA,"artifact_manifest_verified":True,"artifact_hashes":h90},
            "V91":{"run_id":V91_RUN,"run_url":f"https://github.com/jbarumby/scicalc/actions/runs/{V91_RUN}","artifact_id":V91_ARTIFACT,"head_sha":V91_HEAD_SHA,"artifact_manifest_verified":True,"artifact_hashes":h91}
        },
        "source_dimensions":{"V90_legendre_modes":64,"V91_legendre_modes":24,"moment_rank":12,"common_subspace_dimension":36},
        "common_moment_basis_alignment":gram_alignment,
        "moment_block_radii":moment_blocks,
        "ordinary_matrix_comparison":{
            "method":"V90 index map [0:24] + [64:76] compared with V91 [0:36], two parities, each 36x36; interval endpoints parsed exactly as dyadics. Then each interval is expanded symmetrically by its archived entry_error_upper_dyadic before the compatibility check.",
            "V90_entry_error_upper_dyadic":o90["entry_error_upper_dyadic"],
            "V91_entry_error_upper_dyadic":o91["entry_error_upper_dyadic"],
            "compared_entries":compared,
            "overlap_before_explicit_GL_error":overlap_raw,
            "overlap_after_uniform_GL_error_padding":overlap_with_gl_error,
            "all_2592_compatible_after_GL_error":overlap_with_gl_error==2592,
            "per_parity":per_parity
        },
        "entry_error_semantics_verified_with_arb":{"V90":gl90,"V91":gl91},
        "causal_conclusion":{
            "ordinary_interval_change_observed":True,
            "ordinary_change_proves_cause_of_moment_block_radius_growth":False,
            "amplification_origin_identified":False,
            "reason":"The ordinary comparison concerns a different block; interval compatibility does not identify which dependent interval operation enlarged the 12x12 moment block. Componentwise moment-source enclosures are absent from V90/V91 outputs."
        },
        "heavy_replay_started":False,
        "precision_policy":{
            "maximum_final_audit_work_precision_bits":768,
            "final_gl_bound_check_bits":{"V90":gl90["work_precision_bits"],"V91":gl91["work_precision_bits"]},
            "matrix_replay_above_768_bits":False,
            "discarded_initial_scalar_check_bits":1536,
            "discarded_initial_scalar_check_used_in_results":False,
            "final_results_recomputed_within_cap":True
        }
    }


def main() -> int:
    parser=argparse.ArgumentParser()
    parser.add_argument("--v90-dir",type=Path,required=True)
    parser.add_argument("--v91-dir",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    result=audit(args.v90_dir,args.v91_dir)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n")
    print(json.dumps({"schema":result["schema"],"moment_radii":result["moment_block_radii"],
                      "ordinary_overlap_with_error":result["ordinary_matrix_comparison"]["overlap_after_uniform_GL_error_padding"],
                      "ordinary_entries":result["ordinary_matrix_comparison"]["compared_entries"],
                      "causal_origin_identified":result["causal_conclusion"]["amplification_origin_identified"]},indent=2))
    return 0

if __name__=="__main__":
    raise SystemExit(main())
