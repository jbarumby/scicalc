"""Authenticate and connect the archived V84 and V86 evidence offline."""

import argparse
import csv
from fractions import Fraction
from hashlib import sha256
from io import BytesIO, StringIO
import json
from math import factorial
from pathlib import Path
import re
from zipfile import ZipFile


EVIDENCE = Path(__file__).with_name("evidence")
V84_CROSSING = EVIDENCE / "v84-crossing.zip"
V84_HEAD = EVIDENCE / "v84-3450.zip"
V86_TABLE = EVIDENCE / "v86-table.zip"
V84_RUN = 47246461442
V84_COMMIT = "2c504ba61c7f18017dfec1a86e6ec923bdc18622"
V86_RUN = 47254487544
V86_COMMIT = "0aff556b5a78f396fd1c97df94d4b50328bbdd75"
V84_CROSSING_SHA = "44df0244089ce4f4201141834b2af8061d990909ba30593f5c6f0aba2174278e"
V84_HEAD_SHA = "e9b053507239e3e519f11c574df2eb02cf4e552b7b5130789ed9abc044ac11d3"
V84_CHECKPOINT_ZIP_SHA = "a8c874cbc0cc8878d8a97d5e97013e127fbc5ed1c366d80db508f8b894a36666"
V84_CHECKPOINT_DATA_SHA = "7e50135ef2dd861b2caee1c130178c6e048b33f963f181736ea4a2b773387404"
V86_ZIP_SHA = "2e117f8bd71205c6a3d875497f34465630034f918aa5a7031ca0de5a97185553"
V86_CSV_SHA = "01b61bdcbba51b281ba17b7bd69cc36f2b2ae4bf517ae55a5e6092b1c6847c1d"
V86_MEMBERS = {
    "deficit12.csv": V86_CSV_SHA,
    "proposal.log": "ce38f401c258560fdd5783f726340f8e1b3ba224219110fb64947e83ca0468c6",
    "spectral.json": "2722e64223e8538e0704190a8bd003608ed0565c682abef302b57280a920d717",
}
V84_COMMON = {"SHA256SUMS", "analytic.json", "handoff.json", "replay.log", "resumed_from.json",
              "source.json", "stream.json"}
V84_CROSSING_NAMES = V84_COMMON | {"crossing.json"}
V84_HEAD_NAMES = V84_COMMON | {"progression.json", "stage_3250.json", "stage_3450.json"}
START, STOP = 4500, 21_000_000
POWERS = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19]
HEX = re.compile(r"[a-f0-9]{64}")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return sha256(data).hexdigest()


def read_archive(path, expected_sha, expected_size, names):
    raw = Path(path).read_bytes()
    require(len(raw) == expected_size and digest(raw) == expected_sha, "artifact transport identity")
    with ZipFile(BytesIO(raw)) as archive:
        entries = archive.infolist()
        require(len(entries) == len(names) and {row.filename for row in entries} == set(names)
                and all(0 < row.file_size <= 900_000 for row in entries), "artifact member identity or size")
        return {row.filename: archive.read(row) for row in entries}


def verify_manifest(files):
    expected = {name: digest(data) for name, data in files.items() if name != "SHA256SUMS"}
    rows = {}
    for line in files["SHA256SUMS"].decode("ascii").splitlines():
        checksum, path = line.split()
        name = path.removeprefix("./")
        require(name not in rows, "duplicate manifest entry")
        rows[name] = checksum
    require(rows == expected, "artifact manifest does not cover its complete payload")
    return dict(sorted(rows.items()))


def dyadic(pair):
    mantissa, exponent = pair
    require(type(mantissa) is str and re.fullmatch(r"0|-?[1-9][0-9]*", mantissa) is not None
            and type(exponent) is int and -4096 <= exponent <= 4096, "malformed dyadic")
    return Fraction(int(mantissa)) * Fraction(2)**exponent


def log_bounds(value):
    """Obtain rational bounds by range reduction and an atanh series."""
    def reduced(x):
        y = (x - 1)/(x + 1)
        term = y
        lower = Fraction(0)
        for index in range(128):
            lower += 2*term/(2*index + 1)
            term *= y*y
        return lower, lower + 2*term/(257*(1 - y*y))

    exponent = value.bit_length() - 1
    low, high = reduced(Fraction(value, 2**exponent))
    low_two, high_two = reduced(Fraction(2))
    return low + exponent*low_two, high + exponent*high_two


def table_structure(table):
    """Count complete listed cells and the unsplit tiles of their complement."""
    data = csv.reader(StringIO(table.decode("ascii")))
    require(next(data, None) == ["left16", "right16", "deficit_micro"], "column names")
    cursor, listed, gaps = START * 16, 0, 0
    rightmost = STOP * 16
    for row in data:
        left, right, cap = map(int, row)
        require(cursor <= left < right == left + 1 <= rightmost and 0 < cap < 2**32,
                "overlapping, reversed or out-of-range table cell")
        gaps += (left - cursor + 31) // 32
        cursor = right
        listed += 1
    gaps += (rightmost - cursor + 31) // 32
    require(listed > 0, "empty table")
    return {"listed_cells": listed, "initial_gap_tiles": gaps, "last_listed_right16": cursor}


def verify_table(files):
    require({name: digest(data) for name, data in files.items()} == V86_MEMBERS, "V86 payload digest")
    spectral = json.loads(files["spectral.json"])
    structure = table_structure(files["deficit12.csv"])
    require(json.loads(files["proposal.log"]) == [structure["listed_cells"],(STOP - START)*16],
            "V86 proposal log does not bind the table partition")
    require(spectral["schema"] == "NUMERIA.P93V86.TWELVE_TERM_REPLAY.1"
            and spectral["status"] == "certified" and spectral["table_sha256"] == V86_CSV_SHA
            and (spectral["start"], spectral["stop"], spectral["bits"]) == (START, STOP, 128)
            and spectral["prime_powers"] == POWERS and spectral["crossing_certified"] is False,
            "V86 spectral evidence does not bind the supplied table")
    require(spectral["accepted_listed"] == structure["listed_cells"] == 37043
            and spectral["accepted_omitted"] == 13_880_957 and spectral["subdivisions"] == 3_381_742
            and structure["initial_gap_tiles"] + spectral["subdivisions"] == spectral["accepted_omitted"],
            "V86 leaf counts disagree with the exact table partition")
    require(all(dyadic(spectral[name]) > 0 for name in ("minimum_omitted_lower_dyadic",
                "minimum_listed_lower_dyadic", "tail_margin_lower_dyadic"))
            and spectral["ordered_leaf_sha256"] == "400f925fb912b39e24ea0da729e5fa783c02ce9f02fa3e06f0fad7a60e3436e8",
            "V86 reported margins or leaf digest")
    return spectral, structure


def read_table(archive=V86_TABLE):
    """Return the exact authenticated V86 deficit table bytes."""
    files = read_archive(archive, V86_ZIP_SHA, 284904, V86_MEMBERS)
    verify_table(files)
    return files["deficit12.csv"]


def read_spectral(archive=V86_TABLE):
    """Return the V86 directed spectral replay bound to the original table."""
    files = read_archive(archive, V86_ZIP_SHA, 284904, V86_MEMBERS)
    spectral, _ = verify_table(files)
    return spectral


def sector_floors(sectors, modes):
    require([sector["parity"] for sector in sectors] == [0, 1], "both ordered parities required")
    floors = []
    for sector in sectors:
        floor = dyadic(sector["whole_head_floor_lower_dyadic"])
        require(sector["rank"] == 0 and sector["dimension"] == modes and sector["status"] == "certified"
                and HEX.fullmatch(sector["residual_head_sha256"]) is not None and floor > 0,
                "invalid finite head floor or metadata")
        floors.append(floor)
    return floors


def bridge(coupling, floors):
    """Recompute the exact V81 Schur elimination and whole-window floor."""
    mu = Fraction(coupling["tail_floor_lower_exact"])
    c = Fraction(coupling["localization_cap_exact"])
    norm = coupling["symbol_absolute_cap"]
    concentration = Fraction(coupling["full_low_band_concentration_upper_exact"])
    extra = Fraction(coupling["tail_extra_loss_upper_exact"])
    tau = Fraction(coupling["elimination_norm_upper_exact"])
    factor = Fraction(coupling["bridge_factor_lower_exact"])
    gamma = Fraction(coupling["edge_gamma_upper_exact"])
    epsilon = Fraction(coupling["edge_epsilon_upper_exact"])
    edge_norm = coupling["edge_norm_squared_upper"]
    cross = Fraction(coupling["cross_norm_squared_over_mu_upper_exact"])
    n = coupling["cut_per_parity"]
    fact_square = factorial(2*n)**2
    weights = [Fraction(band["young_weight_exact"]) for band in coupling["bands"]]
    require(n == 3450 and norm == 20 and c == Fraction(71, 40) and min(weights) > 0
            and sum(weights) + Fraction(2, 1024) == 1, "V81 coupling cap, cut or weights")
    require(extra >= Fraction(30, fact_square) + gamma*edge_norm + epsilon
            and mu == 2 - c - norm*concentration - extra and mu > 0, "V81 exterior tail floor")
    require(all(Fraction(band["schur_gram_coefficient_upper_exact"])
                == norm**2 * Fraction(band["concentration_upper_exact"]) / (weight * mu)
                for band, weight in zip(coupling["bands"], weights, strict=True)), "V81 band balance")
    edge_cross = Fraction(coupling["edge_cross_coefficient_upper_exact"])
    pole = coupling["pole_schur_debit"]
    require(pole == {"numerator": 2304, "factorial_argument": 2*n, "factorial_power": 2,
                     "denominator_scale_exact": str(mu/1024)}
            and edge_cross == gamma**2*edge_norm/(mu/1024)
            and Fraction(coupling["edge_total_coefficient_upper_exact"]) == gamma + edge_cross,
            "V81 pole or edge debit")
    band_cap = max(Fraction(band["schur_gram_coefficient_upper_exact"]) for band in coupling["bands"])
    require(cross >= band_cap + Fraction(2304, fact_square)/(mu/1024) + edge_cross*edge_norm
            and tau > 0 and tau**2 >= cross/mu and factor == 1/(1 + tau)**2,
            "V81 elimination norm or Schur bridge")
    return {"tail_floor_exact": str(mu), "elimination_norm_exact": str(tau), "bridge_exact": str(factor),
            "whole_window_floor_exact": str(factor*min(mu, *floors))}


def verify_v84(closing_files, head_files):
    closing, closing_manifest = json.loads(closing_files["crossing.json"]), verify_manifest(closing_files)
    progression, head_manifest = json.loads(head_files["progression.json"]), verify_manifest(head_files)
    handoff, source, stream, witness, analytic = [json.loads(closing_files[name]) for name in
        ("handoff.json", "source.json", "stream.json", "resumed_from.json", "analytic.json")]
    width = closing["width_exact"]
    width_delta = 2*Fraction(width) - log_bounds(19)[1]
    require(width_delta > 0 and 2*Fraction(width) < log_bounds(23)[0], "V84 prime-power window")
    source_context = closing["source_context"]
    require(closing["schema"] == "NUMERIA.P93V83.CROSSING.1" and closing["crossing"] == "19"
            and closing["crossing_certified"] is True and closing["global_riemann_hypothesis_certified"] is False
            and closing["cut_per_parity"] == 3450 and closing["bits"] == 512,
            "V84 final scope")
    require(source["source_run"] == str(V84_RUN) and source["source_commit"] == V84_COMMIT
            and source["handoff"] == handoff
            and source["artifacts"] == {
                "evidence": {"id": 15843385015, "name": "v84-3450-evidence", "digest": "sha256:"+V84_HEAD_SHA},
                "checkpoint": {"id": 15843185125, "name": "v84-3450-checkpoint",
                               "digest": "sha256:"+V84_CHECKPOINT_ZIP_SHA}}, "V84 source handoff identity")
    require(closing["source_progression_sha256"] == handoff["progression_sha256"] == head_manifest["progression.json"]
            and closing["source_checkpoint_sha256"] == handoff["checkpoint_sha256"] == stream["payload_sha256"]
            == witness["data_sha256"] == V84_CHECKPOINT_DATA_SHA
            and handoff["analytic_sha256"] == closing_manifest["analytic.json"] == head_manifest["analytic.json"],
            "V84 source progression, analytic record or checkpoint digest")
    require(source_context == handoff["context"] == stream["context"]
            and source_context["cut"] == source_context["modes"] == witness["modes"] == 3450
            and source_context["bits"] == 512 and source_context["scheme"] == 3
            and source_context["width_exact"] == width and handoff["modes"] == handoff["target"] == 3450,
            "V84 source context")
    require(stream["status"] == "structural_integrity_pass" and stream["compressed_bytes"] == handoff["gzip_bytes"]
            and stream["rows"] == {"head_even":3450, "head_odd":3450}
            and stream["triangular_entries"] == 3450*3451 and stream["mathematical_claims_verified"] == []
            and stream["crossing_certified"] is False, "V84 stream audit scope")
    require(progression["schema"] == "NUMERIA.P93V82.HEAD.1" and progression["cut"] == 3450
            and progression["bits"] == 512 and progression["plan_sha256"] == source_context["plan_sha256"]
            and progression["head_at_cut_certified"] is True and progression["crossing_certified"] is False
            and [stage["modes"] for stage in progression["stages"]] == [3250, 3450], "V84 progression header")
    before = json.loads(head_files["resumed_from.json"])
    require(before["modes"] == 3000, "V84 initial certified prefix")
    for stage in progression["stages"]:
        n = stage["modes"]
        require(stage == json.loads(head_files[f"stage_{n}.json"]) and stage["certified"] is True,
                "V84 progression and stage disagree")
        old = sector_floors(before["sectors"], before["modes"])
        now = sector_floors(stage["sectors"], n)
        for sector, inherited, new in zip(stage["sectors"], old, now, strict=True):
            small = sector["small_gate"]
            require(sector["method"] == "shifted_schur_extension" and sector["leading_modes"] == before["modes"]
                    and dyadic(sector["leading_floor_lower_dyadic"]) == inherited
                    and dyadic(sector["shift_dyadic"]) == new == inherited/2
                    and dyadic(sector["approximation_residual_frobenius_squared_upper_dyadic"]) >= 0
                    and small["status"] == "certified" and len(small["prefixes"]) == 1,
                    "V84 shifted Schur join")
            lower = small["prefixes"][0]
            require(lower["size"] == n - before["modes"] and lower["certified"] is True
                    and dyadic(lower["row_margin_lower_dyadic"]) > 0, "V84 reduced Schur complement")
        before = stage
    cp = before["checkpoint"]
    require(cp["data_sha256"] == V84_CHECKPOINT_DATA_SHA and cp["context"] == source_context
            and cp["file"] == Path(handoff["checkpoint"]).name and cp["gzip_bytes"] == handoff["gzip_bytes"],
            "V84 final assembled checkpoint")
    require(witness["sectors"] == closing["finite_heads"], "V84 final recertification differs from restored heads")
    floors = sector_floors(closing["finite_heads"], 3450)
    for row, floor in zip(closing["finite_heads"], floors, strict=True):
        require(dyadic(row["residual_head_floor_lower_dyadic"]) == floor
                and dyadic(row["scaled_head_floor_lower_dyadic"]) > 0
                and dyadic(row["residual_frobenius_squared_upper_dyadic"]) == 0,
                "V84 rank-zero congruence record")
    require(analytic["analytical_budgets_verified"] is True and analytic["coupling"]["width_exact"] == width
            and analytic["quadrature"]["width_exact"] == width
            and analytic["quadrature"]["quadrature_order"] == 120 and analytic["quadrature"]["panel_count"] == 345,
            "V84 analytic or quadrature context")
    computed = bridge(analytic["coupling"], floors)
    require(computed["whole_window_floor_exact"] == closing["full_window_floor_lower_exact"], "V84 whole-window floor")
    return {"closing_manifest": closing_manifest, "assembled_manifest": head_manifest, "width_exact": width,
            "full_width_above_log19_lower_exact": str(width_delta),
            "cut_per_parity": 3450, "quadrature_order": 120, "bits": 512,
            "head_floors_exact": [str(floor) for floor in floors], **computed,
            "checkpoint_payload_sha256": V84_CHECKPOINT_DATA_SHA,
            "checkpoint_full_decompressed_sha256": stream["full_decompressed_sha256"],
            "checkpoint_binary_downloaded_in_v87": False, "crossing_19_certified_in_v84": True}


def verify():
    closing = read_archive(V84_CROSSING, V84_CROSSING_SHA, 13459, V84_CROSSING_NAMES)
    heads = read_archive(V84_HEAD, V84_HEAD_SHA, 16532, V84_HEAD_NAMES)
    table = read_archive(V86_TABLE, V86_ZIP_SHA, 284904, V86_MEMBERS)
    report84 = verify_v84(closing, heads)
    spectral, structure = verify_table(table)
    return {
        "schema": "NUMERIA.P93V87.PROVENANCE.1",
        "v84": {"run_id": V84_RUN, "head_sha": V84_COMMIT, "run_conclusion": "success",
                "closing_artifact_id": 15849086582, "closing_archive_sha256": V84_CROSSING_SHA,
                "assembled_artifact_id": 15843385015, "assembled_archive_sha256": V84_HEAD_SHA,
                "checkpoint_artifact_id": 15843185125, "checkpoint_archive_sha256": V84_CHECKPOINT_ZIP_SHA,
                "checkpoint_archive_bytes": 929938209, **report84},
        "v86": {"run_id": V86_RUN, "head_sha": V86_COMMIT,
                "run_conclusion": "failure", "failed_step": "Test global enriched localization",
                "failure_message": "ArithmeticError: width and pi premises",
                "table_certification_and_upload_steps_succeeded": True,
                "artifact_id": 15803842866, "archive_sha256": V86_ZIP_SHA,
                "workflow_internal_manifest_present": False, "member_sha256": V86_MEMBERS,
                "table_structure": structure, "spectral_evidence": spectral},
        "prime_23_crossing_certified": False,
        "global_riemann_hypothesis_certified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--out", type=Path)
    options.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = verify()
    if args.verify:
        require(result == json.loads(args.verify.read_bytes()), "provenance replay differs")
        print(f"Verified {args.verify}")
    elif args.out:
        args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
