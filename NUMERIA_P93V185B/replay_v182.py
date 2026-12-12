"""Authenticate V182 and independently check its C/D boxes and conditional Schur."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

from flint import ctx, fmpz_mat

from NUMERIA_P93V183.assembly import (
    RESPONSES, historical_scalar_report, metric, metric_report,
)
from NUMERIA_P93V183.audit import (
    authenticate_zip, digest, file_hash, reconstruct_partition, report_chain,
)
from NUMERIA_P93V183.consolidate import unique_json
from NUMERIA_P93V183.schur import (
    CANDIDATE_SHIFT, HISTORIC_SHIFT, _ball, _dyadic, _identity, _positive_floor,
    _sym, lattice_matrix,
)
from NUMERIA_P93V185B.chain import check_report_coverage

ROOT = Path(__file__).resolve().parents[1]
BITS = 768
SCALE = 1 << BITS
ZIP_SHA = "a1014e7a55be84050e3ebe2519d4bc2a64d13beb729f04ad078f65624553a1c3"
ZIP_SIZE = 24041102
MEMBER_SHA = {
    "final/ledger.json": "148b35ac6d1dccdec11be264ff794723b957f6d9c783d67aa9014ac42d57050d",
    "final/sum-CD.json.gz": "9195df2f6f447111cb6a128a98a89b8e60833c2b30d64ac137a4056c8bf36f3e",
    "final/band1_partial-CD.json.gz": "e3a3eabe3087973894a4f6cf58feb92ab50154436e210d84af505c25e772095e",
}
R_SHA = "b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed"
PRIOR_SUM_SHA = "c7366c8b9c6faab710cdf55b26ff974e02e4b71b8a40778d07a08d6e15418a71"
OLDER_SUM_SHA = "768493de5f8493f6d785077df0b49c7e12a28c53e21e82586af6c39fd0fe8cce"
V142_LEDGER_SHA = "3d07a175c1a299310e11f86b11dab93dd69a22bda1c3ef858efff365c18decda"
CHECKPOINTS = {
    "NUMERIA_P93V182_CHECKPOINTS_110_112.zip": "da48ec34930be71c0217fba0fe11f792a87ebf67a6b8547c1d33c8e112476b43",
    "NUMERIA_P93V182_CHECKPOINTS_113_114.zip": "d6ac51443239b1d20b1f44cf3f15e68050104bdd60a872c1b845545d9cd42c88",
}
GAMMA = Fraction(999999, 1000000)
EDGE = Fraction(1, 10**11)
BETA = Fraction(1, 10**214)


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def document(bundle, name):
    with bundle.open(name) as stream:
        if name.endswith(".gz"):
            with gzip.GzipFile(fileobj=stream) as plain:
                return json.load(plain, object_pairs_hook=unique_json)
        return json.load(stream, object_pairs_hook=unique_json)


def matrix_metrics(rows, size, *, symmetric=False):
    require(len(rows) == size and all(len(row) == 50 for row in rows), "invalid C/D shape")
    width = norm_squared = 0
    for i, row in enumerate(rows):
        for j, pair in enumerate(row):
            require(isinstance(pair, list) and len(pair) == 2
                    and all(type(n) is str and str(int(n)) == n for n in pair),
                    "noncanonical interval endpoints")
            lo, hi = map(int, pair)
            require(lo <= hi, "reversed C/D interval")
            if symmetric:
                require(pair == rows[j][i], "inconsistent D symmetry")
            width = max(width, hi-lo)
            norm_squared += max(abs(lo), abs(hi))**2
    return {"width_exact": str(Fraction(width, SCALE)),
            "frobenius_squared_upper_exact": str(Fraction(norm_squared, SCALE**2))}


def validate_blocks(package, expected_metrics):
    keys = {"0_C", "0_D", "1_C", "1_D"}
    require(set(package["blocks"]) == set(expected_metrics) == keys, "invalid parity/block keys")
    actual = {k: matrix_metrics(package["blocks"][k], 612 if k.endswith("_C") else 50,
                               symmetric=k.endswith("_D")) for k in sorted(keys)}
    require(actual == expected_metrics, "archived and independently computed exact metrics differ")
    return actual


def validate_metadata(bundle, total, increment, ledger, root):
    increment_ids = list(range(110, 115))
    parent_history = report_chain(root)
    partition = reconstruct_partition()
    require(total["schema"] == ledger["schema"] == "NUMERIA.P93V182.CD_SUM.1"
            and increment["schema"] == "NUMERIA.P93V182.CD_BAND1_PARTIAL.1",
            "wrong archive schemas")
    require(total["source_R_sha256"] == increment["source_R_sha256"] == R_SHA
            and total["coordinates"] == "diag(R,I); C=R^T B; D unchanged",
            "unguarded basis change")
    require(all(ledger.get(k) == v for k, v in total.items() if k != "blocks"), "ledger mismatch")
    require(total["panels"] == partition["assembled_reported"] and total["missing_ids"] == []
            and total["analytic_omission_ids_conditional"] == partition["analytic_omission_conditional"]
            and total["localized_omission_ids_conditional"] == partition["localized_omission_conditional"],
            "different panel partition")
    require(ledger["sum_sha256"] == MEMBER_SHA["final/sum-CD.json.gz"]
            and ledger["band1_partial_sha256"] == MEMBER_SHA["final/band1_partial-CD.json.gz"]
            and total["prior_CD_sum_sha256"] == parent_history[-2]["sum_sha256"] == PRIOR_SUM_SHA
            and parent_history[-3]["sum_sha256"] == OLDER_SUM_SHA,
            "wrong cumulative lineage")
    ancestry = {row["version"]: row["ledger_sha256"] for row in parent_history[:-1]}
    ancestry.update({142: V142_LEDGER_SHA,
                     143: "06e22bbeeb957c43a4cc48df4310bdd9a5859cdf8d55b8cc8ff98a04e5dcdf7a"})
    require(all(total[f"prior_V{version}_ledger_sha256"] == pin for version, pin in ancestry.items()),
            "a historical ledger reference disagrees")
    pins = check_report_coverage(root)
    require(pins[-1]["panels"] == increment["panels"] == increment_ids
            and pins[-1]["sha256"] == ledger["band1_partial_sha256"],
            "invalid increment identity")
    require(increment["head650_release"] is False and all(total[k] is False for k in (
        "head650_release", "regular_coverage_complete", "candidate_quadrature_replayed",
        "crossing_certified", "RH_certified",
    )), "unchecked release claim")
    require(increment["groups"] == ledger["groups"] and len(ledger["groups"]) == 15, "group identity")
    for group, (panel, start) in zip(ledger["groups"],
                                      ((p, s) for p in increment_ids for s in (0, 24, 48)), strict=True):
        ident = f"p{panel}-g{start:02d}"
        log = bundle.read(f"{ident}.log").decode("ascii").split()
        require(group["panel"] == panel and group["start"] == start and group["stop"] == start+24
                and group["path"] == f"{ident}.json.gz"
                and log[:4] == ["completed", str(panel), str(start), group["sha256"]],
                "wrong checkpoint group identity")
    require(document(bundle, "checkpoint-archives.json") == CHECKPOINTS, "checkpoint pins disagree")
    return len(ancestry)


def canonical_gzip(record):
    body = (json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()
    output = BytesIO()
    with gzip.GzipFile(filename="", mode="wb", compresslevel=3, mtime=0, fileobj=output) as stream:
        stream.write(body)
    return output.getvalue()


def combine_endpoints(lhs, rhs, sign):
    """Combine same-direction endpoints from two authenticated sums."""
    return {
        key: [
            [[str(int(x)+sign*int(y)) for x,y in zip(lpair, rpair, strict=True)]
             for lpair,rpair in zip(lrow, rrow, strict=True)]
            for lrow,rrow in zip(lhs[key], rhs[key], strict=True)
        ]
        for key in lhs
    }


def recover_v181(total, increment, archived_total):
    """Undo endpoint addition, authenticate V181 against its prior public pin,
    then replay forward from the admitted bytes.
    """
    new_metadata = {
        "all_non_omitted_regular_panels_assembled", "discrete_panel_accounting_complete",
        "last_six_bands_conditionally_accounted", "prior_V181_ledger_sha256", "blocks",
    }
    candidate = {key: value for key, value in total.items() if key not in new_metadata}
    new_panels = increment["panels"]
    candidate.update(
        schema="NUMERIA.P93V181.CD_SUM.1",
        prior_CD_sum_sha256=OLDER_SUM_SHA,
        panels=[p for p in total["panels"] if p not in new_panels],
        missing_ids=new_panels,
        remaining_nodes=144*len(new_panels),
        blocks=combine_endpoints(total["blocks"], increment["blocks"], -1),
    )
    require(len(candidate["panels"]) == 243, "expected V181 panel count")
    raw = canonical_gzip(candidate)
    require(sha256(raw).hexdigest() == PRIOR_SUM_SHA, "reconstructed V181 fails historical SHA-256")
    admitted = json.loads(gzip.decompress(raw), object_pairs_hook=unique_json)
    prior_metrics = {k: matrix_metrics(rows, 612 if k.endswith("_C") else 50, symmetric=k.endswith("_D"))
                     for k, rows in admitted["blocks"].items()}
    forward = combine_endpoints(admitted["blocks"], increment["blocks"], 1)
    require(forward == total["blocks"], "forward addition changed a V182 endpoint")
    report = {**total, "blocks": forward}
    require(canonical_gzip(report) == archived_total, "forward result differs from original V182 gzip")
    return raw, prior_metrics


def exact_center_gram(rows):
    """Outward C^T C on the 768-bit lattice using integer products."""
    n, m = len(rows), len(rows[0])
    mids, radii = [], []
    for row in rows:
        for lo, hi in row:
            a, b = int(lo), int(hi)
            mids.append(a+b)
            radii.append(b-a)
    center = fmpz_mat(n, m, mids)
    absolute_center = fmpz_mat(n, m, list(map(abs, mids)))
    radius = fmpz_mat(n, m, radii)
    numerator = center.transpose()*center
    mixed = absolute_center.transpose()*radius
    error = mixed+mixed.transpose()+radius.transpose()*radius
    denominator = 4*SCALE
    return [[(int(numerator[i,j]-error[i,j])//denominator,
              -((-int(numerator[i,j]+error[i,j]))//denominator))
             for j in range(m)] for i in range(m)]


def evaluate_schur(total, metrics, omission):
    """Conditional on the historical leading bound, basis, and loss estimates."""
    geometry = metric_report()
    scalar_rows = historical_scalar_report(geometry)["sectors"]
    sources = json.loads(RESPONSES.read_text(encoding="utf-8"))["geometry"]
    debit = omission+EDGE+BETA
    results = []
    with ctx.workprec(BITS):
        for p in (0, 1):
            c_key, d_key = f"{p}_C", f"{p}_D"
            C = lattice_matrix(total["blocks"][c_key])
            D = lattice_matrix(total["blocks"][d_key])
            j = lattice_matrix(sources[p]["J_intervals_lattice"])
            G, _, _ = metric(j)
            scalar = _ball(scalar_rows[p]["scalar_coefficient_if_same_operator_exact"])
            term = _sym(D+scalar*G)
            ctc = _sym(C.transpose()*C)
            integer_ctc = lattice_matrix(exact_center_gram(total["blocks"][c_key]))
            require(all(ctc[i,j].overlaps(integer_ctc[i,j]) for i in range(50) for j in range(50)),
                    "Arb and integer C Gram enclosures disagree")
            shifts = []
            for h in (HISTORIC_SHIFT, CANDIDATE_SHIFT):
                delta = h+debit
                require(delta < GAMMA, "shift exceeds conditional upper-left bound")
                candidate = _sym(term-_ball(delta)*_identity(50)-ctc/_ball(GAMMA-delta))
                bound, method = _positive_floor(candidate)
                exact_candidate = _sym(term-_ball(delta)*_identity(50)-integer_ctc/_ball(GAMMA-delta))
                exact_bound, exact_method = _positive_floor(exact_candidate)
                shifts.append({"coordinate_shift_exact": str(h), "method": method,
                               "positive": bool(bound is not None and bound>0),
                               "schur_lower_dyadic": _dyadic(bound) if bound is not None else None,
                               "exact_integer_gram_method": exact_method,
                               "exact_integer_gram_schur_lower_dyadic":
                                   _dyadic(exact_bound) if exact_bound is not None else None})
            wc = Fraction(metrics[c_key]["width_exact"])
            wd = Fraction(metrics[d_key]["width_exact"])
            results.append({"parity": p, "tests": shifts,
                            "box_only_joint_midpoint_error_upper_exact": str(Fraction(175, 2)*wc+25*wd)})
    return results


def audit(path, root=ROOT):
    require(path.stat().st_size == ZIP_SIZE and file_hash(path) == ZIP_SHA, "V182 archive digest or size")
    checked = authenticate_zip(path, 30)
    with ZipFile(path) as bundle:
        # Pin the three primary files separately from the archive's own manifest.
        for name, pin in MEMBER_SHA.items():
            with bundle.open(name) as stream:
                require(digest(stream) == pin, f"independent public digest for {name}")
        ledger = document(bundle, "final/ledger.json")
        total = document(bundle, "final/sum-CD.json.gz")
        increment = document(bundle, "final/band1_partial-CD.json.gz")
        count = validate_metadata(bundle, total, increment, ledger, root)
        metrics = validate_blocks(total, ledger["total_metrics"])
        incremental_metrics = validate_blocks(increment, ledger["new_metrics"])
        omission = Fraction(ledger["omission_debit_strict_upper"])
        require(omission == Fraction(1, 10**8), "historical omission budget")
        recovered, prior_metrics = recover_v181(total, increment, bundle.read("final/sum-CD.json.gz"))
        results = evaluate_schur(total, metrics, omission)
    return {
        "source_archive_sha256": ZIP_SHA,
        "source_archive_bytes": ZIP_SIZE,
        "members_authenticated": len(checked),
        "published_member_sha256": MEMBER_SHA,
        "prior_published_ledger_digests_matched": count,
        "source_R_sha256": R_SHA,
        "source_R_bytes_authenticated": False,
        "panels_discrete_assigned": {"assembled": 248, "analytic_omission_conditional": 95,
                                     "localized_omission_conditional": 6, "pending": 0},
        "entries_checked_per_sum": 66200,
        "checkpoint_logs_matched": 15,
        "checkpoint_payloads_replayed": 0,
        "historical_additions_replayed": 1,
        "historical_addition_interval_entries": 66200,
        "historical_addition_integer_endpoints": 132400,
        "v181_recovered_sha256": PRIOR_SUM_SHA,
        "v181_recovered_size_bytes": len(recovered),
        "v181_recovered_metrics": prior_metrics,
        "v182_forward_result_matches_gzip_bytes": True,
        "total_metrics": metrics,
        "increment_metrics": incremental_metrics,
        "arb_bits": BITS,
        "preconditioned_upper_left_floor_assumed_exact": str(GAMMA),
        "one_time_coordinate_debits_conditional": {"omission": str(omission), "edge": str(EDGE), "beta": str(BETA)},
        "conditional_schur_tests": results,
        "conditional_on": [
            "V122 proves the stated upper-left floor for the same V97 head and exact V182 R",
            "V116 geometry matches the published V126 J and the V182 assembly",
            "historical scalar, GL and omitted/edge/beta hypotheses apply to this matrix",
        ],
        "head650_release": False,
        "crossing_certified": False,
        "RH_certified": False,
    }, recovered


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--write-recovered-v181", type=Path)
    args = parser.parse_args()
    if args.output.resolve() == args.zip.resolve():
        parser.error("the report must not overwrite the input ZIP")
    result, recovered = audit(args.zip)
    if args.write_recovered_v181 is not None:
        if args.write_recovered_v181.resolve() in {args.zip.resolve(), args.output.resolve()}:
            parser.error("the recovered sum requires a separate output path")
        if args.write_recovered_v181.exists():
            require(file_hash(args.write_recovered_v181) == PRIOR_SUM_SHA, "refusing to replace an existing file")
        else:
            with args.write_recovered_v181.open("xb") as output:
                output.write(recovered)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
