"""Verify the archived V88 moment Gram evidence and replay its projected floors."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from flint import arb, ctx
from NUMERIA_P93V87.provenance import V86_CSV_SHA, dyadic, read_archive, require, verify_manifest


SOURCE = Path(__file__).with_name("evidence") / "v88.zip"
RUN = 47467087330
ARTIFACT = 15909734347
HEAD = "dcdf0be7fed23385cd7c60e50583be86f23b7e55"
SOURCE_SHA = "27c4071215ac4f4ba4a3b9883ecf0506e1da55f4031af7071aad6667a8657747"
MEMBERS = {"SHA256SUMS", "gram.json", "replay.log"}
WIDTH = Fraction("1567747107964574845403376415905098059221190157420217870999317688741496622992424149099200547/"
                 "1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000")
DIMENSION = 12
REPLAY_PRECISION = 768
REMOVED = (600, 3675)


def read_gram(path=SOURCE):
    """Return the original Gram record after transport and internal hash verification."""
    files = read_archive(path, SOURCE_SHA, 94588, MEMBERS)
    verify_manifest(files)
    return json.loads(files["gram.json"])


def endpoint(pair):
    dyadic(pair)
    mantissa, exponent = pair
    return arb((int(mantissa), exponent))


def enclosure(pair):
    left, right = map(endpoint, pair)
    require(left <= right, "V88 Gram interval is reversed")
    return left.union(right)


def check_projected_floor(entries, floor):
    """Prove G > floor I for every symmetric G in the archived interval matrix."""
    n = DIMENSION
    require(len(entries) == n and all(len(row) == n for row in entries), "V88 Gram shape")
    require(all(entries[i][j] == entries[j][i] for i in range(n) for j in range(i)), "V88 Gram not symmetric")
    require(dyadic(floor) > 0, "V88 Gram floor is nonpositive")
    with ctx.workprec(REPLAY_PRECISION):
        matrix = [[enclosure(value) for value in row] for row in entries]
        shift = endpoint(floor)
        for i in range(n):
            matrix[i][i] -= shift
        lower_pivots = []
        for k in range(n):
            pivot = matrix[k][k]
            require(pivot > 0, f"V88 shifted Gram Schur pivot {k} inconclusive")
            mantissa, exponent = pivot.lower().man_exp()
            lower_pivots.append([str(mantissa), int(exponent)])
            for i in range(k+1, n):
                for j in range(k+1, i+1):
                    matrix[i][j] -= matrix[i][k] * matrix[j][k] / pivot
    return min(lower_pivots, key=dyadic)


def verify(path=SOURCE):
    files = read_archive(path, SOURCE_SHA, 94588, MEMBERS)
    manifest = verify_manifest(files)
    gram = json.loads(files["gram.json"])
    require(gram["schema"] == "NUMERIA.P93V88.REFINED_MOMENT_GRAM.1" and Fraction(gram["width_exact"]) == WIDTH
            and gram["table_sha256"] == V86_CSV_SHA and gram["blocks"] == [68, 175, 424]
            and (gram["moment_degree"], gram["nodes_per_block"], gram["bits"]) == (3, 40, 512),
            "V88 Gram source context")
    for key in ("source_interpolation_errors_exact", "ordinary_raw_direction_debits_upper_exact"):
        require(len(gram[key]) == DIMENSION and all(Fraction(value) >= 0 for value in gram[key]),
                "V88 moment error or debit dimensions")
    require(gram["both_gram_spaces_certified"] is True and all(gram[key] is False for key in
                ("ordinary_debit_full_head_certified", "finite_head_certified", "crossing_certified")),
            "V88 scope of certification")
    require([row["parity"] for row in gram["parities"]] == [0, 1], "V88 parity order")
    ordinary_norm = Fraction(gram["ordinary_operator_norm_upper_exact"])
    require(ordinary_norm > 0, "V88 ordinary operator bound")
    summary, diagnostics = [], []
    for parity in gram["parities"]:
        raw_floor = parity["raw_gram_floor_lower_dyadic"]
        require(dyadic(raw_floor) > 0, "V88 raw Gram floor is nonpositive")
        require(tuple(row["removed_legendre_modes"] for row in parity["projected"]) == REMOVED,
                "V88 projection cut order")
        for sector in parity["projected"]:
            require(len(sector["cholesky_pivots_lower_dyadic"]) == DIMENSION
                    and all(dyadic(p) > 0 for p in sector["cholesky_pivots_lower_dyadic"])
                    and len(sector["projection_norm_upper_dyadic"]) == DIMENSION
                    and all(dyadic(p) >= 0 for p in sector["projection_norm_upper_dyadic"]),
                    "V88 archived factor or projection dimensions")
            floor = sector["gram_floor_lower_dyadic"]
            pivot = check_projected_floor(sector["gram_intervals"], floor)
            debit = dyadic(sector["ordinary_debit_on_normalized_extra_space_upper_dyadic"])
            mixed = dyadic(sector["ordinary_legendre_to_extra_cross_norm_upper_dyadic"])
            trace = dyadic(sector["ordinary_debit_raw_trace_upper_dyadic"])
            require(0 < debit <= trace and mixed > 0 and mixed**2 >= ordinary_norm * debit,
                    "V88 ordinary diagnostic inequalities")
            n = sector["removed_legendre_modes"]
            summary.append({"parity": parity["parity"], "removed_legendre_modes": n,
                            "raw_gram_floor_from_v88_dyadic": raw_floor,
                            "projected_floor_lower_dyadic": floor,
                            "smallest_shifted_schur_pivot_lower_dyadic": pivot})
            diagnostics.append({"parity": parity["parity"], "removed_legendre_modes": n,
                                "gram_floor": float(dyadic(floor)), "ordinary_debit_upper": float(debit),
                                "ordinary_mixed_upper": float(mixed)})
    require(diagnostics == [json.loads(line) for line in files["replay.log"].decode("ascii").splitlines()],
            "V88 display log does not match exact archived records")
    return {"schema": "NUMERIA.P93V89.V88_PROVENANCE.1", "repository": "jbarumby/scicalc",
            "run_id": RUN, "artifact_id": ARTIFACT, "head_sha": HEAD, "run_conclusion": "success",
            "archive_sha256": SOURCE_SHA, "archive_bytes": 94588, "member_sha256": manifest,
            "table_sha256": V86_CSV_SHA, "width_exact": str(WIDTH),
            "matrix_scope": "archived Gram entry enclosures; entries not independently regenerated",
            "raw_gram_floors_authenticated_not_refactored": True,
            "projected_gram_floors_replayed": len(summary), "schur_replay_precision_bits": REPLAY_PRECISION,
            "spaces": summary, "ordinary_full_head_certified": False, "crossing_certified": False,
            "global_riemann_hypothesis_certified": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = verify()
    if args.verify:
        require(result == json.loads(args.verify.read_bytes()), "V88 provenance replay differs")
        print(f"Verified {args.verify}")
    elif args.out:
        args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
