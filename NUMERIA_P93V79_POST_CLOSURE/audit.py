"""Authenticate V78 small artifacts and calculate exact post-closure floors."""

import argparse
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from flint import ctx

from NUMERIA_P93V58.replay import run as replay_spectral
from NUMERIA_P93V71.audit import audit as replay_analytic
from NUMERIA_P93V71.final_crossing import header
from NUMERIA_P93V71.progress import context, write
from NUMERIA_P93V75.bridge import bind, check
from NUMERIA_P93V76 import stability
from NUMERIA_P93V77 import directional


ROOT = Path(__file__).resolve().parent
RUN = 46899164983
COMMIT = "8d3042879078ae22a351d510c90d89bc55640ffe"
ARCHIVES = {
    "v78-final.zip": (15671194531, "8ac7c7c4255be59fa57c3bc40be845b4d4f752c1cd6973cb97dc2fd7e0368059"),
    "v78-3230.zip": (15663494057, "b7923d15f5df6cb0d78c7e7a6084d58afde52c2f63c9475666487726c144450f"),
    "v70-analytic.zip": (15442291610, "7914b9e7ffa6164fab19b764025284390720369b4ff1704e1b8c6eb6317557cb"),
}
CHECKPOINT_ID = 15663494084
CHECKPOINT_ZIP_SHA = "0080d227acd9c499a4760b3432d82e62a6dc44469f69514531dcd7a38c028318"
TABLE_SHA = "58d1e0010ffd264b7d99b28b432a5221fb82156483f801f90acb933eef7c0561"
V77_CONSTANTS_ZIP_SHA = "bd7c2053e128f0d052cb2eb7392acc9be3f80fa4c6e5ea178303b6b7d9069a0b"


def hash_bytes(data):
    return sha256(data).hexdigest()


def verified_zip(path, digest):
    """Check the externally pinned ZIP before trusting its internal manifest."""
    check(hash_bytes(path.read_bytes()) == digest, f"transport SHA-256 mismatch: {path.name}")
    with ZipFile(path) as archive:
        names = archive.namelist()
        check(len(names) == len(set(names)) and all(Path(n).name == n and n for n in names),
              "ZIP contains an unsafe or duplicate member")
        original_manifest = archive.read("SHA256SUMS")
        manifest = {}
        for line in original_manifest.decode("ascii").splitlines():
            expected, name = line.split()
            name = name.removeprefix("./")
            check(name not in manifest and name in names, "invalid internal manifest member")
            manifest[name] = expected
        check(set(manifest) == set(names)-{"SHA256SUMS"}, "incomplete internal manifest")
        result = {name: archive.read(name) for name in manifest}
        check(all(hash_bytes(value) == manifest[name] for name, value in result.items()),
              "internal artifact SHA-256 mismatch")
        return {**result, "SHA256SUMS": original_manifest}


def verify_public_v77(evidence=ROOT / "evidence"):
    path = evidence / "archives" / "v77-public-constants.zip"
    check(hash_bytes(path.read_bytes()) == V77_CONSTANTS_ZIP_SHA, "V77 constants transport SHA-256")
    local = (json.dumps(directional.constants(), indent=2)+"\n").encode()
    with ZipFile(path) as archive:
        names = ("constants.json", "constants-O.json")
        check(sorted(archive.namelist()) == sorted(names)
              and all(archive.read(name) == local for name in names), "V77 public constants replay differs")
    return hash_bytes(local)


def dyadic_floor(pair):
    check(isinstance(pair, list) and len(pair) == 2 and isinstance(pair[0], str)
          and pair[0].isascii() and pair[0].isdigit() and type(pair[1]) is int and abs(pair[1]) < 4096,
          "invalid positive dyadic floor encoding")
    result = Fraction(int(pair[0])) * Fraction(2)**pair[1]
    check(result > 0, "head floor must be strictly positive")
    return result


def floors(closing):
    check(closing.get("schema") == "NUMERIA.P93V71.CROSSING.1" and closing.get("crossing") == "17"
          and closing.get("crossing_certified") is True and closing.get("global_riemann_hypothesis_certified") is False
          and closing.get("cut_per_parity") == 3230 and closing.get("bits") == 512,
          "unexpected completed window, cut or precision")
    rows = closing["finite_heads"]
    check(len(rows) == 2 and [row.get("parity") for row in rows] == [0, 1], "both parities are required")
    for row in rows:
        check(row.get("status") == "certified" and row.get("rank") == 0 and row.get("dimension") == 3230
              and row.get("whole_head_floor_lower_dyadic") == row.get("residual_head_floor_lower_dyadic")
              and row.get("reduced_gate_floor_lower_dyadic") is None,
              "expected the unshifted whole-head floors from closing recertification")
    return tuple(dyadic_floor(row["whole_head_floor_lower_dyadic"]) for row in rows)


def authenticate(evidence=ROOT / "evidence"):
    archives = {name: verified_zip(evidence / "archives" / name, pin)
                for name, (_, pin) in ARCHIVES.items()}
    final, assembled = archives["v78-final.zip"], archives["v78-3230.zip"]
    for directory, verified in ((evidence / "v78", final), (evidence / "v78" / "assembled", assembled)):
        check(all((directory / name).read_bytes() == data for name, data in verified.items()),
              "extracted artifact differs from authenticated bytes")
    table = evidence / "analytic" / "deficit10.csv"
    check(table.read_bytes() == archives["v70-analytic.zip"]["deficit10.csv"]
          and hash_bytes(table.read_bytes()) == TABLE_SHA, "pinned spectral table mismatch")
    closing = json.loads(final["crossing.json"])
    alpha = floors(closing)
    progression = json.loads(assembled["progression.json"])
    bits, stage = header(progression)
    plan = json.loads(assembled["plan.json"])
    checkpoint = stage["checkpoint"]
    stream = json.loads(final["stream-audit.json"])
    handoff = json.loads(final["handoff.json"])
    expected_context = context(plan, 3230, bits)
    check(bits == closing["bits"] and stage == json.loads(assembled["stage_3230.json"])
          and checkpoint["context"] == stream["context"] == expected_context
          and progression["plan_sha256"] == expected_context["plan_sha256"]
          and checkpoint["data_sha256"] == stream["payload_sha256"]
          == handoff["checkpoint_sha256"] == closing["trusted_checkpoint_data_sha256"]
          and hash_bytes(assembled["progression.json"]) == handoff["progression_sha256"]
          == closing["trusted_progression_sha256"]
          and plan["width_exact"] == closing["width_exact"]
          and plan["table_sha256"] == TABLE_SHA
          and stream["status"] == "structural_integrity_pass"
          and stream["rows"] == {"head_even": 3230, "head_odd": 3230}
          and stream["triangular_entries"] == 3230*3231,
          "V78 checkpoint, progression, plan or stream replay linkage differs")
    check(closing["analytic_premises"] == json.loads(assembled["analytic_audit.json"]),
          "V78 analytic attestations differ")
    return closing, plan, table, alpha, hash_bytes(final["crossing.json"])


def display(number):
    number = Fraction(number)
    return format(Decimal(number.numerator) / Decimal(number.denominator), ".14E")


def run(evidence=ROOT / "evidence"):
    from .directional_budget import head_budget, vector_budget
    from .next_nineteen import feasibility
    from .reserve import directional_gl120_bounds, reserve

    closing, plan, table, alpha, certificate_sha = authenticate(evidence)
    bits = closing["bits"]
    with ctx.workprec(bits):
        actual = replay_analytic(plan, table)
    check(actual == closing["analytic_premises"] and actual["analytic_premises_passed"] is True,
          "independent analytic replay differs from V78")
    with ctx.workprec(plan["spectral_certificate"]["bits"]):
        spectral = replay_spectral(table, plan["spectral_certificate"]["bits"])
    check(spectral == plan["spectral_certificate"], "strict spectral slack did not replay")

    bridge = bind(plan)
    mu, factor = Fraction(bridge["mu"]), Fraction(bridge["coercivity_factor"])
    width, common = Fraction(closing["width_exact"]), min(alpha)
    complete = tuple(factor * min(margin, mu) for margin in alpha)
    full_floor = min(complete)
    older = {}
    for name, rule, loss in (("v76", stability.extension, stability.LOSS),
                             ("v77_scalar", directional.extension, directional.K)):
        result = rule(width, common)
        step = Fraction(result["width_increment"])
        ratio = step / width
        new_floor = Fraction(result.get("new_floor_lower", result.get("new_floor")))
        check(new_floor > 0 and full_floor-loss*ratio >= new_floor and ratio > 0, "dilation inequality failed")
        older[name] = {"relative_dilation_exact": str(ratio), "half_width_increment_exact": str(step),
                       "half_width_increment_display": display(step), "half_width_exact": str(width+step),
                       "whole_form_floor_lower_exact": str(new_floor), "new_prime_crossing_certified": False}

    direction_demo = vector_budget(alpha[0], Fraction(1, 10**83), 220, Fraction(bridge["cross_operator_debit_upper"]))
    return {
        "schema": "NUMERIA.P93V79.POST_CLOSURE.1",
        "source_run": RUN, "source_commit": COMMIT,
        "archives": {name: {"artifact_id": item[0], "sha256": item[1]} for name, item in ARCHIVES.items()},
        "checkpoint_archive_metadata": {"artifact_id": CHECKPOINT_ID, "sha256": CHECKPOINT_ZIP_SHA,
                                        "raw_checkpoint_read_in_v79": False},
        "crossing_certificate_sha256": certificate_sha, "checkpoint_payload_sha256": closing["trusted_checkpoint_data_sha256"],
        "cut_per_parity": 3230, "precision_bits": bits, "quadrature_order": plan["quadrature_order"],
        "half_width_exact": str(width), "bridge": bridge, "analytic_and_spectral_replayed": True,
        "finite_heads": [{"parity": p, "floor_lower_dyadic": row["whole_head_floor_lower_dyadic"],
                          "floor_lower_display": display(head), "full_form_floor_lower_exact": str(floor)}
                         for p, (row, head, floor) in enumerate(zip(closing["finite_heads"], alpha, complete, strict=True))],
        "full_form_floor_lower_exact": str(full_floor), "full_form_floor_lower_display": display(full_floor),
        "historical_extensions": older, "v77_directional_uniform_fallback": head_budget(common),
        "constant_even_mode_with_arbitrary_tail": direction_demo,
        "v79_retained_reserve_extension": reserve(plan, width, full_floor),
        "v79_directional_GL120": directional_gl120_bounds(),
        "prime_19_preflight": feasibility(), "prime_17_crossing_certified": True,
        "prime_19_crossing_certified": False, "global_riemann_hypothesis_certified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    report = run()
    if args.verify:
        check(report == json.loads(args.verify.read_text()), "V79 audit differs")
        print(f"Verified {args.verify}")
    else:
        write(args.out, report)


if __name__ == "__main__":
    main()
