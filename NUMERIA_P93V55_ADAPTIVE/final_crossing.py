"""Combine an authenticated complete rank-zero head with the window estimates.

The expected progression digest must come from a trusted execution. Checking
that digest does not rebuild the interval matrices or certify their provenance.
"""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import re

from flint import arb, ctx

from NUMERIA_P93V40 import spectral_replay, v38_audit
from NUMERIA_P93V40.assembly import LOCALIZATION, T, WIDTH
from NUMERIA_P93V40.edge_schur import ETA, OMEGA, edge_constants
from NUMERIA_P93V40.transfer import ball, dyadic
from NUMERIA_P93V49_DIRECT.direct_budget import GAMMA, verified_floors

from .analytic_audit import gl120_bounds
from .budget import CAP, CUT, ORDER, ROOT, digest, plan
from .handoff import HandoffError, verify_stage
from .progress import CHECKPOINTS, checkpoint_context
from .scan import write
from .transfer_rank0 import transfer


SCHEMA = "NUMERIA.P93V55.WINDOW_CROSSING.1"
PROGRESSION_SCHEMA = "NUMERIA.P93V55.DIRECT_HEAD.1"
SPECTRAL_INPUT_SHA256 = "2c9111dfbe2c77d2d3775c9d4187e658a6c784b3e416c417b3c59dd907dfb8cc"
REFERENCES = {
    "v38": ("NUMERIA_P93V40/v38_audit.json",
            "c5d4831278277562ec6f71204d3fc32c0d729d5ac0640bf4204b91655ca3d61b"),
    "spectral": ("NUMERIA_P93V40/spectral_replay.json",
                 "e34c4dbbafb44f605f73da8e9936d389bf0e1892b1e0328f8e1cd4d7d67d6c7c"),
    "edge": ("NUMERIA_P93V40/edge_schur_complement.json",
             "65bee267558645ca8ddf9e0b2e6e95a8939be5428996406ec19ecdbcd6c2d4d6"),
    "quadrature": ("NUMERIA_P93V55_ADAPTIVE/analytic_audit.json",
                   "0308372576955d8663cf55e9b04d14328a3bf78e8e86552ace07ff41a22ad229"),
    "budget": ("NUMERIA_P93V55_ADAPTIVE/certificates/budget.json",
               "9156bb325df7eac5b710a45fbeae028c806e2be8124b4cdce1230e25b828e844"),
}
_HASH = re.compile(r"[0-9a-f]{64}")
_INTEGER = re.compile(r"0|-?[1-9][0-9]*")


class CrossingRefused(ValueError):
    """A necessary hypothesis for finite-window closure was not verified."""


def require(condition, message):
    if not condition:
        raise CrossingRefused(message)


def _is_hash(value):
    return isinstance(value, str) and _HASH.fullmatch(value) is not None


def _exact_integer(value, expected):
    return type(value) is int and value == expected


def _ordered_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"duplicate JSON key {key}")
        result[key] = value
    return result


def _invalid_number(value):
    raise CrossingRefused(f"nonfinite JSON value {value}")


def _json_object(raw, path):
    result = json.loads(raw, object_pairs_hook=_ordered_object, parse_constant=_invalid_number)
    require(isinstance(result, dict), f"{path.name} must contain a JSON object")
    return result


def authenticated_json(path, expected_sha256):
    path = Path(path)
    require(_is_hash(expected_sha256), "a trusted raw SHA-256 is required")
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == expected_sha256, f"SHA-256 mismatch for {path.name}")
    return _json_object(raw, path)


def _dyadic(value, label):
    require(isinstance(value, list) and len(value) == 2
            and isinstance(value[0], str) and _INTEGER.fullmatch(value[0])
            and type(value[1]) is int, f"invalid exact dyadic for {label}")
    return Fraction(int(value[0])) * Fraction(2)**value[1]


def _positive(value, label):
    decoded = _dyadic(value, label)
    require(decoded > 0, f"nonpositive {label}")
    return decoded


def _validate_sector(sector, parity, modes):
    require(isinstance(sector, dict) and _exact_integer(sector.get("parity"), parity)
            and sector.get("status") == "certified", f"uncertified parity {parity} at {modes} modes")
    method = sector.get("method")
    require(method in (None, "shifted_schur_extension")
            and _exact_integer(sector.get("rank"), 0)
            and _exact_integer(sector.get("dimension"), modes)
            and _is_hash(sector.get("residual_head_sha256")),
            f"invalid direct rank-zero proof for parity {parity}")
    bound = _positive(sector.get("whole_head_floor_lower_dyadic"), f"head floor parity {parity}")
    if method is None:
        _positive(sector.get("scaled_head_floor_lower_dyadic"), f"scaled head floor parity {parity}")
        residual = _positive(sector.get("residual_head_floor_lower_dyadic"), f"residual floor parity {parity}")
        require(bound == residual and "reduced_gate_floor_lower_dyadic" in sector
                and sector["reduced_gate_floor_lower_dyadic"] is None
                and _dyadic(sector.get("residual_frobenius_squared_upper_dyadic"), "rank-zero residual norm") == 0,
                f"inconsistent direct congruence floor for parity {parity}")
    else:
        leading = sector.get("leading_modes")
        shift = _positive(sector.get("shift_dyadic"), f"Schur shift parity {parity}")
        leading_floor = _positive(sector.get("leading_floor_lower_dyadic"), f"leading floor parity {parity}")
        small = sector.get("small_gate")
        require(type(leading) is int and leading in CHECKPOINTS and leading < modes
                and bound == shift and 2 * shift == leading_floor
                and isinstance(small, dict) and small.get("status") == "certified"
                and _dyadic(sector.get("approximation_residual_frobenius_squared_upper_dyadic"),
                            f"Schur residual parity {parity}") >= 0,
                f"inconsistent shifted Schur floor for parity {parity}")
        prefixes = small.get("prefixes")
        require(isinstance(prefixes, list) and len(prefixes) == 1
                and isinstance(prefixes[0], dict)
                and _exact_integer(prefixes[0].get("size"), modes - leading)
                and prefixes[0].get("certified") is True,
                f"shifted Schur complement dimension or status differs for parity {parity}")
        _positive(prefixes[0].get("row_margin_lower_dyadic"), f"Schur margin parity {parity}")
    return {
        "parity": parity, "method": method or "full_congruence",
        "whole_head_floor_lower_dyadic": sector["whole_head_floor_lower_dyadic"],
        "head_sha256": sector["residual_head_sha256"],
    }


def _header(record):
    bits = record.get("precision_bits")
    require(record.get("schema") == PROGRESSION_SCHEMA
            and _exact_integer(record.get("cut"), CUT)
            and _exact_integer(record.get("selected_rank"), 0)
            and _exact_integer(record.get("quadrature_order"), ORDER)
            and type(bits) is int and bits in (512, 768, 1024),
            "expected the rank-zero cut-3150 GL120 progression at 512, 768 or 1024 bits")
    stages = record.get("stages")
    require(isinstance(stages, list) and stages and isinstance(stages[-1], dict)
            and stages[-1].get("modes") == CUT and record.get("head_at_cut_certified") is True
            and stages[-1].get("certified") is True,
            "the full 3150-mode head is unavailable or inconclusive")
    return bits, stages


def _validate_leading(stage, previous, parity, sector):
    checkpoint_sha = stage.get("leading_checkpoint_data_sha256")
    proof_sha = stage.get("leading_stage_sha256")
    require(_is_hash(checkpoint_sha) and _is_hash(proof_sha),
            "a shifted Schur extension needs its leading proof and checkpoint digests")
    require(previous is not None, "a shifted Schur extension lacks its preceding parity proof")
    proof_bytes = (json.dumps(previous, indent=2) + "\n").encode()
    previous_sectors = {row["parity"]: row for row in previous["sectors"]}
    require(checkpoint_sha == previous["checkpoint"]["data_sha256"]
            and sha256(proof_bytes).hexdigest() == proof_sha
            and sector["leading_modes"] == previous["modes"]
            and sector["leading_floor_lower_dyadic"] == previous_sectors[parity].get(
                "whole_head_floor_lower_dyadic"),
            f"leading proof does not match the previous stage for parity {parity}")


def _validate_checkpoint(stage, data, modes, bits):
    context = checkpoint_context(data, modes, 0, bits)
    checkpoint = stage.get("checkpoint")
    require(isinstance(checkpoint, dict) and digest(checkpoint.get("context")) == digest(context)
            and checkpoint.get("file") == f"head-{modes}-rank-0-p{bits}.gz"
            and _is_hash(checkpoint.get("data_sha256"))
            and type(checkpoint.get("gzip_bytes")) is int and checkpoint["gzip_bytes"] > 0
            and checkpoint.get("restoration") == "checked containment of every live triangular entry",
            f"invalid plan binding or checkpoint for {modes} modes")
    return checkpoint


def _validate_origin(origin, first, data, bits):
    require(isinstance(origin, dict), "the authenticated resumed checkpoint needs resumed_from.json")
    prior = origin.get("stage")
    modes = first.get("modes")
    require(isinstance(prior, dict) and type(modes) is int and modes in CHECKPOINTS[1:],
            "invalid stage for the resumed predecessor")
    leading = CHECKPOINTS[CHECKPOINTS.index(modes) - 1]
    expected_sha = first.get("leading_stage_sha256")
    proof_sha = sha256((json.dumps(prior, indent=2) + "\n").encode()).hexdigest()
    require(proof_sha == origin.get("stage_sha256") == expected_sha,
            "resumed predecessor stage SHA-256 differs from the progression")
    try:
        verify_stage(prior, leading)
    except HandoffError as error:
        raise CrossingRefused(f"resumed predecessor parity proof failed: {error}") from error
    checkpoint = _validate_checkpoint(prior, data, leading, bits)
    require(checkpoint["data_sha256"] == first.get("leading_checkpoint_data_sha256")
            == first.get("resumed_data_sha256"),
            "leading block does not match the authenticated resumed checkpoint")
    return prior


def _rank_zero_chord_error(data, quadrature):
    rate = Fraction(16 * int(quadrature["far_envelope"]), 3 * quadrature["bernstein_rho"]**(2 * ORDER))
    common = [(row, row["coefficient"]) for row in data["common_panels"]]
    merged = [(row, data["ranks"]["0"]["gram_coefficient"]) for row in data["merged_panels"]]
    return sum((rate * (row["right"] - row["left"]) * abs(Fraction(weight) * Fraction(row["linear"]))
                for row, weight in common + merged), Fraction(0))


def validate_progression(record, data, quadrature, *, origin=None):
    """Check the structure and plan binding of the authenticated progression."""
    bits, stages = _header(record)
    require(record.get("analytic_budget_sha256") == digest(data),
            "progression belongs to a different analytic budget")
    chord_error = str(_rank_zero_chord_error(data, quadrature))
    first = stages[0]
    require(isinstance(first, dict), "invalid first stage")
    linked = "leading_stage_sha256" in first or "leading_checkpoint_data_sha256" in first
    previous = _validate_origin(origin, first, data, bits) if linked else None
    inherited = None
    for stage in stages:
        require(isinstance(stage, dict), "invalid stage")
        modes = stage.get("modes")
        require(type(modes) is int and modes in CHECKPOINTS
                and (previous is None or previous["modes"] < modes)
                and stage.get("certified") is True, "stage order or status is invalid")
        checkpoint = _validate_checkpoint(stage, data, modes, bits)
        resumed = stage.get("resumed_data_sha256")
        require(resumed is None or _is_hash(resumed), "malformed resume digest")
        metadata = stage.get("metadata")
        require(isinstance(metadata, dict), f"invalid assembly metadata at {modes}")
        if metadata or modes == CUT:
            require(_exact_integer(metadata.get("quadrature_order"), ORDER)
                    and _exact_integer(metadata.get("quadrature_panels"), quadrature["panels"])
                    and metadata.get("quadrature_entry_error_exact") == quadrature["total_entry_error_exact"]
                    and stage.get("signed_new_columns_remainder") == chord_error,
                    f"missing or wrong GL120 assembly error at {modes}")
        sectors = stage.get("sectors")
        require(isinstance(sectors, list) and len(sectors) == 2,
                f"both parities must appear at {modes} modes")
        verified = []
        for parity, sector in enumerate(sectors):
            if modes < CUT and isinstance(sector, dict) and sector.get("method") == "v49_loewner":
                if inherited is None:
                    inherited = transfer()["largest_certified_prefix_per_parity"]
                require(_exact_integer(sector.get("parity"), parity) and sector.get("status") == "certified"
                        and _exact_integer(sector.get("supporting_prefix"), inherited) and modes <= inherited,
                        "invalid V49 prefix transfer")
            else:
                verified.append(_validate_sector(sector, parity, modes))
                if sector.get("method") == "shifted_schur_extension":
                    _validate_leading(stage, previous, parity, sector)
        previous = stage
    return bits, checkpoint, verified


def _references():
    return {key: authenticated_json(ROOT / path, checksum)
            for key, (path, checksum) in REFERENCES.items()}


def analytic_hypotheses(data, refs, bits, *, replay_spectral=False):
    """Replay the exact budgets, GL bound and edge, and bind spectral proofs."""
    require(digest(data) == digest(refs["budget"]) and data["cut"] == CUT
            and data["low_frequency_cutoff"] == T and data["localization"] == LOCALIZATION
            and data["quadrature_order"] == ORDER and data["width_exact"] == str(WIDTH),
            "V49/V55 budget or window parameters differ")
    require(gl120_bounds() == refs["quadrature"]["quadrature"], "GL120 analytic bounds differ")

    early, high, edge = refs["v38"], refs["spectral"], refs["edge"]
    low = early["earlier_spectral_interval"]
    require(early["deficit_csv_sha256"] == high["source_sha256"] == SPECTRAL_INPUT_SHA256
            and low["start"] == 1600 and low["stop"] == high["start"] == T
            and high["stop"] == 1_000_000 and high["status"] == "certified"
            and high["scope_has_no_gap_above_4500"] is True and high["first_unresolved"] is None,
            "spectral prerequisites do not cover the expected ranges")
    for key in ("listed", "omitted"):
        _positive(low[f"{key}_margin_lower_dyadic"], f"V38 {key} deficit margin")
        _positive(high[f"minimum_{key}"]["margin_lower_dyadic"], f"V40 {key} deficit margin")
    _positive(high["binet_tail_floor_margin_lower_dyadic"], "Binet margin above the table")
    require(0 < _dyadic(early["low_absolute_symbol_upper_dyadic"][str(T)], "low symbol cap") < 18,
            "the spectral loss below 1600 is not covered by the cap")
    if replay_spectral:
        require(v38_audit.run() == early, "V38 deficit replay differs")
        require(spectral_replay.certify() == high, "V40 spectral/Binet replay differs")

    rows = verified_floors()
    tail = next(row for row in rows["rows"] if row["inner_split"] == CUT)
    require(rows["csv_sha256"] == SPECTRAL_INPUT_SHA256 and Fraction(rows["used_c"]) == CAP
            and 0 < Fraction(rows["exact_collatz"]) < CAP and tail["certified"] is True,
            "the exact V48 complement replay did not close")
    mu = Fraction(tail["tail_floor_lower"])
    require(mu == Fraction(data["outer"]["tail_floor"]) > 0, "tail floor differs from the Schur plan")
    require(Fraction(data["outer"]["gamma_upper"]) == GAMMA, "head uses a different edge cap")
    require(edge["omega"] == OMEGA and edge["strip_young_parameter"] == str(ETA)
            and edge["width_exact"] == str(WIDTH), "wrong spectral edge parameters")

    with ctx.workprec(512):
        reference_constants = edge_constants()
    require(all(dyadic(value) == edge[field] for value, field in zip(reference_constants, (
        "edge_coefficient_upper_dyadic", "edge_scalar_remainder_upper_dyadic",
        "far_reserve_after_absorption_lower_dyadic",
    ), strict=True)), "directed edge constants disagree with V40")
    with ctx.workprec(bits):
        gamma, epsilon, far = edge_constants()
        require(0 < gamma < ball(GAMMA) and epsilon > 0 and far > 0
                and OMEGA / arb.pi() < 600_000,
                "edge strip or its high-frequency absorption did not close")
    extra = (GAMMA * 600_000 + _dyadic(dyadic(epsilon), "edge scalar")
             + Fraction(30, factorial(2 * CUT)**2))
    require(extra < Fraction(1, 10**64)
            and 2 - CAP - Fraction(tail["deficit_loss_upper"]) - Fraction(1, 10**64) > mu,
            "tail floor does not absorb the edge and pole")
    return {
        "spectral_replay": "recomputed" if replay_spectral else "pinned_verified_artifacts",
        "reference_sha256": {path: checksum for path, checksum in REFERENCES.values()},
        "infinite_tail_floor_lower_exact": str(mu),
        "low_frequency_cutoff": T,
        "localization": LOCALIZATION,
        "exact_schur_cap": str(CAP),
        "edge_gamma_upper_exact": str(GAMMA),
        "edge_far_slack_lower_dyadic": dyadic(far),
    }


def verify(progression, trusted_sha256, *, replay_spectral=False, resumed_from=None):
    """Close the stated finite window for a complete, trusted matrix run."""
    progression = Path(progression)
    record = authenticated_json(progression, trusted_sha256)
    _, stages = _header(record)  # Refuse a partial run before replaying expensive estimates.
    first = stages[0]
    origin = None
    if isinstance(first, dict) and ("leading_stage_sha256" in first or "leading_checkpoint_data_sha256" in first):
        path = Path(resumed_from) if resumed_from else progression.with_name("resumed_from.json")
        require(path.is_file(), "the authenticated resumed checkpoint needs resumed_from.json")
        origin = _json_object(path.read_bytes(), path)
    data, refs = plan(), _references()
    bits, checkpoint, heads = validate_progression(record, data, refs["quadrature"]["quadrature"], origin=origin)
    estimates = analytic_hypotheses(data, refs, bits, replay_spectral=replay_spectral)
    return {
        "schema": SCHEMA,
        "window_half_width_exact": str(WIDTH),
        "crossing": "16 = 2^4",
        "cut_per_parity": CUT,
        "rank": 0,
        "quadrature_order": ORDER,
        "precision_bits": bits,
        "trusted_progression_sha256": trusted_sha256,
        "plan_sha256": checkpoint["context"]["plan_sha256"],
        "checkpoint_data_sha256": checkpoint["data_sha256"],
        "resumed_from": None if origin is None else {
            "modes": origin["stage"]["modes"], "stage_sha256": origin["stage_sha256"],
            "checkpoint_data_sha256": origin["stage"]["checkpoint"]["data_sha256"],
            "head_floors_lower_dyadic": {str(row["parity"]): row["whole_head_floor_lower_dyadic"]
                                         for row in origin["stage"]["sectors"]},
        },
        "matrix_scope": "authenticated progression; interval matrices were not rebuilt by this verifier",
        "finite_heads": heads,
        "analytic_hypotheses": estimates,
        "crossing_certified": True,
        "global_riemann_hypothesis_certified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--progression", type=Path, required=True)
    parser.add_argument("--progression-sha256", required=True,
                        help="external trusted SHA-256 of the raw authenticated progression")
    parser.add_argument("--replay-spectral", action="store_true",
                        help="regenerate both V38 and V40 spectral tables")
    parser.add_argument("--resumed-from", type=Path,
                        help="predecessor proof sidecar (defaults to resumed_from.json beside the progression)")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    try:
        result = verify(args.progression, args.progression_sha256, replay_spectral=args.replay_spectral,
                        resumed_from=args.resumed_from)
    except (ValueError, ArithmeticError, OSError) as error:
        parser.exit(2, f"Crossing refused: {error}\n")
    if args.out:
        write(args.out, result)
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
