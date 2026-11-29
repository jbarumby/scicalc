"""Verify the internal consistency of an authenticated V55 run handoff.

The caller is responsible for authenticating the supplying run and artifacts.
This verifier checks their contents before progress restores the interval
matrices and verifies their numerical proof in the continuation.
"""

import argparse
from dataclasses import dataclass
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import zlib

from .budget import ORDER, digest, plan
from .checkpoint import CheckpointError, _HEADER_LIMIT, _ROW_LIMIT, _header, _line, _read_fields, _read_line
from .transfer_rank0 import transfer


RANK = 0
BITS = 512
MIN_SOURCE = 2250
SCHEMA = "NUMERIA.P93V55.DIRECT_HEAD.1"
RESTORATION = "checked containment of every live triangular entry"
_HASH = re.compile(r"[0-9a-f]{64}")
_POSITIVE_INTEGER = re.compile(r"[1-9][0-9]*")


class HandoffError(ValueError):
    """The checkpoint artifact or proof metadata is inconsistent."""


@dataclass(frozen=True)
class Handoff:
    path: Path
    data_sha256: str
    modes: int
    stage: dict

    @property
    def resume(self):
        """Return the tuple consumed by progress."""
        return self.path, self.data_sha256, self.modes


def _require(condition, message):
    if not condition:
        raise HandoffError(message)


def _is_digest(value):
    return isinstance(value, str) and _HASH.fullmatch(value) is not None


def _positive_dyadic(value):
    return (isinstance(value, list) and len(value) == 2
            and isinstance(value[0], str) and _POSITIVE_INTEGER.fullmatch(value[0]) is not None
            and value[0][-1] in "13579" and type(value[1]) is int)


def _same(left, right):
    # Canonical comparison also distinguishes True from 1 and 1 from 1.0.
    return _line(left) == _line(right)


def _object(pairs):
    result = {}
    for key, value in pairs:
        _require(key not in result, f"duplicate JSON field: {key}")
        result[key] = value
    return result


def _read_json(path):
    _require(path.is_file() and not path.is_symlink(), f"missing regular file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_object)
        _line(value)
    except (OSError, ValueError, UnicodeError) as exc:
        raise HandoffError(f"invalid JSON metadata: {path}") from exc
    _require(isinstance(value, dict), f"expected a JSON object: {path}")
    return value


def _verify_shifted_row(row, modes, whole):
    leading = row.get("leading_modes")
    floor = row.get("leading_floor_lower_dyadic")
    residual = row.get("approximation_residual_frobenius_squared_upper_dyadic")
    _require(type(leading) is int and 0 < leading < modes and _positive_dyadic(floor)
             and _same(whole, [floor[0], floor[1] - 1]) and _same(row.get("shift_dyadic"), whole)
             and (_positive_dyadic(residual) or _same(residual, ["0", 0])), "invalid shifted head floor")
    small = row.get("small_gate")
    _require(isinstance(small, dict) and small.get("status") == "certified", "missing shifted Schur proof")
    prefixes = small.get("prefixes")
    _require(isinstance(prefixes, list) and len(prefixes) == 1 and isinstance(prefixes[0], dict),
             "missing shifted Schur prefix proof")
    prefix = prefixes[0]
    _require(_same(prefix.get("size"), modes - leading) and prefix.get("certified") is True
             and _positive_dyadic(prefix.get("row_margin_lower_dyadic")), "invalid shifted Schur prefix proof")


def verify_stage(stage, modes, *, inherited_limit=None):
    """Check a complete rank-zero stage's proof metadata for both parities."""
    _require(isinstance(stage, dict) and type(modes) is int and modes > 0
             and type(stage.get("modes")) is int and stage["modes"] == modes
             and stage.get("certified") is True, "expected a completed stage at the selected dimensions")
    sectors = stage.get("sectors")
    _require(isinstance(sectors, list) and len(sectors) == 2
             and all(isinstance(row, dict) for row in sectors), "both parity proofs are required")
    methods = [row.get("method") for row in sectors]
    linked = "leading_stage_sha256" in stage or "leading_checkpoint_data_sha256" in stage
    _require(not linked or (_is_digest(stage.get("leading_stage_sha256"))
                            and _is_digest(stage.get("leading_checkpoint_data_sha256"))),
             "incomplete leading-stage digests")
    if "v49_loewner" in methods:
        _require(type(inherited_limit) is int and modes <= inherited_limit < MIN_SOURCE,
                 "stage exceeds the independently verified V49 prefix")
        expected = [{"parity": parity, "status": "certified", "method": "v49_loewner",
                     "supporting_prefix": inherited_limit} for parity in (0, 1)]
        _require(_same(sectors, expected), "inconsistent inherited parity proofs")
        return stage
    parities = [row.get("parity") for row in sectors]
    _require(all(type(parity) is int for parity in parities) and set(parities) == {0, 1},
             "both distinct parity proofs are required")
    for row in sectors:
        whole = row.get("whole_head_floor_lower_dyadic")
        _require(row.get("status") == "certified" and type(row.get("rank")) is int
                 and row["rank"] == RANK and type(row.get("dimension")) is int
                 and row["dimension"] == modes and _is_digest(row.get("residual_head_sha256"))
                 and _positive_dyadic(whole), "invalid directed parity proof")
        method = row.get("method")
        _require(method in (None, "shifted_schur_extension"), "unexpected certification method")
        if method is None:
            _require(_positive_dyadic(row.get("scaled_head_floor_lower_dyadic"))
                     and _same(row.get("residual_head_floor_lower_dyadic"), whole)
                     and "reduced_gate_floor_lower_dyadic" in row
                     and row["reduced_gate_floor_lower_dyadic"] is None
                     and _same(row.get("residual_frobenius_squared_upper_dyadic"), ["0", 0]),
                     "inconsistent direct rank-zero floor")
        else:
            _require(linked, "shifted Schur proof requires a linked preceding stage")
            _verify_shifted_row(row, modes, whole)
    return stage


def _verify_record(stage, modes, context):
    record = stage.get("checkpoint")
    _require(isinstance(record, dict), "missing checkpoint description")
    size = record.get("gzip_bytes")
    data_hash = record.get("data_sha256")
    _require(type(size) is int and size > 0 and _is_digest(data_hash), "invalid checkpoint size or digest")
    expected = {"file": f"head-{modes}-rank-{RANK}-p{BITS}.gz", "gzip_bytes": size,
                "data_sha256": data_hash, "context": context,
                "restoration": RESTORATION}
    _require(_same(record, expected), "checkpoint description differs from the independent model context")
    return expected


def _verify_gzip(path, record, modes, labels):
    _require(path.is_file() and not path.is_symlink() and path.stat().st_size == record["gzip_bytes"],
             "checkpoint gzip is missing or its size differs from the sidecar")
    shapes = {label: (modes, modes) for label in labels}
    description = _header(record["context"], shapes, labels)
    header = _line(description)
    try:
        with gzip.open(path, "rb") as stream:
            _require(_read_line(stream, _HEADER_LIMIT) == header, "checkpoint gzip schema or context differs")
            payload = sha256(header)
            for name, rows, _, _ in description["matrices"]:
                for i in range(rows):
                    line = _read_line(stream, _ROW_LIMIT)
                    payload.update(line)
                    fields = _read_fields(line)
                    _require(isinstance(fields, list) and len(fields) == 3 and fields[0] == name
                             and type(fields[1]) is int and fields[1] == i
                             and isinstance(fields[2], list) and len(fields[2]) == i + 1,
                             "checkpoint gzip row schema differs")
                    _require(all(isinstance(entry, list) and len(entry) == 4
                                 and all(type(value) is int for value in entry) and entry[2] >= 0
                                 for entry in fields[2]), "invalid checkpoint gzip dyadic ball")
            computed = payload.hexdigest()
            _require(computed == record["data_sha256"]
                     and _read_line(stream, _HEADER_LIMIT) == _line({"sha256": computed})
                     and not stream.read(1), "checkpoint gzip payload or digest differs")
    except (CheckpointError, EOFError, OSError, zlib.error, OverflowError) as exc:
        raise HandoffError("corrupt checkpoint gzip") from exc


def _verify_link(stage, previous, previous_sha):
    _require(stage["leading_stage_sha256"] == previous_sha
             and stage["leading_checkpoint_data_sha256"] == previous["checkpoint"]["data_sha256"],
             "leading-stage digests do not match the preceding proof")
    old_sectors = {row["parity"]: row for row in previous["sectors"]}
    for row in stage["sectors"]:
        if row.get("method") == "shifted_schur_extension":
            old_floor = old_sectors[row["parity"]].get("whole_head_floor_lower_dyadic")
            _require(row["leading_modes"] == previous["modes"]
                     and _same(row["leading_floor_lower_dyadic"], old_floor),
                     "shifted Schur floor does not match the preceding parity proof")


def verify_handoff(evidence, checkpoints, *, source_modes=None, target=None, expected_sha256=None):
    """Find a complete certified starting stage for a continuation."""
    from .progress import CHECKPOINTS, LABELS, checkpoint_context

    evidence, checkpoints = Path(evidence), Path(checkpoints)
    progression = _read_json(evidence / "progression.json")
    data = plan()
    fields = {"schema": SCHEMA, "cut": data["cut"], "precision_bits": BITS,
              "selected_rank": RANK, "quadrature_order": ORDER,
              "analytic_budget_sha256": digest(data), "crossing_certified": False}
    _require(all(_same(progression.get(key), value) for key, value in fields.items()),
             "unexpected V55 progression schema, numerical parameters, or budget")
    stages = progression.get("stages")
    _require(isinstance(stages, list) and bool(stages) and all(isinstance(s, dict) for s in stages),
             "the progression must contain stage records")
    modes = [stage.get("modes") for stage in stages]
    _require(all(type(n) is int and n in CHECKPOINTS for n in modes), "unsupported checkpoint dimensions")
    start = CHECKPOINTS.index(modes[0])
    end = CHECKPOINTS.index(modes[-1])
    _require(tuple(modes) == CHECKPOINTS[start:end + 1], "progression does not contain consecutive stages")
    last = modes[-1]
    _require(last >= MIN_SOURCE and (source_modes is None or (type(source_modes) is int and source_modes == last)),
             "the artifact does not end at the requested certified source prefix")
    _require(target is None or (type(target) is int and target in CHECKPOINTS and last <= target),
             "invalid continuation target")
    _require(_same(progression.get("head_at_cut_certified"), last == data["cut"]),
             "the progression's cut status contradicts its stages")

    resumed = stages[0].get("resumed_data_sha256")
    _require((resumed is None or _is_digest(resumed))
             and all("resumed_data_sha256" in row and row["resumed_data_sha256"] == resumed for row in stages),
             "the progression has inconsistent resume metadata")
    inherited_limit = None
    previous, previous_sha = None, None
    for n, stage in zip(modes, stages, strict=True):
        stage_file = evidence / f"stage_{n}.json"
        _require(_same(stage, _read_json(stage_file)), f"stage_{n}.json differs from the progression")
        sectors = stage.get("sectors")
        if isinstance(sectors, list) and any(isinstance(x, dict) and x.get("method") == "v49_loewner"
                                             for x in sectors) and inherited_limit is None:
            canonical = transfer()
            _require(_same(canonical, _read_json(evidence / "transfer_rank0.json")),
                     "the inherited rank-zero evidence differs from the independent transfer")
            inherited_limit = canonical["largest_certified_prefix_per_parity"]
        verify_stage(stage, n, inherited_limit=inherited_limit)
        record = _verify_record(stage, n, checkpoint_context(data, n, RANK, BITS))
        if "leading_stage_sha256" in stage:
            if previous is None:
                origin = _read_json(evidence / "resumed_from.json")
                previous, previous_sha = origin.get("stage"), origin.get("stage_sha256")
                _require(start > 0 and _is_digest(previous_sha), "invalid predecessor for the resumed stage")
                leading = CHECKPOINTS[start - 1]
                verify_stage(previous, leading)
                prior_record = _verify_record(previous, leading, checkpoint_context(data, leading, RANK, BITS))
                canonical_stage = (json.dumps(previous, indent=2) + "\n").encode("utf-8")
                _require(sha256(canonical_stage).hexdigest() == previous_sha
                         and prior_record["data_sha256"] == resumed, "invalid resumed predecessor digest")
            _verify_link(stage, previous, previous_sha)
        previous, previous_sha = stage, sha256(stage_file.read_bytes()).hexdigest()

    path = checkpoints / record["file"]
    _require(_same(record, _read_json(path.with_suffix(".json"))), "checkpoint sidecar differs from the stage")
    _require(expected_sha256 is None or (_is_digest(expected_sha256) and expected_sha256 == record["data_sha256"]),
             "checkpoint differs from the independently expected digest")
    _verify_gzip(path, record, last, LABELS)
    return Handoff(path, record["data_sha256"], last, stages[-1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--checkpoints", type=Path, required=True)
    parser.add_argument("--source-modes", type=int)
    parser.add_argument("--target", type=int)
    parser.add_argument("--expected-sha256")
    args = parser.parse_args()
    result = verify_handoff(args.evidence, args.checkpoints, source_modes=args.source_modes,
                            target=args.target, expected_sha256=args.expected_sha256)
    print(json.dumps({"resume": str(result.path), "resume_sha256": result.data_sha256,
                      "resume_modes": result.modes}))


if __name__ == "__main__":
    main()
