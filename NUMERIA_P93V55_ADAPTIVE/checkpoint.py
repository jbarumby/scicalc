"""Atomic, streamed checkpoints of finite Arb balls.

The digest binds the exact saved ball data to a caller-supplied plan. A
matching digest authenticates bytes only to the extent that its source is
trusted. Independently certifying the matrix still requires a replay.
"""

import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
import zlib

from flint import arb, arb_mat


SCHEMA = "NUMERIA.P93V55.ARB_CHECKPOINT.1"
_HASH = re.compile(r"[0-9a-f]{64}")
_HEADER_LIMIT = 65536
_ROW_LIMIT = 4 * 1024 * 1024


class CheckpointError(ValueError):
    """An invalid checkpoint or a mismatch with the requested checkpoint plan."""


def _line(item):
    return json.dumps(
        item, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False,
    ).encode("ascii") + b"\n"


def _header(context, shapes, symmetric):
    if not isinstance(context, dict):
        raise CheckpointError("the checkpoint context must be a JSON mapping")
    plan_digest = context.get("plan_sha256")
    if not isinstance(plan_digest, str) or not _HASH.fullmatch(plan_digest):
        raise CheckpointError("the context must contain the expected plan_sha256")
    if not isinstance(shapes, dict) or not shapes:
        raise CheckpointError("at least one expected matrix is required")
    if any(not isinstance(name, str) or not name for name in shapes):
        raise CheckpointError("matrix labels must be nonempty strings")
    symmetric = set(symmetric)
    if not symmetric <= shapes.keys():
        raise CheckpointError("unrecognized symmetric matrix label")
    matrices = []
    for name, shape in sorted(shapes.items()):
        if (not isinstance(shape, (list, tuple)) or len(shape) != 2
                or any(type(size) is not int for size in shape)
                or shape[0] < 1 or shape[1] < 0):
            raise CheckpointError("invalid expected matrix dimensions")
        rows, cols = shape
        if name in symmetric and rows != cols:
            raise CheckpointError("symmetric storage requires a square matrix")
        matrices.append([name, rows, cols, name in symmetric])
    return {"schema": SCHEMA, "context": context, "matrices": matrices}


def _pack(ball):
    if not ball.is_finite():
        raise CheckpointError("checkpoints require finite Arb balls")
    midpoint = tuple(map(int, ball.mid().man_exp()))
    radius = tuple(map(int, ball.rad().man_exp()))
    return (*midpoint, *radius)


def _unpack(entry):
    if not isinstance(entry, list) or len(entry) != 4 or any(type(x) is not int for x in entry):
        raise CheckpointError("invalid dyadic midpoint or radius")
    m, e, r, rexp = entry
    if r < 0:
        raise CheckpointError("negative stored radius")
    ball = arb((m, e), (r, rexp))
    if not ball.is_finite():
        raise CheckpointError("nonfinite restored ball")
    # The midpoint is exact. The Arb magnitude constructor may enlarge the
    # exact nonnegative dyadic radius but must never round it down.
    if not (ball.mid() == arb((m, e)) and ball.rad() >= arb((r, rexp))):
        raise CheckpointError("restoration would change the midpoint or narrow the radius")
    return ball


def _read_line(stream, limit):
    line = stream.readline(limit + 1)
    if len(line) > limit or not line.endswith(b"\n"):
        raise CheckpointError("missing, truncated, or oversized checkpoint record")
    return line


def _read_fields(row):
    try:
        return json.loads(row)
    except (ValueError, UnicodeError) as exc:
        raise CheckpointError("invalid JSON in checkpoint row") from exc


def save_checkpoint(path, matrices, *, context, symmetric=()):
    """Save matrices by atomic rename and return the uncompressed data SHA-256."""
    if not isinstance(matrices, dict) or any(not isinstance(m, arb_mat) for m in matrices.values()):
        raise CheckpointError("checkpoint matrices must be an Arb matrix mapping")
    shapes = {name: (matrix.nrows(), matrix.ncols()) for name, matrix in matrices.items()}
    header = _header(context, shapes, symmetric)
    header_line = _line(header)
    if len(header_line) > _HEADER_LIMIT:
        raise CheckpointError("checkpoint header exceeds the format limit")

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    digest = sha256(header_line)
    temporary_path = None
    try:
        with NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", delete=False) as temp:
            temporary_path = Path(temp.name)
            with gzip.GzipFile(fileobj=temp, mode="wb", filename="", mtime=0, compresslevel=4) as stream:
                stream.write(header_line)
                for name, rows, cols, triangular in header["matrices"]:
                    matrix = matrices[name]
                    for i in range(rows):
                        entries = []
                        for j in range(i + 1 if triangular else cols):
                            entry = _pack(matrix[i, j])
                            if triangular and i != j and entry != _pack(matrix[j, i]):
                                raise CheckpointError("triangular storage would discard distinct recints")
                            entries.append(entry)
                        row = _line([name, i, entries])
                        if len(row) > _ROW_LIMIT:
                            raise CheckpointError("checkpoint row exceeds the format limit")
                        digest.update(row)
                        stream.write(row)
                stream.write(_line({"sha256": digest.hexdigest()}))
            temp.flush()
            os.fsync(temp.fileno())
        temporary_path.replace(path)
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)
    return digest.hexdigest()


def load_checkpoint(path, *, context, shapes, symmetric=(), expected_sha256=None, live=None):
    """Restore enclosing balls after checking the plan, dimensions, and digest.

    Only one compressed row is decoded at a time. The return value is
    (matrices, digest). Supply an external expected digest when one is
    available from a reviewed publication or local trusted run. When live
    matrices are supplied, check each restored ball against them and return
    the live mapping without allocating a second set of dense matrices.
    """
    header = _header(context, shapes, symmetric)
    expected_header = _line(header)
    if len(expected_header) > _HEADER_LIMIT:
        raise CheckpointError("checkpoint header exceeds the format limit")
    if expected_sha256 is not None and (not isinstance(expected_sha256, str)
                                        or not _HASH.fullmatch(expected_sha256)):
        raise CheckpointError("invalid expected checkpoint SHA-256")
    if live is not None and (not isinstance(live, dict) or set(live) != set(shapes)
                             or any(not isinstance(m, arb_mat) or (m.nrows(), m.ncols()) != tuple(shapes[k])
                                    for k, m in live.items())):
        raise CheckpointError("live matrices must match the expected labels and dimensions")
    try:
        with gzip.open(path, "rb") as stream:
            header_line = _read_line(stream, _HEADER_LIMIT)
            if header_line != expected_header:
                raise CheckpointError("checkpoint context or expected shapes differ")
            digest = sha256(header_line)
            matrices = {}
            for name, rows, cols, triangular in header["matrices"]:
                matrix = arb_mat(rows, cols) if live is None else live[name]
                for i in range(rows):
                    row = _read_line(stream, _ROW_LIMIT)
                    digest.update(row)
                    fields = _read_fields(row)
                    if (not isinstance(fields, list) or len(fields) != 3 or fields[0] != name
                            or type(fields[1]) is not int or fields[1] != i
                            or not isinstance(fields[2], list)
                            or len(fields[2]) != (i + 1 if triangular else cols)):
                        raise CheckpointError("invalid checkpoint row label, order, or length")
                    for j, entry in enumerate(fields[2]):
                        value = _unpack(entry)
                        if live is None:
                            matrix[i, j] = value
                            if triangular and i != j:
                                matrix[j, i] = value
                        elif not (value.contains(matrix[i, j]) and
                                  (not triangular or i == j or value.contains(matrix[j, i]))):
                            raise CheckpointError("restored ball does not enclose the live interval")
                matrices[name] = matrix
            actual = digest.hexdigest()
            if _read_line(stream, _HEADER_LIMIT) != _line({"sha256": actual}):
                raise CheckpointError("checkpoint payload SHA-256 mismatch")
            if expected_sha256 is not None and expected_sha256 != actual:
                raise CheckpointError("checkpoint SHA-256 differs from the external digest")
            if stream.read(1):
                raise CheckpointError("trailing data after checkpoint digest")
    except (EOFError, gzip.BadGzipFile, zlib.error, OverflowError) as exc:
        raise CheckpointError("corrupt compressed checkpoint") from exc
    return matrices, actual
