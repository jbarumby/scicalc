"""Exact endpoint arithmetic for authenticated C/D sums in diag(R,I) coordinates."""

import argparse
import gzip
import json
from math import isqrt
from pathlib import Path
import re

from flint import fmpz_mat

from .audit import HASH, file_hash, reconstruct_partition

BITS = 768
PARITIES = ("even", "odd")
BLOCKS = ("C", "D")


def unique_json(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key}")
        result[key] = value
    return result


def lattice_integer(value):
    if type(value) is int:
        return value
    if isinstance(value, str) and re.fullmatch(r"0|-?[1-9][0-9]*", value):
        return int(value)
    raise ValueError("expected a canonical lattice integer")


def read_block(rows, shape, symmetric):
    n, m = shape
    if len(rows) != n or any(len(row) != m for row in rows):
        raise ValueError(f"expected shape {shape}")
    lows, highs = [], []
    for row in rows:
        for pair in row:
            if not isinstance(pair, list) or len(pair) != 2:
                raise ValueError("expected an endpoint pair")
            low, high = map(lattice_integer, pair)
            if low > high:
                raise ValueError("reversed interval")
            lows.append(low)
            highs.append(high)
    lower = fmpz_mat(n, m, lows)
    upper = fmpz_mat(n, m, highs)
    if symmetric and (lower != lower.transpose() or upper != upper.transpose()):
        raise ValueError("asymmetric D enclosure")
    return lower, upper


def read_receipt(document, *, old_modes=612, new_modes=50):
    """Validate a lossless adapter's receipt, never the adapter's mathematical source."""
    if document.get("lattice_bits") != BITS or document.get("coordinates") != "diag(R,I)":
        raise ValueError("wrong interval scale or coordinate system")
    context = document.get("context_sha256")
    if not isinstance(context, str) or re.fullmatch(HASH, context) is None:
        raise ValueError("missing context digest")
    panels = document["panels"]
    if (
        any(type(panel) is not int or not 0 <= panel < 349 for panel in panels)
        or sorted(set(panels)) != panels
    ):
        raise ValueError("invalid or repeated panel IDs")
    blocks = document["blocks"]
    if set(blocks) != set(PARITIES) or any(set(blocks[p]) != set(BLOCKS) for p in PARITIES):
        raise ValueError("expected C and D for each parity")
    shapes = {"C": (old_modes, new_modes), "D": (new_modes, new_modes)}
    matrices = {
        (p, b): read_block(blocks[p][b], shapes[b], b == "D")
        for p in PARITIES for b in BLOCKS
    }
    return context, set(panels), matrices


def check_consolidation(prior, increment, total):
    old_context, old_panels, old = prior
    new_context, new_panels, new = increment
    total_context, total_panels, summed = total
    if old_context != new_context or old_context != total_context:
        raise ValueError("incompatible source, panels schedule, or congruence")
    if old_panels & new_panels or total_panels != old_panels | new_panels:
        raise ValueError("overlap or missing panels in consolidation")
    for key, (low, high) in summed.items():
        if low != old[key][0] + new[key][0] or high != old[key][1] + new[key][1]:
            raise ValueError(f"wrong exact cumulative endpoints for {key}")
    return len(total_panels)


def block_difference(enclosure, candidate):
    """Return a worst-case Frobenius difference, even when intervals overlap."""
    low, high = enclosure
    other_low, other_high = candidate
    n, m = low.nrows(), low.ncols()
    if (n, m) != (other_low.nrows(), other_low.ncols()):
        raise ValueError("candidate block shape differs")
    sum_squares, disjoint = 0, 0
    for i in range(n):
        for j in range(m):
            diff_low = int(low[i, j] - other_high[i, j])
            diff_high = int(high[i, j] - other_low[i, j])
            disjoint += diff_low > 0 or diff_high < 0
            sum_squares += max(abs(diff_low), abs(diff_high)) ** 2
    norm_lattice = isqrt(sum_squares)
    if norm_lattice ** 2 < sum_squares:
        norm_lattice += 1
    return {"frobenius_upper_lattice": str(norm_lattice), "disjoint_entries": disjoint}


def compare(total, candidate):
    total_context, total_panels, total_blocks = total
    candidate_context, candidate_panels, candidate_blocks = candidate
    if total_context != candidate_context or total_panels != candidate_panels:
        raise ValueError("comparison must use like coordinates and the same contribution")
    report = {}
    for p in PARITIES:
        diffs = {b: block_difference(total_blocks[p, b], candidate_blocks[p, b]) for b in BLOCKS}
        joint = sum(int(result["frobenius_upper_lattice"]) for result in diffs.values())
        report[p] = {"blocks": diffs, "joint_operator_upper_lattice": str(joint)}
    return report


def load(path, checksum):
    if file_hash(path) != checksum:
        raise ValueError(f"receipt SHA-256 mismatch for {path}")
    open_receipt = gzip.open if path.suffix == ".gz" else Path.open
    with open_receipt(path, "rt" if path.suffix == ".gz" else "r", encoding="utf-8") as stream:
        return read_receipt(json.load(stream, object_pairs_hook=unique_json))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("prior", "increment", "total"):
        parser.add_argument(f"--{name}", type=Path, required=True)
        parser.add_argument(f"--{name}-sha256", required=True)
    parser.add_argument("--candidate", type=Path)
    parser.add_argument("--candidate-sha256")
    args = parser.parse_args()
    if (args.candidate is None) != (args.candidate_sha256 is None):
        parser.error("--candidate and --candidate-sha256 must be supplied together")
    prior = load(args.prior, args.prior_sha256)
    increment = load(args.increment, args.increment_sha256)
    total = load(args.total, args.total_sha256)
    count = check_consolidation(prior, increment, total)
    expected = set(reconstruct_partition()["assembled_reported"])
    if increment[1] != set(range(110, 115)) or total[1] != expected:
        raise ValueError("receipt coverage is not the V182 increment and total")
    result = {"endpoint_sum_replayed": True, "panel_count": count}
    if args.candidate is not None:
        result["normalized_discrete_candidate_comparison"] = compare(total, load(args.candidate, args.candidate_sha256))
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
