"""Compare full discrete B/D checkpoints on exact dyadic endpoints."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

from .scheduler import GL144_SHA, MAX_JSON, SOURCE_PINS, atomic_json, read_endpoint, require, unique


def checkpoint(raw, expected_sha):
    actual_sha = sha256(raw).hexdigest()
    require(actual_sha == expected_sha, "checkpoint SHA-256 differs")
    with gzip.GzipFile(fileobj=BytesIO(raw)) as stream:
        text = stream.read(MAX_JSON + 1)
    require(len(text) <= MAX_JSON, "checkpoint JSON exceeds admitted size")
    record = json.loads(text, object_pairs_hook=unique)
    context = record["context"]
    require(record["full_panel"] is True and context["node_indices"] == list(range(144)),
            "whole-panel coverage required")
    require(record["C"] == [] and context["factor_sha256"] is None,
            "expected raw B/D coordinates")
    require(all(context[key] == pin for key, pin in SOURCE_PINS.items()), "source mismatch")
    return record


def compare_block(inner, outer, height, columns=50):
    require(len(inner) == len(outer) == height, "block row count")
    same = contained = reverse = overlapping = 0
    disjoint = []
    inner_width = outer_width = Fraction(0)
    for i, (left_row, right_row) in enumerate(zip(inner, outer, strict=True)):
        require(len(left_row) == len(right_row) == columns, "block column count")
        for j, ((iap, ibp), (oap, obp)) in enumerate(zip(left_row, right_row, strict=True)):
            endpoints = list(map(read_endpoint, (iap, ibp, oap, obp)))
            exponent = min(e for _, e in endpoints)
            ia, ib, oa, ob = (v << (e - exponent) for v, e in endpoints)
            require(ia <= ib and oa <= ob, "reversed interval")
            same += int(ia == oa and ib == ob)
            contained += int(oa <= ia and ib <= ob)
            reverse += int(ia <= oa and ob <= ib)
            if ia <= ob and oa <= ib:
                overlapping += 1
            else:
                disjoint.append([i, j])
            scale = Fraction(2) ** exponent
            inner_width = max(inner_width, (ib - ia) * scale)
            outer_width = max(outer_width, (ob - oa) * scale)
    return {"entries": height * columns, "overlapping": overlapping, "equal_endpoints": same,
            "cylindrical_inside_spherical": contained, "spherical_inside_cylindrical": reverse,
            "disjoint_indices": disjoint, "max_width_cylindrical_exact": str(inner_width),
            "max_width_spherical_exact": str(outer_width)}


def compare(cylindrical, spherical, *, cylindrical_sha, spherical_sha):
    c, s = cylindrical["context"], spherical["context"]
    fields = ("panel", "interval", "beta_exact", "bits", "node_indices", *SOURCE_PINS)
    require(all(c[key] == s[key] for key in fields) and c["bits"] == 768, "panel source differs")
    require(c["backend"] == "cylindrical" and s["backend"] == "historical", "different routes required")
    require(c["rule_source_compatible"] is True and c["source_rule_sha256"] == GL144_SHA,
            "cylindrical route must use the bound rule")
    blocks = {}
    for name, height in (("B", 612), ("D", 50)):
        require(len(cylindrical[name]) == len(spherical[name]) == 2, "missing parity")
        blocks[name] = [compare_block(x, y, height) for x, y in zip(cylindrical[name], spherical[name], strict=True)]
    return {"schema": "NUMERIA.P93V186.BD_ROUTE_COMPARISON.1", "panel": c["panel"], "GL_nodes": 144,
            "sha256": {"cylindrical": cylindrical_sha, "spherical": spherical_sha}, "blocks": blocks,
            "cylindrical_rule_source_binding": True, "historical_C_D_compared": False,
            "head650_release": False, "crossing_certified": False, "RH_certified": False}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cylindrical", required=True, type=Path)
    cli.add_argument("--spherical", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path)
    args = cli.parse_args()
    c_pin, s_pin = (path.with_name(path.name.removesuffix(".json.gz") + ".sha256").read_text().strip()
                    for path in (args.cylindrical, args.spherical))
    c, s = checkpoint(args.cylindrical.read_bytes(), c_pin), checkpoint(args.spherical.read_bytes(), s_pin)
    atomic_json(args.out, compare(c, s, cylindrical_sha=c_pin, spherical_sha=s_pin))


if __name__ == "__main__":
    main()
