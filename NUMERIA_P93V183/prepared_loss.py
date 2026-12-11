"""Verify the original V97 prepared ZIP and recover its two scalar losses."""

import argparse
from fractions import Fraction
from gzip import GzipFile
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import sys
from zipfile import ZipFile


ZIP_SIZE = 113217795
ZIP_SHA = "4c2ee26a2e82351d3d849eb42c9dfad0dae14d64b5d448c37e1a4504f49da937"
MEMBERS = {
    "prepared.json.gz": "1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82",
    "nodes.json": "1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a",
    "refined-gram.json": "04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a",
    "release.json": "749cb304a7398eb1268c6d59ce3b2facb641d57b8de166e513739175e8686a80",
    "replay.log": "af94a4b8472ef7ca10a4f2faee44326cf4ee880dd075e2c627adbaed8c3e36ee",
}
MARKER = b'"head_before_ordinary":['
BRACKETS = re.compile(rb"[\[\]]")
NUMERIC_ARRAY = b'0123456789+-.,"[] \t\r\n'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fingerprint(stream):
    digest = sha256()
    size = 0
    while part := stream.read(1 << 19):
        digest.update(part)
        size += len(part)
    return size, digest.hexdigest()


def compact_record(stream):
    """Read the compact V97 record while skipping its two dense dyadic arrays."""
    pending = b""
    kept = bytearray()
    depth = count = 0
    while block := stream.read(1 << 18):
        data = pending + block
        pending = b""
        while data:
            if not depth:
                start = data.find(MARKER)
                if start < 0:
                    split = max(0, len(data) - len(MARKER) + 1)
                    kept.extend(data[:split])
                    pending = data[split:]
                    break
                stop = start + len(MARKER)
                kept.extend(data[:stop] + b"]")
                data = data[stop:]
                depth = 1
                count += 1
            else:
                delta = data.count(b"[") - data.count(b"]")
                if depth + delta > 0 and not data.translate(None, NUMERIC_ARRAY):
                    depth += delta
                    break
                for match in BRACKETS.finditer(data):
                    depth += 1 if match.group() == b"[" else -1
                    if not depth:
                        stop = match.end()
                        require(not data[:stop].translate(None, NUMERIC_ARRAY), "malformed V97 recint array")
                        data = data[stop:]
                        break
                else:
                    raise ValueError("V97 recint array did not terminate")
        require(len(kept) < 1 << 20, "V97 retained record is too large")
    require(not depth and count == 2, "V97 recint arrays differ from the expected schema")
    kept.extend(pending)
    return json.loads(kept)


def extract(stream):
    require(fingerprint(stream) == (ZIP_SIZE, ZIP_SHA), "wrong V97 ZIP size or SHA-256")
    stream.seek(0)
    with ZipFile(stream) as archive:
        names = archive.namelist()
        require(len(names) == len(MEMBERS) and set(names) == set(MEMBERS), "wrong V97 ZIP members")
        for name, expected in MEMBERS.items():
            with archive.open(name) as source:
                require(fingerprint(source)[1] == expected, f"wrong SHA-256 for {name}")
        release = json.loads(archive.read("release.json"))
        with archive.open("prepared.json.gz") as compressed, GzipFile(fileobj=compressed) as source:
            data = compact_record(source)
    require(release == {"release": True, "prepared_sha256": MEMBERS["prepared.json.gz"],
                        "gram_sha256": MEMBERS["refined-gram.json"], "nodes_sha256": MEMBERS["nodes.json"]},
            "wrong V97 release linkage")
    require(data["schema"] == "NUMERIA.P93V97.PREPARED.1" and (data["modes"], data["rank"], data["bits"]) == (600, 12, 768)
            and data["release_ordinary_shards"] is True, "wrong V97 prepared context")
    require(data["gram_sha256"] == release["gram_sha256"] and data["nodes_sha256"] == release["nodes_sha256"]
            and [row["parity"] for row in data["parities"]] == [0, 1], "wrong V97 prepared basis identity")
    rows = []
    for row in data["parities"]:
        point = row["loss_before_ordinary_upper_dyadic"]
        mantissa, exponent = point
        require(type(mantissa) is str and re.fullmatch(r"[1-9][0-9]*", mantissa) is not None
                and type(exponent) is int and Fraction(int(mantissa)) * Fraction(2)**exponent > 0,
                "wrong V97 scalar loss endpoint")
        rows.append({"parity": row["parity"], "loss_before_ordinary_upper_dyadic": point})
    return {
        "schema": "NUMERIA.P93V183.V97_PREPARED_LOSS.1", "repository": "jbarumby/scicalc",
        "run_id": 47713210317, "commit": "f0be347e9bf33ce37e1e094308253d61df189557", "artifact_id": 16018465470,
        "archive_bytes": ZIP_SIZE, "archive_sha256": ZIP_SHA, "archive_member_sha256": MEMBERS,
        "prepared_record_path": "prepared.json.gz", "prepared_schema": data["schema"],
        "width_exact": data["width_exact"], "legendre_modes_per_parity": data["modes"],
        "moment_directions_per_parity": data["rank"], "bits": data["bits"],
        "nodes_per_exceptional_block": data["nodes"], "parities": rows,
        "scope": "authenticated scalar loss in the V97 preparation before the ordinary operator, in its original basis",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip", required=True, type=Path, help="original ZIP path, or - for standard input")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    archive = BytesIO(sys.stdin.buffer.read(ZIP_SIZE + 1)) if str(args.zip) == "-" else args.zip.open("rb")
    with archive:
        record = extract(archive)
    if args.verify:
        require(record == json.loads(args.verify.read_bytes()), "V97 prepared loss record differs")
        print(f"Verified {args.verify}")
    else:
        args.out.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
