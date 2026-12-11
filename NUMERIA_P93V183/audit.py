"""Audit the public V182 evidence and optionally authenticate the original files."""

import argparse
import hashlib
import json
from functools import partial
from fractions import Fraction
from pathlib import Path, PurePosixPath
import re
import stat
import zipfile

BASE = "dd3f7cc6246277875b19bb3e1c4fb8101f888a58"
HERE = Path(__file__).resolve().parent
REPO = HERE.parent
HASH = r"[0-9a-f]{64}"
PREVIOUS = re.compile(
    rf"prior (?:V143 )?ledger (?:SHA256 )?({HASH}); prior sum ({HASH})", re.I
)
CURRENT = re.compile(rf"new ledger ({HASH}); (?:new )?sum ({HASH})", re.I)


def digest(stream):
    result = hashlib.sha256()
    for chunk in iter(partial(stream.read, 1 << 20), b""):
        result.update(chunk)
    return result.hexdigest()


def file_hash(path):
    with path.open("rb") as stream:
        return digest(stream)


def read_pins(path):
    pins = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        match = re.fullmatch(rf"({HASH})  (.+)", line)
        if match is None:
            raise ValueError(f"invalid checksum line in {path}")
        checksum, name = match.groups()
        validate_name(name)
        if name in pins:
            raise ValueError(f"duplicate checksum path {name}")
        pins[name] = checksum
    if not pins:
        raise ValueError("empty checksum manifest")
    return pins


def validate_name(name):
    path = PurePosixPath(name)
    if (
        path.is_absolute()
        or len(path.parts) == 0
        or ".." in path.parts
        or "\\" in name
        or path.as_posix() != name
    ):
        raise ValueError(f"unsafe or ambiguous evidence path {name!r}")


def authenticate_zip(path, expected_manifest_count=None):
    """Hash each declared member without extracting or running any archive code."""
    with zipfile.ZipFile(path) as archive:
        members = {}
        for member in archive.infolist():
            name = member.filename.rstrip("/")
            validate_name(name)
            if stat.S_ISLNK(member.external_attr >> 16):
                raise ValueError(f"symlink in archive {path}")
            if not member.is_dir():
                if name in members:
                    raise ValueError(f"duplicate ZIP member {name}")
                members[name] = member
        manifests = [name for name in members if PurePosixPath(name).name == "SHA256SUMS"]
        if len(manifests) != 1:
            raise ValueError(f"expected one checksum manifest in {path}")
        manifest = manifests[0]
        prefix = PurePosixPath(manifest).parent
        checked = set()
        for line in archive.read(manifest).decode("utf-8").splitlines():
            match = re.fullmatch(rf"({HASH}) [ *](.+)", line)
            if match is None:
                raise ValueError(f"invalid ZIP checksum line in {path}")
            checksum, name = match.groups()
            # sha256sum sometimes emits ./ before the filename.
            name = name.removeprefix("./")
            validate_name(name)
            name = (prefix / name).as_posix()
            if name in checked or name not in members or name == manifest:
                raise ValueError(f"ambiguous or missing manifest member {name}")
            with archive.open(members[name]) as stream:
                if digest(stream) != checksum:
                    raise ValueError(f"internal checksum mismatch for {name}")
            checked.add(name)
        if not checked or (expected_manifest_count is not None and len(checked) != expected_manifest_count):
            raise ValueError(f"unexpected manifest size in {path}")
        if checked != set(members) - {manifest}:
            raise ValueError(f"unlisted ZIP file in {path}")
        return sorted(checked)


def check_public_sources(root, pins_path):
    files = read_pins(pins_path)
    for name, pin in files.items():
        if file_hash(root / name) != pin:
            raise ValueError(f"public source SHA-256 mismatch: {name}")
    return files


def report_chain(root):
    """Check equality of reported digest references, not the absent payloads."""
    start = (root / "NUMERIA_P93V143/README.md").read_text(encoding="utf-8")
    match = re.search(rf"ledger[.]json ({HASH}); sum-CD[.]json[.]gz ({HASH})", start)
    if match is None:
        raise ValueError("missing V143 sum and ledger references")
    previous = match.groups()
    chain = []
    for version in range(144, 183):
        report = (root / f"NUMERIA_P93V{version}/README.md").read_text(encoding="utf-8")
        refs = PREVIOUS.findall(report)
        outputs = CURRENT.findall(report)
        if refs != [previous] or len(outputs) != 1:
            raise ValueError(f"reported hash chain discontinuity at V{version}")
        previous = outputs[0]
        chain.append({"version": version, "ledger_sha256": previous[0], "sum_sha256": previous[1]})
    return chain


def reconstruct_partition():
    """Panel indices inferred from V135, V141 and V182; not raw ledger evidence."""
    universe = set(range(349))
    analytic = set(range(93)) | {96, 97}
    localized = set(range(103, 109))
    assembled = universe - (analytic | localized)
    if analytic & localized or len(assembled) != 248 or not set(range(109, 349)) <= assembled:
        raise ValueError("inconsistent reported panel partition")
    return {
        "origin": "published_reports_v135_v141_v182",
        "original_ledger_replayed": False,
        "analytic_omission_conditional": sorted(analytic),
        "localized_omission_conditional": sorted(localized),
        "assembled_reported": sorted(assembled),
        "pending_reported": [],
        "total_reported": len(universe),
        "nodes_per_panel": 144,
        "assembled_nodes_reported": 144 * len(assembled),
    }


def find_external(directory, item):
    """For archival volumes whose filename is unpublished, identify by byte hash."""
    if directory is None:
        return None
    if item.get("file") is not None:
        path = directory / item["file"]
        return path if path.is_file() else None
    extension = "*.zip" if item.get("zip") else "*.json"
    for path in sorted(directory.glob(extension)):
        if path.is_file() and file_hash(path) == item["sha256"]:
            return path
    return None


def external_inventory(path, registry):
    records = []
    for item in registry:
        entry = dict(item)
        candidate = find_external(path, item)
        if candidate is None:
            entry["bytes_authenticated"] = False
        else:
            if file_hash(candidate) != item["sha256"]:
                raise ValueError(f"external SHA-256 mismatch for {item['id']}")
            if "bytes" in item and candidate.stat().st_size != item["bytes"]:
                raise ValueError(f"external size mismatch for {item['id']}")
            if item.get("zip"):
                names = authenticate_zip(candidate, item.get("manifest_count"))
                entry["manifest_members_authenticated"] = len(names)
            entry["bytes_authenticated"] = True
        records.append(entry)
    return records


def ledger(root, archives):
    source_pins = check_public_sources(root, HERE / "SOURCE_SHA256SUMS")
    chain = report_chain(root)
    registry = json.loads((HERE / "external.json").read_text(encoding="utf-8"))
    external = external_inventory(archives, registry)
    pins = {entry["id"]: entry["sha256"] for entry in external}
    if (chain[-1]["ledger_sha256"], chain[-1]["sum_sha256"]) != (
        pins["v182-ledger"], pins["v182-sum"]
    ):
        raise ValueError("external V182 ledger and C/D pins differ from the published report")
    if (chain[-2]["ledger_sha256"], chain[-2]["sum_sha256"]) != (
        pins["v181-ledger"], pins["v181-sum"]
    ):
        raise ValueError("external V181 ledger and C/D pins differ from the published report")
    return {
        "p93_version": 183,
        "base_commit": BASE,
        "public_sources_sha256": source_pins,
        "reported_hash_chain": chain,
        "panel_partition": reconstruct_partition(),
        "external_evidence": external,
        "unidentified_inputs": [
            "V118 parity candidate blocks and their original manifest",
            "V122 exact R, old head input and binding to directly assembled C",
            "exact edge, pole, metric, scalar and reserve blocks in the same coordinates",
            "independent final GL144 integrand and candidate comparison",
        ],
        "tau": "23/8192",
        "tau_prime": "47/16384",
        "tau_prime_minus_tau": str(Fraction(47, 16384) - Fraction(23, 8192)),
        "full_v182_consolidation_replayed": False,
        "candidate_quadrature_replayed": False,
        "regular_coverage_complete": False,
        "head650_release": False,
        "crossing_certified": False,
        "RH_certified": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=REPO)
    parser.add_argument("--archive-dir", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.archive_dir is not None and not args.archive_dir.is_dir():
        parser.error("--archive-dir must be a directory")
    result = ledger(args.root, args.archive_dir)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
