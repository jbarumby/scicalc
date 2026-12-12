"""Verify original V182 checkpoint volumes and replay their C/D endpoint sums."""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from fractions import Fraction
import gzip
import hashlib
from io import BytesIO
import json
from pathlib import Path, PurePosixPath

from NUMERIA_P93V183.beta import panel_schedule
from .replay_v182 import (
    CHECKPOINTS as VOLUME_PINS, MEMBER_SHA, R_SHA as R_PIN,
    ZIP_SHA as PRINCIPAL_SHA, ZIP_SIZE as PRINCIPAL_SIZE, canonical_gzip,
)
import re
import stat
import zipfile


LEDGER_PIN = MEMBER_SHA["final/ledger.json"]
INCREMENT_PIN = MEMBER_SHA["final/band1_partial-CD.json.gz"]
GZIP_LIMIT = 64 << 20
GL144_PIN = "492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5"
V143_DIRECT_PIN = "b43aa1b4dd11b2fec39a72c54858ca4457b1261b22778463d305799965aa5a47"
VOLUME_PANELS = dict(zip(VOLUME_PINS, ((110, 111, 112), (113, 114)), strict=True))
PANELS = (110, 111, 112, 113, 114)
STARTS = (0, 24, 48)
GROUP_SCHEMA = "NUMERIA.P93V142.DIRECT_CONGRUENCE.1"
INCREMENT_SCHEMA = "NUMERIA.P93V182.CD_BAND1_PARTIAL.1"
SHAPES = {"0_C": (612, 50), "0_D": (50, 50), "1_C": (612, 50), "1_D": (50, 50)}
SCALE = 1 << 768
HEX = re.compile(r"[0-9a-f]{64}")
INTEGER = re.compile(r"0|-?[1-9][0-9]*")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def unique_object(pairs):
    obj = {}
    for key, value in pairs:
        require(key not in obj, f"duplicate JSON member: {key}")
        obj[key] = value
    return obj


def load_json(raw):
    doc = json.loads(raw, object_pairs_hook=unique_object)
    require(type(doc) is dict, "expected a JSON object")
    return doc


def canonical_json(doc):
    return (json.dumps(doc, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def read_gzip(raw):
    require(len(raw) <= GZIP_LIMIT, "oversized compressed checkpoint")
    with gzip.GzipFile(fileobj=BytesIO(raw)) as fh:
        body = fh.read(GZIP_LIMIT + 1)
    require(len(body) <= GZIP_LIMIT, "oversized expanded checkpoint")
    return load_json(body)


def group_record(panel, start, digest):
    return {"panel": panel, "start": start, "stop": start + 24,
            "path": f"p{panel}-g{start:02d}.json.gz", "sha256": digest}


def grid():
    bands = (0, 500, 1000, 2000, 3000, 4000, 4250, 4500)
    entries = [(Fraction(lo), Fraction(hi), next(
        index for index, (left, right) in enumerate(zip(bands, bands[1:])) if left <= lo < hi <= right
    )) for lo, hi in panel_schedule()]
    require(len(entries) == 349, "invalid reconstructed original grid")
    require([entries[p] for p in PANELS] == [(736 + 16*i, 752 + 16*i, 1) for i in range(5)], "unexpected bounds on V182 panels")
    return entries


def source_grid(path):
    """Optionally bind exact original GL144 bytes as well as the reconstructed grid."""
    expected = grid()
    if path is None:
        return expected, None
    raw = Path(path).read_bytes()
    require(sha(raw) == GL144_PIN, "original V123 GL144 SHA-256 mismatch")
    doc = load_json(raw)
    require(doc.get("rule_order") == 144 and doc.get("positive_weight_count") == 144, "unexpected original GL144 rule")
    panels = doc.get("panels")
    require(type(panels) is list, "invalid original GL144 panel list")
    require([(Fraction(lo), Fraction(hi), band) for lo, hi, band in panels] == expected, "GL144 panel grid differs")
    return expected, panels


def authenticate_source(path, pin, label):
    if path is None:
        return False
    with Path(path).open("rb") as handle:
        require(hashlib.file_digest(handle, "sha256").hexdigest() == pin, f"{label} SHA-256 mismatch")
    return True


def safe_path(name):
    path = PurePosixPath(name)
    return bool(path.parts) and not path.is_absolute() and ".." not in path.parts and "\\" not in name and str(path) == name


def archive_files(archive):
    files = {}
    seen = set()
    for info in archive.infolist():
        name = info.filename.rstrip("/") if info.is_dir() else info.filename
        require(safe_path(name) and name not in seen, f"unsafe or duplicate ZIP member: {info.filename}")
        seen.add(name)
        mode = stat.S_IFMT(info.external_attr >> 16)
        require(mode in (0, stat.S_IFDIR if info.is_dir() else stat.S_IFREG), f"unexpected ZIP member type: {info.filename}")
        if not info.is_dir():
            files[name] = info
    return files


def check_volume_manifest(archive):
    files = archive_files(archive)
    names = [name for name in files if PurePosixPath(name).name == "SHA256SUMS"]
    require(len(names) == 1, "checkpoint volume must contain one SHA256SUMS")
    manifest = names[0]
    root = PurePosixPath(manifest).parent
    prefix = f"{root}/" if root != PurePosixPath(".") else ""
    require(files[manifest].file_size <= 1 << 20, "oversized checkpoint manifest")
    indexed = {}
    for line in archive.read(files[manifest]).decode("ascii").splitlines():
        match = re.fullmatch(r"([0-9a-f]{64}) [ *](.+)", line)
        require(match is not None, "invalid checkpoint SHA256SUMS record")
        digest, name = match.groups()
        name = name.removeprefix("./")
        require(safe_path(name), "unsafe checkpoint manifest path")
        member = prefix + name
        if member not in files and prefix and name.startswith(prefix):
            member = name
        require(member != manifest and member in files and member not in indexed, "invalid or duplicate checkpoint manifest member")
        indexed[member] = digest
    require(indexed.keys() == files.keys() - {manifest}, "checkpoint manifest does not cover the volume")
    for member, digest in indexed.items():
        require(files[member].file_size <= GZIP_LIMIT, f"oversized checkpoint volume member: {member}")
        with archive.open(files[member]) as handle:
            require(hashlib.file_digest(handle, "sha256").hexdigest() == digest, f"checkpoint member SHA-256 mismatch: {member}")
    return {member.removeprefix(prefix): (files[member], dig) for member, dig in indexed.items()}


def principal_evidence(path):
    with Path(path).open("rb") as source:
        source.seek(0, 2)
        require(source.tell() == PRINCIPAL_SIZE, "V182 principal ZIP length mismatch")
        source.seek(0)
        require(hashlib.file_digest(source, "sha256").hexdigest() == PRINCIPAL_SHA, "V182 principal ZIP SHA-256 mismatch")
        source.seek(0)
        with zipfile.ZipFile(source) as archive:
            indexed = archive_files(archive)
            ledger_raw = archive.read(indexed["final/ledger.json"])
            increment_raw = archive.read(indexed["final/band1_partial-CD.json.gz"])
            require(sha(ledger_raw) == LEDGER_PIN and sha(increment_raw) == INCREMENT_PIN, "V182 principal ledger or increment digest mismatch")
            require(load_json(archive.read(indexed["checkpoint-archives.json"])) == VOLUME_PINS, "checkpoint volume identity mismatch")
            ledger, increment = load_json(ledger_raw), read_gzip(increment_raw)
            groups = {}
            for panel in PANELS:
                for start in STARTS:
                    log_name = f"p{panel}-g{start:02d}.log"
                    log = archive.read(indexed[log_name]).decode("ascii")
                    match = re.fullmatch(r"completed (\d+) (\d+) ([0-9a-f]{64}) (\d+(?:\.\d+)?)\n?", log)
                    require(match is not None and (int(match[1]), int(match[2])) == (panel, start), f"bad historical completion log: {log_name}")
                    record = group_record(panel, start, match[3])
                    groups[record["path"]] = record
    require(ledger.get("schema") == "NUMERIA.P93V182.CD_SUM.1" and increment.get("schema") == INCREMENT_SCHEMA, "unexpected V182 evidence schema")
    require(ledger.get("band1_partial_sha256") == INCREMENT_PIN, "V182 ledger does not bind increment")
    require(increment.get("panels") == list(PANELS) and increment.get("head650_release") is False, "wrong V182 band identity")
    require(ledger.get("source_R_sha256") == increment.get("source_R_sha256") == R_PIN, "wrong R identity")
    require(ledger.get("groups") == increment.get("groups") == list(groups.values()), "group identities disagree with historical logs")
    return ledger, increment, increment_raw, groups


def decode_blocks(raw, shapes=SHAPES):
    require(type(raw) is dict and raw.keys() == shapes.keys(), "invalid C/D block keys")
    out = {}
    for key, (height, width) in shapes.items():
        rows = raw[key]
        require(type(rows) is list and len(rows) == height, f"{key}: wrong row count")
        matrix = []
        for row in rows:
            require(type(row) is list and len(row) == width, f"{key}: wrong column count")
            parsed = []
            for cell in row:
                require(type(cell) is list and len(cell) == 2 and all(
                    type(endpoint) is str and INTEGER.fullmatch(endpoint) for endpoint in cell
                ), f"{key}: invalid endpoint encoding")
                lo, hi = map(int, cell)
                require(lo <= hi, f"{key}: reversed endpoint order")
                parsed.append((lo, hi))
            matrix.append(parsed)
        if key.endswith("_D"):
            require(height == width and all(matrix[i][j] == matrix[j][i] for i in range(height) for j in range(i)), f"{key}: asymmetric D")
        out[key] = matrix
    return out


def encode_blocks(blocks):
    return {key: [[[str(lo), str(hi)] for lo, hi in row] for row in matrix] for key, matrix in blocks.items()}


def quantity(raw):
    require(type(raw) in (str, int), "expected exact rational encoding")
    return Fraction(raw)


def group_blocks(raw, identity, reconstructed_grid, source_panels, shapes=SHAPES):
    require(sha(raw) == identity["sha256"], f"group SHA-256 mismatch: {identity['path']}")
    group = read_gzip(raw)
    panel = identity["panel"]
    lo, hi, band = reconstructed_grid[panel]
    require(group.get("schema") == GROUP_SCHEMA and group.get("head650_release") is False, "wrong direct congruence group schema or release flag")
    for field in ("panel", "start", "stop"):
        require(type(group.get(field)) is int and group[field] == identity[field], f"group {field} identity mismatch")
    require(type(group.get("band")) is int and group["band"] == band == 1, "group band identity mismatch")
    require(group.get("source_R_sha256") == R_PIN, "group R identity mismatch")
    interval = group.get("interval")
    require(type(interval) is list and len(interval) == 2 and tuple(map(quantity, interval)) == (lo, hi), "group panel interval mismatch")
    if source_panels is not None:
        require(interval == source_panels[panel][:2] and band == source_panels[panel][2], "group coordinates differ from authenticated V123 bytes")
    parities = group.get("parities")
    require(type(parities) is list and len(parities) == 2, "wrong group parity count")
    require(all(type(row) is dict and type(row.get("parity")) is int for row in parities), "invalid group parity type")
    require([row["parity"] for row in parities] == [0, 1], "group parities are not ordered 0, 1")
    blocks = decode_blocks({f"{row['parity']}_{key}": row.get(key) for row in parities for key in ("C", "D")}, shapes)
    for row in parities:
        for key in ("C", "D"):
            actual = width(blocks[f"{row['parity']}_{key}"])
            require(quantity(row.get(key + "_width")) == Fraction(actual, SCALE), f"group {key} declared width differs")
    return blocks


def width(matrix):
    return max(hi - lo for row in matrix for lo, hi in row)


def metric(matrix):
    frobenius = sum(max(lo*lo, hi*hi) for row in matrix for lo, hi in row)
    return {
        "width_exact": str(Fraction(width(matrix), SCALE)),
        "frobenius_squared_upper_exact": str(Fraction(frobenius, SCALE**2)),
    }


def metrics(blocks):
    return {key: metric(matrix) for key, matrix in blocks.items()}


def add_blocks(lhs, rhs):
    require(lhs.keys() == rhs.keys(), "incompatible C/D block keys")
    return {
        key: [
            [(a + c, b + d) for (a, b), (c, d) in zip(left, right, strict=True)]
            for left, right in zip(lhs[key], rhs[key], strict=True)
        ]
        for key in lhs
    }


def verify_group_volume(archive, expected, panel_metrics, reconstructed_grid, source_panels, shapes=SHAPES):
    indexed = check_volume_manifest(archive)
    by_basename = {}
    for name, value in indexed.items():
        basename = PurePosixPath(name).name
        require(basename not in by_basename, f"ambiguous checkpoint basename: {basename}")
        by_basename[basename] = value
    contained = {name for name in by_basename if re.fullmatch(r"p[0-9]+-g[0-9]+\.json\.gz", name)}
    require(contained == expected.keys(), "checkpoint volume group coverage differs from its assigned panels")
    accumulators = {}
    for name, record in expected.items():
        info, manifest_digest = by_basename[name]
        require(manifest_digest == record["sha256"], f"volume manifest does not match principal group pin: {name}")
        blocks = group_blocks(archive.read(info), record, reconstructed_grid, source_panels, shapes)
        panel = record["panel"]
        accumulators[panel] = add_blocks(accumulators[panel], blocks) if panel in accumulators else blocks
    for panel, summed in accumulators.items():
        require(metrics(summed) == panel_metrics.get(str(panel)), f"recomputed exact metrics differ for panel {panel}")
    return accumulators


def finish_replay(panel_blocks, ledger, increment, increment_raw, shapes=SHAPES):
    require(tuple(sorted(panel_blocks)) == PANELS, "not all five original panels have been aggregated")
    total = panel_blocks[PANELS[0]]
    for panel in PANELS[1:]:
        total = add_blocks(total, panel_blocks[panel])
    require(metrics(total) == ledger.get("new_metrics"), "recomputed exact five-panel metrics differ from V182 ledger")
    require(total == decode_blocks(increment.get("blocks"), shapes), "forward checkpoint endpoint sum differs from archived aggregate")
    require(canonical_gzip({**increment, "blocks": encode_blocks(total)}) == increment_raw, "forward checkpoint endpoint sum does not reproduce V182 aggregate gzip bytes")


def replay(principal, volume_paths, gl144=None, *, direct_source=None, congruence=None):
    """Replay all supplied pinned checkpoints, with explicit complete or blocked status."""
    reconstructed_grid, source_panels = source_grid(gl144)
    ledger, increment, increment_raw, groups = principal_evidence(principal)
    direct_source_checked = authenticate_source(direct_source, V143_DIRECT_PIN, "original V143 direct.py")
    congruence_checked = authenticate_source(congruence, R_PIN, "original congruence R")
    report = {}
    panel_blocks = {}
    observed_volumes = set()
    volume_names_by_digest = {digest: name for name, digest in VOLUME_PINS.items()}
    for path in volume_paths:
        with Path(path).open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
            name = volume_names_by_digest.get(digest)
            require(name is not None, f"unrecognized V182 checkpoint volume SHA-256: {Path(path).name}: {digest}")
            require(name not in observed_volumes, f"duplicate V182 checkpoint volume: {name}")
            expected = {key: row for key, row in groups.items() if row["panel"] in VOLUME_PANELS[name]}
            handle.seek(0)
            with zipfile.ZipFile(handle) as archive:
                panel_blocks.update(verify_group_volume(archive, expected, ledger["panel_metrics"], reconstructed_grid, source_panels))
            observed_volumes.add(name)
    complete = observed_volumes == set(VOLUME_PINS)
    if complete:
        finish_replay(panel_blocks, ledger, increment, increment_raw)
    report.update(
        schema="NUMERIA.P93V185.V182_CHECKPOINT_REPLAY.1",
        status="exact_original_checkpoint_endpoint_replay" if complete else "blocked_missing_original_checkpoint_volumes",
        principal_sha256=PRINCIPAL_SHA,
        archived_increment_sha256=INCREMENT_PIN,
        authenticated_volume_names=sorted(observed_volumes),
        missing_original_volume_pins={key: value for key, value in VOLUME_PINS.items() if key not in observed_volumes},
        original_execution_group_records_checked=len(groups),
        original_checkpoints_replayed=len(panel_blocks) * len(STARTS),
        original_checkpoint_panels_replayed=sorted(panel_blocks),
        represented_gl144_nodes=len(panel_blocks) * 144,
        source_R_sha256=R_PIN,
        original_congruence_R_bytes_checked=congruence_checked,
        public_v143_direct_py_sha256=V143_DIRECT_PIN,
        original_direct_source_bytes_checked=direct_source_checked,
        archived_v123_gl144_sha256=GL144_PIN,
        original_v123_gl144_bytes_checked=source_panels is not None,
        aggregate_gzip_bytes_reproduced=complete,
        candidate_quadrature_replayed=False,
        head650_release=False,
        crossing_certified=False,
        RH_certified=False,
    )
    return report


def self_test():
    """Test the arithmetic and rejection paths with explicitly synthetic data."""
    from copy import deepcopy
    import unittest

    test_shapes = {"0_C": (3, 2), "0_D": (2, 2), "1_C": (3, 2), "1_D": (2, 2)}
    test_grid = grid()

    def fixture_block(key, offsets):
        parity = int(key[0])
        height, columns = test_shapes[key]
        return [
            [(sum(offset + (parity + 1)*i - j - 7 for offset in offsets),
              sum(offset + (parity + 1)*i - j - 4 for offset in offsets))
             if key.endswith("_C")
             else (sum(-offset + i + j for offset in offsets),
                   sum(-offset + i + j + 2 for offset in offsets))
             for j in range(columns)]
            for i in range(height)
        ]

    def fixture_group(panel, start):
        lo, hi, band = test_grid[panel]
        blocks = {key: fixture_block(key, [panel + start]) for key in test_shapes}
        encoded = encode_blocks(blocks)
        return {
            "schema": GROUP_SCHEMA, "panel": panel, "start": start, "stop": start+24,
            "band": band, "interval": [str(lo), str(hi)], "source_R_sha256": R_PIN,
            "head650_release": False, "parities": [
                {"parity": parity, "C": encoded[f"{parity}_C"], "D": encoded[f"{parity}_D"],
                 "C_width": str(Fraction(3, SCALE)), "D_width": str(Fraction(2, SCALE))}
                for parity in (0, 1)
            ],
        }

    def fixture_volume(panels):
        groups, members = {}, {}
        for panel in panels:
            for start in STARTS:
                raw = canonical_gzip(fixture_group(panel, start))
                record = group_record(panel, start, sha(raw))
                groups[record["path"]] = record
                members[record["path"]] = raw
        return groups, members

    def zipped(members, *, prefix="", unlisted=False, wrong_manifest=False):
        data = BytesIO()
        with zipfile.ZipFile(data, "w") as output:
            for key, raw in reversed(list(members.items())):
                output.writestr(prefix + key, raw)
            if unlisted:
                output.writestr(prefix + "unlisted.txt", "unexpected bytes")
            hashes = ("\n".join(f"{'0' * 64 if wrong_manifest else sha(raw)}  {key}" for key, raw in members.items()) + "\n")
            output.writestr(prefix + "SHA256SUMS", hashes)
        return zipfile.ZipFile(data)

    class CheckpointTests(unittest.TestCase):
        def test_all_15_groups_and_exact_five_panel_sum(self):
            all_groups, verified = {}, {}
            expected_metrics = {
                str(panel): {key: metric(fixture_block(key, [panel+s for s in STARTS])) for key in test_shapes}
                for panel in PANELS
            }
            for panels in VOLUME_PANELS.values():
                groups, members = fixture_volume(panels)
                all_groups.update(groups)
                with zipped(members, prefix="V182/") as archive:
                    verified.update(verify_group_volume(archive, groups, expected_metrics, test_grid, None, test_shapes))
            self.assertEqual(len(all_groups), 15)
            expected = {key: fixture_block(key, [p+s for p in PANELS for s in STARTS]) for key in test_shapes}
            increment = {"schema": INCREMENT_SCHEMA, "panels": list(PANELS), "blocks": encode_blocks(expected)}
            ledger = {"new_metrics": metrics(expected)}
            finish_replay(verified, ledger, increment, canonical_gzip(increment), test_shapes)
            with self.assertRaisesRegex(ValueError, "gzip bytes"):
                finish_replay(verified, ledger, increment, b"invalid saved bytes", test_shapes)
            tampered = deepcopy(increment)
            tampered["blocks"]["0_C"][0][0][1] = str(expected["0_C"][0][0][1] + 1)
            with self.assertRaisesRegex(ValueError, "checkpoint endpoint sum"):
                finish_replay(verified, ledger, tampered, canonical_gzip(tampered), test_shapes)

        def test_group_bytes_must_match_historical_pin(self):
            original = canonical_gzip(fixture_group(110, 0))
            with self.assertRaisesRegex(ValueError, "group SHA-256 mismatch"):
                group_blocks(original, group_record(110, 0, "0"*64), test_grid, None, test_shapes)

        def test_invalid_semantics_despite_matching_fixture_digest(self):
            cases = (
                ("schema", "wrong", "schema"),
                ("stop", 25, "stop identity"),
                ("band", 0, "band identity"),
                ("interval", [735, 752], "panel interval"),
                ("source_R_sha256", "0"*64, "R identity"),
                ("head650_release", True, "release flag"),
            )
            for key, value, error in cases:
                with self.subTest(key=key):
                    group = fixture_group(110, 0)
                    group[key] = value
                    raw = canonical_gzip(group)
                    with self.assertRaisesRegex(ValueError, error):
                        group_blocks(raw, group_record(110, 0, sha(raw)), test_grid, None, test_shapes)

        def test_invalid_endpoint_parity_symmetry_or_width(self):
            for test in ("encoding", "endpoint order", "parity", "asymmetric", "declared width"):
                with self.subTest(test=test):
                    group = fixture_group(110, 0)
                    first = group["parities"][0]
                    if test == "encoding":
                        first["C"][0][0][0] = "01"
                    elif test == "endpoint order":
                        first["C"][0][0].reverse()
                    elif test == "parity":
                        first["parity"] = False
                    elif test == "asymmetric":
                        first["D"][0][1] = ["0", "1"]
                    else:
                        first["D_width"] = "0"
                    raw = canonical_gzip(group)
                    with self.assertRaisesRegex(ValueError, test):
                        group_blocks(raw, group_record(110, 0, sha(raw)), test_grid, None, test_shapes)

        def test_bad_member_manifest(self):
            _, members = fixture_volume((110,))
            with zipped(members, unlisted=True) as archive, self.assertRaisesRegex(ValueError, "does not cover"):
                check_volume_manifest(archive)
            with zipped(members, wrong_manifest=True) as archive, self.assertRaisesRegex(ValueError, "member SHA-256"):
                check_volume_manifest(archive)

        def test_wrong_volume_coverage_or_panel_metrics(self):
            groups, members = fixture_volume((110,))
            with zipped(members) as archive, self.assertRaisesRegex(ValueError, "coverage"):
                verify_group_volume(archive, {}, {}, test_grid, None, test_shapes)
            with zipped(members) as archive, self.assertRaisesRegex(ValueError, "exact metrics"):
                verify_group_volume(archive, groups, {}, test_grid, None, test_shapes)

    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(CheckpointTests))
    if not result.wasSuccessful():
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("principal", type=Path, nargs="?", help="original principal V182 ZIP")
    parser.add_argument("volumes", type=Path, nargs="*", help="up to two original V182 checkpoint ZIP volumes")
    parser.add_argument("--gl144", type=Path, help="optionally authenticate the original V123 GL144 JSON")
    parser.add_argument("--direct-source", type=Path, help="optionally authenticate the original V143 direct.py without executing it")
    parser.add_argument("--congruence", type=Path, help="optionally authenticate the original reusable congruence R bytes")
    parser.add_argument("--self-test", action="store_true", help="run synthetic verification checks only")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    if args.principal is None:
        parser.error("expected the original principal V182 ZIP")
    print(canonical_json(replay(args.principal, args.volumes, args.gl144,
                               direct_source=args.direct_source, congruence=args.congruence)).decode(), end="")


if __name__ == "__main__":
    main()
