"""Index the historical checkpoint groups and authenticate available archives."""

from __future__ import annotations

import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
from zipfile import ZipFile

from NUMERIA_P93V185B.checkpoints import (
    STARTS,
    VOLUME_PANELS,
    VOLUME_PINS,
    check_volume_manifest,
    principal_evidence,
    require,
)


BASE = "fff43054783cadbe2b45eeb1b97caea8d4568a3a"
REPORTS_SHA256 = "6ba58c7de1c82a1b456839b0f0ee416af5297e3a146f6970e614fa2c0f36e9d0"
VERSIONS = range(142, 183)
REPLAY_REPORTS = {
    143: "V185-E",
    177: "V185-M",
    178: "V185-L",
    179: "V185-J",
    180: "V185-J",
    181: "V185-I comparison and V185-K aggregate",
    182: "V185-E",
}
VOLUME_PATTERN = re.compile(
    r"(?<![\w-])(?P<panels>[0-9]{3}(?:[–-][0-9]{3})?(?:,[ ]*[0-9]{3}(?:[–-][0-9]{3})?)*)"
    r"[ ]*(?:SHA-?256[ :]+|:[ ]*)?(?P<sha>[0-9a-f]{64})(?![0-9a-f])",
    re.IGNORECASE,
)


def report_paths():
    return [f"NUMERIA_P93V{v}/README.md" for v in VERSIONS] + [
        f"NUMERIA_P93V185{letter}/README.md" for letter in "EHIJKLM"
    ]


def authenticated_reports(repo, revision):
    reports = {}
    manifest = sha256()
    for path in report_paths():
        raw = subprocess.check_output(["git", "-C", str(repo), "show", f"{revision}:{path}"])
        manifest.update(path.encode() + b"\0" + sha256(raw).digest())
        reports[path] = raw.decode("utf-8")
    require(manifest.hexdigest() == REPORTS_SHA256, "historical Git report set SHA-256 mismatch")
    return reports


def panel_numbers(specification):
    panels = []
    for part in specification.replace("–", "-").split(","):
        first, separator, last = part.partition("-")
        lo = int(first)
        hi = int(last) if separator else lo
        require(110 <= lo <= hi <= 348, "invalid checkpoint panel range")
        panels.extend(range(lo, hi + 1))
    require(sorted(set(panels)) == panels, "checkpoint panels are repeated or unordered")
    return panels


def checkpoint_inventory(reports):
    volumes = []
    pinned_names = {digest: name for name, digest in VOLUME_PINS.items()}
    for version in range(143, 183):
        path = f"NUMERIA_P93V{version}/README.md"
        records = list(VOLUME_PATTERN.finditer(reports[path]))
        require(records, f"missing checkpoint ranges in V{version}")
        for entry in records:
            panels = panel_numbers(entry["panels"])
            digest = entry["sha"].lower()
            item = {
                "version": version,
                "panels": panels,
                "archive_sha256": digest,
                "historical_replay_report": REPLAY_REPORTS.get(version),
                "groups": [
                    {"panel": panel, "start": start, "stop": start + 24,
                     "name": f"p{panel}-g{start:02d}.json.gz"}
                    for panel in panels for start in STARTS
                ],
            }
            if digest in pinned_names:
                name = pinned_names[digest]
                require(tuple(panels) == VOLUME_PANELS[name], "V182 volume pin/range mismatch")
                item["archive_name"] = name
            volumes.append(item)

    panels = sorted(panel for volume in volumes for panel in volume["panels"])
    require(len(volumes) == len({v["archive_sha256"] for v in volumes}) == 89, "wrong checkpoint volume count")
    require(panels == sorted(set(range(110, 349)) - {150, 332}), "invalid grouped panel partition")
    require(sum(len(v["groups"]) for v in volumes) == 711, "wrong group count")
    require(sum(len(v["groups"]) for v in volumes if v["historical_replay_report"]) == 150,
            "wrong count of groups replayed in the published reports")
    return volumes


def authenticate_volumes(paths, indexed_volumes):
    by_digest = {row["archive_sha256"]: row for row in indexed_volumes}
    seen = set()
    for path in paths:
        with path.open("rb") as source:
            digest = file_digest(source, "sha256").hexdigest()
            require(digest in by_digest and digest not in seen, "unknown or duplicate checkpoint volume")
            seen.add(digest)
            item = by_digest[digest]
            source.seek(0)
            with ZipFile(source) as archive:
                indexed = check_volume_manifest(archive)
            groups = [record["name"] for record in item["groups"]]
            members = {PurePosixPath(name).name: value for name, value in indexed.items()}
            require(len(members) == len(indexed), "multiple checkpoint members with the same name")
            group_names = {name for name in members if re.fullmatch(r"p[0-9]+-g[0-9]+\.json\.gz", name)}
            require(group_names == set(groups), "checkpoint group membership mismatch")
            item["verified_volume_manifest_members"] = len(indexed)
            for group in item["groups"]:
                digest = members[group["name"]][1]
                if "ledger_group_sha256" in group:
                    require(digest == group["ledger_group_sha256"], "archive contradicts authenticated group ledger")
                group["verified_group_sha256"] = digest


def inventory(repo, revision, principal=None, archives=()):
    volumes = checkpoint_inventory(authenticated_reports(repo, revision))
    initial = [93, 94, 95, 98, 99, 100, 101, 102, 109, 150, 332]
    if principal is not None:
        ledger, _, _, pinned_groups = principal_evidence(principal)
        grouped = [panel for row in volumes for panel in row["panels"]]
        require(sorted(initial + grouped) == ledger["panels"], "ledger and checkpoint inventory disagree")
        for volume in volumes:
            if volume["version"] == 182:
                for group in volume["groups"]:
                    pin = pinned_groups[group["name"]]
                    require((pin["panel"], pin["start"], pin["stop"]) ==
                            (group["panel"], group["start"], group["stop"]), "V182 group coordinate mismatch")
                    group["ledger_group_sha256"] = pin["sha256"]
    authenticate_volumes(archives, volumes)
    groups = [group for row in volumes for group in row["groups"]]
    return {
        "schema": "NUMERIA.P93V186.HISTORICAL_GROUPS.1",
        "report_base_commit": BASE,
        "report_manifest_sha256": REPORTS_SHA256,
        "initial_v142_panels": initial,
        "assembled_panels": 248,
        "indexed_grouped_panels": len(groups) // len(STARTS),
        "indexed_checkpoint_volumes": len(volumes),
        "indexed_group_records": len(groups),
        "historical_replayed_groups_reported": sum(len(v["groups"]) for v in volumes if v["historical_replay_report"]),
        "historical_unreplayed_groups_reported": sum(len(v["groups"]) for v in volumes if not v["historical_replay_report"]),
        "groups_pinned_by_authenticated_ledger": sum("ledger_group_sha256" in row for row in groups),
        "original_volume_manifests_verified_here": sum("verified_volume_manifest_members" in v for v in volumes),
        "original_group_members_verified_here": sum("verified_group_sha256" in row for row in groups),
        "endpoint_additions_replayed_here": 0,
        "head650_release": False,
        "crossing_certified": False,
        "RH_certified": False,
        "volumes": volumes,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--ref", default="HEAD")
    parser.add_argument("--v182-principal", type=Path)
    parser.add_argument("--volume", type=Path, action="append", default=[])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = inventory(args.repo, args.ref, args.v182_principal, args.volume)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
