"""Verify historical V84 source identity and the pinned V82 metadata."""

from io import BytesIO
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from NUMERIA_P93V84.handoff import PAIRS, PINS


ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = Path(__file__).with_name("closure-audit.json")
V82_EVIDENCE = Path(__file__).with_name("evidence") / "v82-source-evidence.zip"


def verify_v82_evidence(pin):
    """Verify the official compact evidence, including every listed prefix."""
    raw = V82_EVIDENCE.read_bytes()
    if len(raw) != pin["size_in_bytes"] or "sha256:" + sha256(raw).hexdigest() != pin["digest"]:
        raise ValueError("V82 evidence archive digest or size differs")
    with ZipFile(BytesIO(raw)) as archive:
        names = archive.namelist()
        manifest = {}
        for line in archive.read("SHA256SUMS").decode("ascii").splitlines():
            digest, name = line.split()
            name = name.removeprefix("./")
            if name in manifest or sha256(archive.read(name)).hexdigest() != digest:
                raise ValueError("V82 evidence manifest digest differs")
            manifest[name] = digest
        if len(names) != len(manifest) + 1 or set(names) != set(manifest) | {"SHA256SUMS"}:
            raise ValueError("V82 manifest does not cover exactly the archive")
        progression = json.loads(archive.read("progression.json"))
        analytic = (ROOT / "NUMERIA_P93V81/analytic.json").read_bytes()
        if archive.read("analytic.json") != analytic or progression["crossing_certified"] is not False:
            raise ValueError("V82 evidence must match the V81 plan and retain crossing scope")
        stages = progression["stages"]
        if [s["modes"] for s in stages] != [600, 800, 1000]:
            raise ValueError("V82 certified stages do not reach 1000 exactly")
        for stage in stages:
            stage_file = f"stage_{stage['modes']}.json"
            sectors = stage["sectors"]
            if stage != json.loads(archive.read(stage_file)) or stage["certified"] is not True:
                raise ValueError("V82 stage and progression differ")
            if [sector["parity"] for sector in sectors] != [0, 1]:
                raise ValueError("V82 stage does not certify both parities")
            for sector in sectors:
                mantissa, exponent = sector["whole_head_floor_lower_dyadic"]
                if sector["status"] != "certified" or type(exponent) is not int or int(mantissa) <= 0:
                    raise ValueError("V82 stage lacks a strictly positive dyadic floor")
    return stages[-1]


def verify_closure_snapshot():
    snapshot = json.loads(SNAPSHOT.read_bytes())
    if snapshot["schema"] != "NUMERIA.P93V85.CLOSURE_AUDIT.1":
        raise ValueError("unexpected V84 audit schema")
    source = snapshot["run_v82"]
    if (source["id"], source["head_sha"], source["conclusion"]) != (
        47210557969, "a8054b78fa9c9d9971783511ef88d78fb65fc5ac", "success"
    ):
        raise ValueError("V82 source run does not match V84")
    for kind, name in (("checkpoint", "v82-last-checkpoint"), ("evidence", "v82-head-evidence")):
        artifact = snapshot["artifacts_v82"][name]
        if (artifact["id"], artifact["digest"]) != PINS[kind]:
            raise ValueError(f"V82 {kind} metadata does not match the code pin")
    last = verify_v82_evidence(snapshot["artifacts_v82"]["v82-head-evidence"])
    if last["checkpoint"]["data_sha256"] != snapshot["v82_checkpoint_payload_sha256"]:
        raise ValueError("V82 evidence checkpoint differs from the recorded payload SHA")
    run = snapshot["run_v84"]
    if (run["id"], run["head_sha"], run["run_attempt"]) != (
        47246461442, "2c504ba61c7f18017dfec1a86e6ec923bdc18622", 1
    ):
        raise ValueError("V84 run, commit or attempt does not match the audit")
    if PAIRS != ((1000, 1500), (1500, 2000), (2000, 2500), (2500, 3000), (3000, 3450), (3450, 3450)):
        raise ValueError("V84 extension sequence differs from the audited sequence")
    for name, expected in snapshot["v84_baseline_file_sha256"].items():
        if sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"audited historical source changed: {name}")
    return snapshot


if __name__ == "__main__":
    audited = verify_closure_snapshot()
    print(f"Verified V84 source identities and V82 pins in snapshot at {audited['observed_at_utc']}")
