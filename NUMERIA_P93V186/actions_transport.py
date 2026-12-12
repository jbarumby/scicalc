"""Authenticate and transfer V186 workflow evidence without executing archive content."""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import stat
import subprocess
from tempfile import TemporaryFile
from zipfile import ZipFile


WORKFLOW = ".github/workflows/p93v186-automated-replay.yml"
BRANCH = "numeria-p93v186-automated-replay"
REPOSITORY = "jbarumby/scicalc"
PREPARED_ID = 16018465470
PREPARED_SIZE = 113217795
PREPARED_SHA = "4c2ee26a2e82351d3d849eb42c9dfad0dae14d64b5d448c37e1a4504f49da937"
PREPARED_MEMBERS = {
    "refined-gram.json": "04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a",
    "nodes.json": "1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a",
}
STATE = re.compile(r"v186-state-attempt-([1-9][0-9]*)")
BATCH_ID = r"(?:grouped|V142_initial)-[0-9]{3}-[0-9]{3}"
BATCH = re.compile(rf"v186-batch-({BATCH_ID})-attempt-([1-9][0-9]*)")
PANEL = re.compile(r"panel-([0-9]{3})\.(json\.gz|sha256)")
SHA256 = re.compile(r"[a-f0-9]{64}")
POLICY = Path(__file__).with_name("ci-batch-policy.json")


def require(condition, why):
    if not condition:
        raise ValueError(why)


def api(endpoint, *, paginate=False):
    args = ["gh", "api", "--method", "GET"]
    if paginate:
        args += ["--paginate", "--slurp"]
    return json.loads(subprocess.check_output([*args, endpoint]))


@dataclass(frozen=True)
class Run:
    id: int
    workflow_id: int
    head_sha: str
    attempt: int

    @classmethod
    def current(cls):
        require(os.environ["GITHUB_REPOSITORY"] == REPOSITORY, "unexpected repository")
        require(os.environ["GITHUB_REF_NAME"] == BRANCH, "unexpected V186 branch")
        run_id = int(os.environ["GITHUB_RUN_ID"])
        data = api(f"repos/{REPOSITORY}/actions/runs/{run_id}")
        require(data["id"] == run_id and data["head_sha"] == os.environ["GITHUB_SHA"], "wrong current run")
        require(data["run_attempt"] == int(os.environ["GITHUB_RUN_ATTEMPT"]), "wrong current run attempt")
        return cls.from_metadata(data)

    @classmethod
    def from_metadata(cls, data):
        require(data["path"] == WORKFLOW and data["head_branch"] == BRANCH
                and (data.get("head_repository") or {}).get("full_name") == REPOSITORY
                and data["event"] in {"push", "workflow_dispatch"},
                "run did not originate from the fixed V186 workflow and branch")
        require(type(data["id"]) is int and type(data["workflow_id"]) is int
                and type(data["run_attempt"]) is int, "invalid run identifiers")
        return cls(data["id"], data["workflow_id"], data["head_sha"], data["run_attempt"])

    def completed_earlier(self):
        pages = api(
            f"repos/{REPOSITORY}/actions/workflows/{self.workflow_id}/runs"
            f"?branch={BRANCH}&status=completed&per_page=100", paginate=True,
        )
        earlier = []
        for page in pages:
            for row in page["workflow_runs"]:
                if row["id"] < self.id:
                    prior = Run.from_metadata(row)
                    require(prior.workflow_id == self.workflow_id, "resume run workflow identity differs")
                    earlier.append(prior)
        return sorted(set(earlier), key=lambda run: run.id, reverse=True)

    def evidence(self):
        pages = api(f"repos/{REPOSITORY}/actions/runs/{self.id}/artifacts?per_page=100", paginate=True)
        results = {}
        for page in pages:
            for artifact in page["artifacts"]:
                name = artifact["name"]
                if STATE.fullmatch(name) is None and BATCH.fullmatch(name) is None:
                    continue
                origin = artifact.get("workflow_run") or {}
                require(origin.get("id") == self.id and origin.get("head_sha") == self.head_sha
                        and origin.get("head_branch") == BRANCH,
                        f"{name}: artifact origin differs from selected run")
                require(name not in results, f"duplicate artifact: {name}")
                results[name] = artifact
        return results


@contextmanager
def opened_zip(artifact_id, expected_sha, expected_size):
    require(type(artifact_id) is int and artifact_id > 0, "invalid artifact ID")
    require(type(expected_size) is int and expected_size > 0, "invalid artifact size")
    require(type(expected_sha) is str and SHA256.fullmatch(expected_sha), "artifact has no trusted SHA-256")
    with TemporaryFile() as source:
        subprocess.run(
            ["gh", "api", "--method", "GET", f"repos/{REPOSITORY}/actions/artifacts/{artifact_id}/zip"],
            stdout=source, check=True,
        )
        require(source.tell() == expected_size, f"artifact {artifact_id}: ZIP size mismatch")
        source.seek(0)
        require(hashlib.file_digest(source, "sha256").hexdigest() == expected_sha,
                f"artifact {artifact_id}: ZIP SHA-256 mismatch")
        source.seek(0)
        with ZipFile(source) as archive:
            yield archive


@contextmanager
def authenticated_evidence(artifact):
    require(artifact.get("expired") is False, f"required resume artifact expired: {artifact['name']}")
    digest = artifact.get("digest") or ""
    require(digest.startswith("sha256:"), f"artifact digest unavailable: {artifact['name']}")
    with opened_zip(artifact["id"], digest[7:], artifact["size_in_bytes"]) as archive:
        members = archive.infolist()
        for info in members:
            path = PurePosixPath(info.filename)
            require(not path.is_absolute() and ".." not in path.parts and "\\" not in info.filename,
                    "unsafe archive member")
            mode = stat.S_IFMT(info.external_attr >> 16)
            require(mode in (0, stat.S_IFREG, stat.S_IFDIR), "unexpected archive member type")
        require(len({info.filename for info in members}) == len(members), "duplicate ZIP member name")
        yield archive


def atomic_copy(archive, member, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".part")
    with archive.open(member) as source, temporary.open("xb") as output:
        shutil.copyfileobj(source, output)
    temporary.replace(path)


def state_artifact(artifacts):
    states = [(int(match[1]), artifact) for name, artifact in artifacts.items()
              if (match := STATE.fullmatch(name)) is not None]
    return max(states, default=(0, None), key=lambda item: item[0])[1]


def checkpoint_members(archive, requested=None):
    matches = {}
    for info in archive.infolist():
        if info.is_dir():
            continue
        name = PurePosixPath(info.filename).name
        match = PANEL.fullmatch(name)
        if match is None:
            continue
        panel, suffix = int(match[1]), match[2]
        if requested is not None and panel not in requested:
            continue
        pair = matches.setdefault(panel, {})
        require(suffix not in pair, f"duplicate panel {panel} checkpoint member")
        pair[suffix] = info
    completed = []
    for panel, pair in matches.items():
        require("sha256" not in pair or "json.gz" in pair, f"panel {panel}: authenticated pin missing checkpoint")
        if "sha256" in pair:
            completed.extend(pair.values())
    return completed


def fetch_batches(artifacts, output, *, batch_id=None, before_attempt=None,
                  after_attempt=0, requested=None):
    batches = {}
    for name, artifact in artifacts.items():
        match = BATCH.fullmatch(name)
        if match is None or (batch_id is not None and match[1] != batch_id):
            continue
        attempt = int(match[2])
        if attempt <= after_attempt or (before_attempt is not None and attempt >= before_attempt):
            continue
        batches.setdefault(match[1], []).append((attempt, artifact))
    for key, entries in batches.items():
        # A retried job hydrates older completed pairs before starting new work.
        # Preserve all distinct pairs if an earlier upload did not finish atomically.
        existing = set()
        for _, artifact in sorted(entries, key=lambda entry: entry[0], reverse=True):
            with authenticated_evidence(artifact) as archive:
                for member in checkpoint_members(archive, requested):
                    name = PurePosixPath(member.filename).name
                    if name not in existing:
                        atomic_copy(archive, member, (output if batch_id else output/key)/name)
                        existing.add(name)


def resume(run, output):
    for prior in run.completed_earlier():
        artifacts = prior.evidence()
        state = state_artifact(artifacts)
        if state is not None:
            with authenticated_evidence(state) as archive:
                matched = [info for info in archive.infolist()
                           if not info.is_dir() and PurePosixPath(info.filename).name == "ledger.json"]
                require(len(matched) == 1, "expected one rolling verified ledger")
                atomic_copy(archive, matched[0], output/"previous.json")
            state_attempt = int(STATE.fullmatch(state["name"])[1])
            fetch_batches(artifacts, output/"checkpoints"/str(prior.id), after_attempt=state_attempt)
            return
        fetch_batches(artifacts, output/"checkpoints"/str(prior.id))


def prepare(output):
    with opened_zip(PREPARED_ID, PREPARED_SHA, PREPARED_SIZE) as archive:
        for member, digest in PREPARED_MEMBERS.items():
            require(archive.namelist().count(member) == 1, f"expected one prepared member {member}")
            atomic_copy(archive, member, output/member)
            with (output/member).open("rb") as source:
                require(hashlib.file_digest(source, "sha256").hexdigest() == digest, f"prepared {member} SHA-256 mismatch")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("policy")
    for name in ("resume", "current", "prepared"):
        command = commands.add_parser(name)
        command.add_argument("--out", required=True, type=Path)
    batch = commands.add_parser("batch")
    batch.add_argument("--out", required=True, type=Path)
    batch.add_argument("--id", required=True)
    batch.add_argument("--panels", required=True)
    args = parser.parse_args()
    if args.command == "policy":
        policy = json.loads(POLICY.read_bytes())
        size, limit = policy["batch_size"], policy["limit_batches"]
        require(type(size) is int and 1 <= size <= 5, "invalid default batch size")
        require(type(limit) is int and 0 <= limit <= 248, "invalid default batch limit")
        print(size, limit)
        return
    args.out.mkdir(parents=True, exist_ok=True)
    if args.command == "prepared":
        prepare(args.out)
        return
    run = Run.current()
    if args.command == "resume":
        resume(run, args.out)
    elif args.command == "current":
        fetch_batches(run.evidence(), args.out)
    else:
        require(re.fullmatch(BATCH_ID, args.id) is not None, "invalid batch ID")
        requested = {int(value) for value in args.panels.split(",")}
        fetch_batches(run.evidence(), args.out, batch_id=args.id, before_attempt=run.attempt, requested=requested)


if __name__ == "__main__":
    main()
