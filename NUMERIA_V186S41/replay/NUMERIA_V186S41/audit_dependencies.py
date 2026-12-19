"""Authenticate the S37/S38 ZIPs and optionally replay both original packages."""
from argparse import ArgumentParser
from base64 import b64decode
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

REPOSITORY = "jbarumby/scicalc"
SPECS = {
    37: ("9f58bce9190bdbe0f682d05a3b10869fec6ee186",
         "a083b0aa7712dd3849b4b20d53207a5f6ea23774a33838700ba2298ab72faa49", 128),
    38: ("9fcfac7c97aa2b659f165d6b7949a30505eac5ca",
         "473c79b831dd4bdcdd894e48b44a0e37729aff09762c8bab544f4e1f432b61c3", 129),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def github(path):
    return json.loads(subprocess.check_output(["gh", "api", f"repos/{REPOSITORY}/{path}"]))


def verified_zip(data, version):
    commit, digest, pr = SPECS[version]
    require(sha256(data).hexdigest() == digest, f"S{version} ZIP SHA-256 mismatch")
    with ZipFile(BytesIO(data)) as z:
        manifest = z.read("SHA256SUMS")
        expected = {}
        for line in manifest.decode().splitlines():
            hit = re.fullmatch(r"([a-f0-9]{64})  (.+)", line)
            require(hit is not None, "malformed SHA256SUMS")
            pin, name = hit.groups()
            name = name.removeprefix("./")
            require(name not in expected, f"duplicate manifest path {name}")
            expected[name] = pin
        names = z.namelist()
        require(len(names) == len(set(names)), "duplicate ZIP member")
        require(set(names) == set(expected) | {"SHA256SUMS"}, "incomplete ZIP manifest")
        for entry in z.infolist():
            path = PurePosixPath(entry.filename)
            require(not path.is_absolute() and ".." not in path.parts
                    and not stat.S_ISLNK(entry.external_attr >> 16), "unsafe ZIP path")
        for name, pin in expected.items():
            require(sha256(z.read(name)).hexdigest() == pin, f"member hash mismatch: {name}")
    return {"commit": commit, "pr": pr, "zip_sha256": digest,
            "manifest_sha256": sha256(manifest).hexdigest(), "verified_members": len(expected)}


def replay(data, root, base, env, advance):
    with ZipFile(BytesIO(data)) as z:
        z.extractall(root)
    args = ["bash", str(root / ("NUMERIA_V186S37/reproduce.sh" if base is None else "reproduce.sh"))]
    if base is None:
        args += [sys.executable]
        if advance is not None:
            args += [str(advance[1])]
    else:
        args += [str(base)]
        if advance is not None:
            args += [str(p) for p in advance]
    subprocess.run(args, env=env, check=True, stdout=sys.stderr, stderr=sys.stderr)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archives", type=Path, required=True, help="directory with both original ZIPs")
    parser.add_argument("--github", action="store_true", help="compare to Github commit-pinned ZIPs")
    parser.add_argument("--replay-dir", type=Path, help="temporary working directory for original scripts")
    parser.add_argument("--s38-only", action="store_true", help="replay S38 against authenticated S37 inputs")
    parser.add_argument("--s30-s27c", type=Path, nargs=3, metavar=("S30", "RAW", "GEOMETRY"))
    args = parser.parse_args()
    report = {}
    archive = {}
    for version in (37, 38):
        tag = f"NUMERIA_V186S{version}"
        local = (args.archives / f"{tag}.zip").read_bytes()
        record = verified_zip(local, version)
        if args.github:
            remote = github(f"contents/{tag}/{tag}.zip?ref={record['commit']}")
            require(remote["encoding"] == "base64", "unexpected GitHub encoding")
            require(b64decode(remote["content"]) == local, f"GitHub ZIP differs for {tag}")
            metadata = github(f"pulls/{record['pr']}")
            require(metadata["head"]["sha"] == record["commit"], "PR head mismatch")
            record.update(github_matches_local=True, draft=metadata["draft"])
            if version == 38:
                require(metadata["base"]["sha"] == SPECS[37][0], "published PR base mismatch")
                obj = github(f"git/commits/{record['commit']}")
                require([d["sha"] for d in obj["parents"]] == [SPECS[37][0]], "commit lineage mismatch")
                record["direct_parent_verified"] = obj["parents"][0]["sha"]
        archive[version] = local
        report[f"S{version}"] = record
    if args.replay_dir is not None:
        env = os.environ.copy()
        env.update(TMPDIR=str(args.replay_dir.resolve()), PYTHONDONTWRITEBYTECODE="1")
        with TemporaryDirectory(prefix="s37-", dir=args.replay_dir) as s37, \
             TemporaryDirectory(prefix="s38-", dir=args.replay_dir) as s38:
            if args.s38_only:
                with ZipFile(BytesIO(archive[37])) as z:
                    z.extractall(s37)
            else:
                replay(archive[37], Path(s37), None, env, args.s30_s27c)
            replay(archive[38], Path(s38), Path(s37), env, args.s30_s27c)
        report.update(replay_normal_and_optimized=True, replay_versions=[38] if args.s38_only else [37, 38],
                      replay_s30_s27c=args.s30_s27c is not None)
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
