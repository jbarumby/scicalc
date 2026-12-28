"""Isolated arithmetic regeneration. No input from the published M193 output."""

import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from verify193 import (
    WIDTHS,
    HERE,
    verify_sector,
    verify_evidence,
    summarize,
    load,
    encoded,
)

R1 = HERE.parent / "NUMERIA_V186_M192R1"
PIN = "51b9f3146b46041ce9aa18e154a4b96b02aa4a591ed11f72e16d30853c25dcae"


def inputs(tmp):
    manifest = R1 / "SHA256SUMS"
    if sha256(manifest.read_bytes()).hexdigest() != PIN:
        raise ValueError("M192R1 manifest")
    for line in manifest.read_text().splitlines():
        digest, name = line.split()
        if sha256((R1 / name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    sys.path.insert(0, str(R1))
    from replay_r1 import inputs as inherited

    env = inherited(tmp)
    env["PYTHONPATH"] = os.pathsep.join((str(HERE), env["PYTHONPATH"]))
    env["PYTHONUNBUFFERED"] = "1"
    return env


def main():
    ap = argparse.ArgumentParser()
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--tests-only", action="store_true")
    mode.add_argument(
        "--sector", choices=[f"{tag}-{p}" for tag in WIDTHS for p in (0, 1)]
    )
    mode.add_argument(
        "--summarize",
        action="store_true",
        help="use six rebuilt files and regenerate the historical geometry",
    )
    ap.add_argument("--output", type=Path, default=Path("m193-results"))
    ap.add_argument("--compare", action="store_true")
    args = ap.parse_args()
    out = args.output.resolve()
    if not args.tests_only:
        out.mkdir(exist_ok=True, parents=True)
        if out == HERE:
            ap.error("use a separate output directory")
        targets = (
            [args.sector + ".json"]
            if args.sector
            else ["evidence.json", "RESULTS.json"]
        )
        if not args.sector and not args.summarize:
            targets += [f"{tag}-{p}.json" for tag in WIDTHS for p in (0, 1)]
        if any((out / name).exists() for name in targets):
            ap.error("refusing to overwrite output")

    def compare(name):
        payload = (out / name).read_bytes()
        if args.compare and payload != (HERE / name).read_bytes():
            raise ValueError(f"byte comparison failed for {name}")
        print(name, sha256(payload).hexdigest(), flush=True)
        return load(payload)

    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        env = inputs(tmp)

        def run(*cmd):
            subprocess.run([sys.executable, "-P", *cmd], cwd=tmp, env=env, check=True)

        run(
            "-c",
            "import flint, sys; sys.exit(sys.version_info[:2]!=(3,12) or flint.__version__!='0.9.0')",
        )
        for options in ([], ["-O"]):
            run(*options, HERE / "test_m193.py")
            run(*options, HERE / "test_contacts193.py")
        if args.tests_only:
            return
        for tag in WIDTHS:
            for p in (0, 1):
                name = f"{tag}-{p}.json"
                if args.sector and name != args.sector + ".json":
                    continue
                if not args.summarize:
                    run("-O", HERE / "produce.py", tag, str(p), out / name)
                verify_sector(compare(name), tag, p)
        if not args.sector:
            run("-O", HERE / "evidence.py", out / "evidence.json")
            verify_evidence(compare("evidence.json"))
            with (out / "RESULTS.json").open("xb") as stream:
                stream.write(encoded(summarize(out)))
            compare("RESULTS.json")


if __name__ == "__main__":
    main()
