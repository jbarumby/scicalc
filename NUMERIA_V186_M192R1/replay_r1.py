"""Recompute Schur certificates with the authenticated S37 to M192 inputs."""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from check_r1 import verify, verify_files, read_json

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "NUMERIA_V186_M192"
PIN = "a13a9d93cde6bcf4a9a696012baa991967f4636867399aacecc3324dc3400fc9"


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def inputs(tmp):
    manifest = PRIOR / "SHA256SUMS"
    if digest(manifest) != PIN:
        raise ValueError("M192 manifest mismatch")
    for line in manifest.read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        if digest(PRIOR / name) != expected:
            raise ValueError(name)
    sys.path.insert(0, str(PRIOR))
    from replay192 import inputs as inherited

    env = inherited(tmp)
    env["PYTHONPATH"] = os.pathsep.join([str(HERE), env["PYTHONPATH"]])
    return env


def main():
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--parity", choices=["0", "1"])
    group.add_argument(
        "--summarize",
        action="store_true",
        help="audit and merge two regenerated sectors",
    )
    group.add_argument("--tests-only", action="store_true")
    parser.add_argument("--output", type=Path, default=Path("results-r1"))
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    parities = [] if args.summarize else ([args.parity] if args.parity else ["0", "1"])
    if not args.tests_only:
        out.mkdir(exist_ok=True, parents=True)
        names = [f"sector-{p}.json" for p in parities]
        if args.parity is None:
            names.append("RESULTS.json")
        if out == HERE or any((out / name).exists() for name in names):
            parser.error("choose a separate output folder without existing targets")

    def compare(name):
        if args.compare and (out / name).read_bytes() != (HERE / name).read_bytes():
            raise ValueError(f"regenerated {name} differs from reference")
        print(name, digest(out / name), flush=True)

    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work)
        env = inputs(tmp)

        def run(*cmd):
            subprocess.run([sys.executable, "-P", *cmd], cwd=tmp, env=env, check=True)

        run(
            "-c",
            "import flint, sys; sys.exit(sys.version_info[:2] != (3,12) or flint.__version__ != '0.9.0')",
        )
        for opts in ([], ["-O"]):
            run(*opts, HERE / "test_math.py")
            run(*opts, HERE / "test_records_r1.py")
        if args.tests_only:
            return
        for p in parities:
            name = f"sector-{p}.json"
            for action, tag in (("M192", "old"), ("M192R1", "new")):
                run("-O", HERE / "report.py", action, p, tmp / f"{tag}{p}.json")
            run("-O", HERE / "report.py", "join", p, out / name)
            verify(read_json((out / name).read_bytes()), int(p))
            compare(name)
        if args.parity is None:
            for p in ("0", "1"):
                name = f"sector-{p}.json"
                verify(read_json((out / name).read_bytes()), int(p))
                if args.summarize:
                    compare(name)
            run("-O", HERE / "report.py", "summarize", "-", out / "RESULTS.json")
            verify_files(out)
            compare("RESULTS.json")


if __name__ == "__main__":
    main()
