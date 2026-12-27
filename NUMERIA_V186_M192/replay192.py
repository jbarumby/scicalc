"""Authenticate the M160 stack, rebuild the numerical certificates in isolation."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "NUMERIA_V186_M160"
PIN = "e537cdd60f4c811a8d1c12fb3407532ba03261de11ac8d3056d05703e57f51fb"


def inputs(tmp):
    manifest = PRIOR / "SHA256SUMS"
    if hashlib.sha256(manifest.read_bytes()).hexdigest() != PIN:
        raise ValueError("M160 manifest mismatch")
    for line in manifest.read_text().splitlines():
        digest, file = line.split(maxsplit=1)
        if hashlib.sha256((PRIOR / file).read_bytes()).hexdigest() != digest:
            raise ValueError(file)
    sys.path.insert(0, str(PRIOR))
    from run import inputs as prior_inputs

    env = prior_inputs(tmp)
    env["PYTHONPATH"] = os.pathsep.join([str(HERE), env["PYTHONPATH"]])
    return env


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parity", choices=["1", "0"])
    ap.add_argument("--output", type=Path, default=Path("results-192"))
    ap.add_argument("--tests-only", action="store_true")
    ap.add_argument("--compare", action="store_true")
    args = ap.parse_args()
    out = args.output.resolve()
    parities = [args.parity] if args.parity else ["1", "0"]
    if not args.tests_only:
        out.mkdir(parents=True, exist_ok=True)
        if out == HERE or any(
            (out / f"sector-192-{p}.json").exists() for p in parities
        ):
            ap.error("choose an output folder without existing certificates")
    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work)
        env = inputs(tmp)

        def run(*cmd):
            subprocess.run([sys.executable, "-P", *cmd], cwd=tmp, env=env, check=True)

        run("-c", "import flint,sys; sys.exit(flint.__version__ != '0.9.0')")
        for options in [[], ["-O"]]:
            run(*options, HERE / "test_expansion.py")
            run(*options, HERE / "test_records.py")
        if args.tests_only:
            return
        from verify192 import verify

        for p in parities:
            name = f"sector-192-{p}.json"
            run("-O", HERE / "expand.py", p, tmp / name)
            payload = (tmp / name).read_bytes()
            verify(json.loads(payload), int(p))
            with (out / name).open("xb") as stream:
                stream.write(payload)
            if args.compare and payload != (HERE / name).read_bytes():
                raise ValueError(f"regenerated {name} differs from reference")
            print(name, hashlib.sha256(payload).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
