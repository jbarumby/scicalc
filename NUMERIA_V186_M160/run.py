"""Isolated, authenticated, cumulative replay for the two new dimensions."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from checks import verify

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "NUMERIA_V186_M104"
PIN = "226eb0f08208100f10531557e16c67080c223db2aea06d362995af7dbb4b276b"


def inputs(tmp):
    manifest = PRIOR / "SHA256SUMS"
    if hashlib.sha256(manifest.read_bytes()).hexdigest() != PIN:
        raise ValueError("M104 manifest mismatch")
    for line in manifest.read_text().splitlines():
        digest, file = line.split(maxsplit=1)
        if hashlib.sha256((PRIOR / file).read_bytes()).hexdigest() != digest:
            raise ValueError(file)
    sys.path.insert(0, str(PRIOR))
    from replay import prepare

    env = prepare(tmp)
    env["PYTHONPATH"] = os.pathsep.join([str(HERE), str(PRIOR), env["PYTHONPATH"]])
    return env


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--parity", choices=["1", "0"])
    parser.add_argument("--through", type=int, choices=[144, 160], default=160)
    parser.add_argument("--output", type=Path, default=Path("hybrid-results"))
    parser.add_argument("--tests-only", action="store_true")
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    targets = [str(n) for n in (144, 160) if n <= args.through]
    out = args.output.resolve()
    parities = [args.parity] if args.parity else ["1", "0"]
    if not args.tests_only:
        out.mkdir(exist_ok=True, parents=True)
        if out == HERE or any(
            (out / f"sector-{h}-{p}.json").exists() for h in targets for p in parities
        ):
            parser.error("choose an output folder without existing certificates")
    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work)
        env = inputs(tmp)

        def run(*cmd):
            subprocess.run([sys.executable, "-P", *cmd], cwd=tmp, env=env, check=True)

        run("-c", "import flint,sys; sys.exit(flint.__version__ != '0.9.0')")
        for options in [[], ["-O"]]:
            run(*options, HERE / "test_hybrid.py")
        if args.tests_only:
            return
        for p in parities:
            run("-O", HERE / "hybrid.py", p, tmp, *targets)
            for h in targets:
                name = f"sector-{h}-{p}.json"
                payload = (tmp / name).read_bytes()
                verify(json.loads(payload), int(h), int(p))
                with (out / name).open("xb") as stream:
                    stream.write(payload)
                if args.compare and payload != (HERE / name).read_bytes():
                    raise ValueError(f"regenerated {name} differs from reference")
                print(name, hashlib.sha256(payload).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
