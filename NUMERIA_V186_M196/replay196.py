"""Pin the full M195 manifest and isolate the producer from the caller."""

import argparse
from hashlib import sha256
from pathlib import Path
import os, subprocess, sys, tempfile

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "NUMERIA_V186_M195"
PIN = "b3968aad2eb2ae7244ee546c2b2ffd1d8971a2c07b2a6e7979cb0356294d23fd"
CASES = {f"{t}-{p}": (t, p, "base") for t in ("171", "172") for p in range(2)}


CASES["balanced-0"] = ("172", 0, "balanced")
BRIDGE = {f"reserve-{p}": p for p in range(2)}


def inputs(folder):
    manifest = PRIOR / "SHA256SUMS"
    if sha256(manifest.read_bytes()).hexdigest() != PIN:
        raise ValueError("M195 manifest")
    for line in manifest.read_text().splitlines():
        digest, name = line.split()
        if sha256((PRIOR / name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    sys.path.insert(0, str(PRIOR))
    from replay195 import inputs as inherited

    env = inherited(folder)
    env["PYTHONPATH"] = os.pathsep.join((str(HERE), env["PYTHONPATH"]))
    return env


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sector", choices=[*CASES, *BRIDGE], required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = args.output.resolve() / "certificates"
    if HERE in out.parents or out == HERE:
        parser.error("separate destination")
    out.mkdir(exist_ok=True, parents=True)
    dest = out / (args.sector + ".json")
    if dest.exists():
        parser.error("fresh destination")
    with tempfile.TemporaryDirectory() as tmp:
        env = inputs(Path(tmp))
        if args.sector in BRIDGE:
            subprocess.run(
                [
                    sys.executable,
                    "-P",
                    "-O",
                    HERE / "reserve196.py",
                    str(BRIDGE[args.sector]),
                    dest,
                ],
                check=True,
                env=env,
                cwd=tmp,
            )
            return
        subprocess.run(
            [
                sys.executable,
                "-P",
                "-O",
                HERE / "produce196.py",
                *map(str, CASES[args.sector]),
                dest,
            ],
            check=True,
            env=env,
            cwd=tmp,
        )


if __name__ == "__main__":
    main()
