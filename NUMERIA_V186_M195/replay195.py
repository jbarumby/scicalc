"""Pin the full M194 manifest and isolate the producer from the caller."""

import argparse
from hashlib import sha256
from pathlib import Path
import os, subprocess, sys, tempfile

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "NUMERIA_V186_M194"
PIN = "3abd5cb14d8631afea2b7411e0b61ded6f9288fbc1a8a24faeff2fbd0349482e"
CASES = tuple(f"{tag}-{p}" for tag in ("168", "169") for p in (0, 1))


def inputs(folder):
    manifest = PRIOR / "SHA256SUMS"
    if sha256(manifest.read_bytes()).hexdigest() != PIN:
        raise ValueError("M194 manifest")
    for line in manifest.read_text().splitlines():
        digest, name = line.split()
        if sha256((PRIOR / name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    sys.path.insert(0, str(PRIOR))
    from replay194 import inputs as inherited

    env = inherited(folder)
    env["PYTHONPATH"] = os.pathsep.join((str(HERE), env["PYTHONPATH"]))
    return env


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sector", choices=CASES, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(exist_ok=True, parents=True)
    dest = out / (args.sector + ".json")
    if out in (HERE, HERE / "certificates") or dest.exists():
        parser.error("choose a fresh folder")
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        env = inputs(tmp)
        subprocess.run(
            [
                sys.executable,
                "-P",
                "-O",
                HERE / "produce195.py",
                *args.sector.split("-"),
                "base",
                dest,
            ],
            cwd=tmp,
            env=env,
            check=True,
        )
    raw = dest.read_bytes()
    print(dest.name, sha256(raw).hexdigest())
    if args.compare and raw != (HERE / "certificates" / dest.name).read_bytes():
        raise ValueError("sector mismatch")


if __name__ == "__main__":
    main()
