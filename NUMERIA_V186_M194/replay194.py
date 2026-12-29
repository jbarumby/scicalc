"""Start in a temporary directory and authenticate all inherited files."""

from pathlib import Path
from hashlib import sha256
import tempfile, subprocess, sys, os, argparse

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "NUMERIA_V186_M193"
PIN = "ddf20f6c2f097d053fe5bde944dbba6060457f19953d4e1dc43ee82bb92ae00a"
CASES = tuple(f"{tag}-{p}" for tag in ("162", "165", "lift", "wide") for p in (0, 1))


def inputs(tmp):
    manifest = PRIOR / "SHA256SUMS"
    if sha256(manifest.read_bytes()).hexdigest() != PIN:
        raise ValueError("M193 manifest")
    for line in manifest.read_text().splitlines():
        digest, name = line.split()
        if sha256((PRIOR / name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    sys.path.insert(0, str(PRIOR))
    from replay193 import inputs as inherited

    env = inherited(tmp)
    env["PYTHONPATH"] = os.pathsep.join([str(HERE), env["PYTHONPATH"]])
    return env


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sector", choices=CASES, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--compare", action="store_true")
    args = ap.parse_args()
    out = args.output.resolve()
    out.mkdir(exist_ok=True, parents=True)
    dest = out / (args.sector + ".json")
    if out == HERE or dest.exists():
        ap.error("choose a fresh destination")
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        env = inputs(tmp)
        subprocess.run(
            [
                sys.executable,
                "-P",
                "-O",
                HERE / "compute194.py",
                *args.sector.split("-"),
                dest,
            ],
            cwd=tmp,
            env=env,
            check=True,
        )
    data = dest.read_bytes()
    print(dest.name, sha256(data).hexdigest())
    if args.compare and data != (HERE / dest.name).read_bytes():
        raise ValueError("certificate mismatch")


if __name__ == "__main__":
    main()
