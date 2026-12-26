"""Portable replay from the authenticated sibling directories."""

import argparse
import hashlib
import json
from verify import check as verify_sector
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PINS = {
    53: "72ce296e093fc2033a41adb4f85a2f0c298ce5cafab5cce7976b4366f23ede76",
    45: "aaaed3fbe3a465d83195c681a974aaf931e1439e0ae4aec0994b185fc8a79a67",
    31: "b3099a4ab4f828821102bedd6e82ec19bc6209d44513da6fdc23bd4228c9ace7",
}


def check(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"SHA256 mismatch for {path}")


def prepare(tmp):
    paths = []
    for n, pin in PINS.items():
        src = ROOT / f"NUMERIA_V186_M{n}"
        paths.append(src)
        manifest = src / "SHA256SUMS"
        check(manifest, pin)
        for line in manifest.read_text().splitlines():
            digest, name = line.split()
            check(src / name, digest)
    for line in (src / "INPUTS.sha256").read_text().splitlines():
        digest, name = line.split()
        n = int(Path(name).stem)
        stem = f"NUMERIA_V186S{n}"
        archive = (ROOT / stem if n <= 42 else ROOT) / (stem + ".zip")
        check(archive, digest)
        target = tmp / f"s{n}"
        with zipfile.ZipFile(archive) as z:
            z.extractall(target)
        paths.append(target)
    return dict(
        os.environ,
        PYTHONPATH=os.pathsep.join(map(str, paths)),
        PYTHONDONTWRITEBYTECODE="1",
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["test", "53", "104", "112", "120", "128"])
    parser.add_argument("--output", type=Path, default=Path.cwd())
    parser.add_argument("--parity", choices=["1", "0"])
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    if args.compare and out == HERE:
        parser.error("use a separate output directory to compare")
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as directory:
        env = prepare(Path(directory))

        def run(*cmd):
            subprocess.run(
                [sys.executable, "-O", *cmd], cwd=directory, env=env, check=True
            )

        run("-c", "import flint,sys; sys.exit(flint.__version__ != '0.9.0')")
        src = ROOT / "NUMERIA_V186_M53"
        run(src / "verify53.py")
        if args.mode == "test":
            run(HERE / "test_matrix.py")
            return
        complete = True
        for p in ([args.parity] if args.parity else ("1", "0")):
            dest = out / f"sector-{args.mode}-{p}.json"
            if args.mode == "53":
                run(src / "m53.py", p, dest)
                if dest.read_bytes() != (src / f"sector-{p}.json").read_bytes():
                    raise ValueError("M53 replay differs")
            else:
                temporary = Path(directory) / dest.name
                result = subprocess.run(
                    [sys.executable, "-O", HERE / "matrix.py", args.mode, p, temporary],
                    cwd=directory,
                    env=env,
                )
                if result.returncode not in (0, 2) or not temporary.is_file():
                    raise RuntimeError(f"calculation failed for parity {p}")
                data = json.loads(temporary.read_bytes())
                passed = verify_sector(data, int(args.mode), int(p))
                if passed != (result.returncode == 0):
                    raise ValueError("inconsistent exit status")
                complete &= passed
                dest.write_bytes(temporary.read_bytes())
                if args.compare:
                    reference = json.loads((HERE / dest.name).read_bytes())
                    if not verify_sector(reference, int(args.mode), int(p)):
                        raise ValueError("incomplete reference")
                    for key in (
                        "width",
                        "spatial_cap",
                        "boxes",
                        "tail_floor",
                        "far_floor",
                    ):
                        if reference[key] != data[key]:
                            raise ValueError(f"replay differs in {key}")
                    for a, b in zip(reference["trials"], data["trials"], strict=True):
                        for key in ("status", "Schur", "physical"):
                            if a[key] != b[key]:
                                raise ValueError(f"replay differs in {key} at {a['h']}")
        if not complete:
            raise SystemExit(2)


if __name__ == "__main__":
    main()
