"""Rebuild R5 from the six pinned R4 modules and the authenticated M53 inputs."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
M104 = HERE.parent
VENDOR_PIN = "9c26cfb8904cd6a6263a1d291f200a3c579ca697eab82053164e020ef216ff01"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def authenticate():
    manifest = HERE / "vendor.sha256"
    if digest(manifest) != VENDOR_PIN:
        raise ValueError("R4 source manifest mismatch")
    for hashes in (manifest, M104 / "SHA256SUMS"):
        for row in hashes.read_text().splitlines():
            expected, name = row.split(maxsplit=1)
            if digest(hashes.parent / name) != expected:
                raise ValueError(f"SHA-256 mismatch for {name}")


def compare(reference, result, parity):
    from verify_r5 import check

    check(json.loads(result.read_bytes()), parity)
    if reference.read_bytes() != result.read_bytes():
        raise ValueError(
            f"{result.name} differs from R5: {digest(result)} vs {digest(reference)}"
        )
    print(f"{result.name} SHA-256 {digest(result)} OK", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--parity", type=int, choices=(1, 0))
    parser.add_argument("--output", type=Path, default=Path("r5-results"))
    parser.add_argument("--tests-only", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    parities = (1, 0) if args.parity is None else (args.parity,)
    if not args.tests_only:
        out.mkdir(parents=True, exist_ok=True)
        for p in parities:
            if (out / f"r5-{p}.json").exists():
                parser.error(f"existing output for parity {p}, use an empty directory")

    authenticate()
    sys.path.insert(0, str(M104))
    from replay import prepare

    with tempfile.TemporaryDirectory() as tmp:
        env = prepare(Path(tmp))
        env["PYTHONPATH"] = os.pathsep.join(
            [str(HERE / "vendor"), str(M104), env["PYTHONPATH"]]
        )

        def run(*cmd):
            subprocess.run([sys.executable, "-P", *cmd], env=env, cwd=tmp, check=True)

        run("-c", "import flint,sys; sys.exit(flint.__version__ != '0.9.0')")
        run("-O", M104 / "verify_r5.py")
        run(M104 / "test_r5.py")
        run("-O", M104 / "test_r5.py")
        if args.tests_only:
            return
        for p in parities:
            name = f"r5-{p}.json"
            generated = Path(tmp) / name
            run("-O", M104 / "r5.py", str(p), generated)
            with (out / name).open("xb") as handle:
                handle.write(generated.read_bytes())
            compare(M104 / name, out / name, p)


if __name__ == "__main__":
    main()
