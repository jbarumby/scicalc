"""Pin the full M194 manifest and isolate the producer from the caller."""

import argparse
from hashlib import sha256
from pathlib import Path
import os, subprocess, sys, tempfile

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "NUMERIA_V186_M194"
PIN = "3abd5cb14d8631afea2b7411e0b61ded6f9288fbc1a8a24faeff2fbd0349482e"
from records195 import CASES, sector, read, encode, summarize, analytic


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
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--sector", choices=CASES)
    mode.add_argument(
        "--summarize",
        action="store_true",
        help="merge regenerated sectors and recompute analytic evidence",
    )
    mode.add_argument("--tests-only", action="store_true")
    parser.add_argument("--output", type=Path, default=HERE.parent / "m195-results")
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    sectors = [args.sector] if args.sector else list(CASES)
    if not args.tests_only:
        if out == HERE or HERE in out.parents:
            parser.error("use an output directory outside the M195 sources")
        (out / "certificates").mkdir(parents=True, exist_ok=True)
        names = (
            [] if args.summarize else ["certificates/" + v + ".json" for v in sectors]
        )
        if not args.sector:
            names.extend(
                [
                    "certificates/analysis.json",
                    "RESULTS.json",
                    "FAILURE_DIAGNOSTICS.json",
                ]
            )
        if any((out / f).exists() for f in names):
            parser.error("choose a fresh output directory")

    def compare(name):
        raw = (out / name).read_bytes()
        if args.compare and raw != (HERE / name).read_bytes():
            raise ValueError("byte mismatch: " + name)
        print(name, sha256(raw).hexdigest(), flush=True)
        return read(raw)

    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        env = inputs(tmp)

        def run(*argv):
            subprocess.run([sys.executable, "-P", *argv], cwd=tmp, env=env, check=True)

        run(
            "-c",
            "import sys,flint; sys.exit(sys.version_info[:2]!=(3,12) or flint.__version__!='0.9.0')",
        )
        if not args.sector:
            for opts in ([], ["-O"]):
                run(*opts, "-m", "unittest", "discover", "-s", HERE / "tests", "-v")
        if args.tests_only:
            return
        for stem in sectors:
            name = "certificates/" + stem + ".json"
            if not args.summarize:
                run("-O", HERE / "produce195.py", *map(str, CASES[stem]), out / name)
            sector(compare(name), *CASES[stem])
        if args.sector:
            return
        run("-O", HERE / "analysis195.py", out / "certificates" / "analysis.json")
        analytic(compare("certificates/analysis.json"))
        for name, record in zip(
            ("RESULTS.json", "FAILURE_DIAGNOSTICS.json"), summarize(out), strict=True
        ):
            with (out / name).open("xb") as stream:
                stream.write(encode(record))
            compare(name)


if __name__ == "__main__":
    main()
