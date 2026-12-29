"""Start in a temporary directory and authenticate all inherited files."""

from pathlib import Path
from hashlib import sha256
import tempfile, subprocess, sys, os, argparse

import verify194 as records

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "NUMERIA_V186_M193"
PIN = "ddf20f6c2f097d053fe5bde944dbba6060457f19953d4e1dc43ee82bb92ae00a"
CASES = tuple(f"{tag}-{p}" for tag in records.PROFILES for p in (0, 1))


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
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--tests-only", action="store_true")
    mode.add_argument("--sector", choices=CASES)
    mode.add_argument(
        "--summarize",
        action="store_true",
        help="merge the regenerated sectors and recompute analytic controls",
    )
    ap.add_argument("--output", type=Path, default=Path("m194-results"))
    ap.add_argument("--compare", action="store_true")
    args = ap.parse_args()
    out = args.output.resolve()
    sectors = [args.sector] if args.sector else CASES
    if not args.tests_only:
        out.mkdir(exist_ok=True, parents=True)
        targets = [] if args.summarize else [name + ".json" for name in sectors]
        if not args.sector:
            targets.extend(["analysis.json", "logloss.json", "RESULTS.json"])
        if out == HERE or any((out / name).exists() for name in targets):
            ap.error("choose a separate destination without existing targets")

    def compare(name):
        raw = (out / name).read_bytes()
        if args.compare and raw != (HERE / name).read_bytes():
            raise ValueError(f"byte comparison failed for {name}")
        print(name, sha256(raw).hexdigest(), flush=True)
        return records.read(raw)

    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        env = inputs(tmp)

        def run(*cmd):
            subprocess.run([sys.executable, "-P", *cmd], cwd=tmp, env=env, check=True)

        run(
            "-c",
            "import flint, sys; sys.exit(sys.version_info[:2]!=(3,12) or flint.__version__!='0.9.0')",
        )
        if not args.sector:
            for options in ([], ["-O"]):
                run(*options, HERE / "test194.py")
        if args.tests_only:
            return
        for sector in sectors:
            profile, parity = sector.split("-")
            name = sector + ".json"
            if not args.summarize:
                run("-O", HERE / "compute194.py", profile, parity, out / name)
            records.verify_sector(compare(name), profile, int(parity))
        if not args.sector:
            run("-O", HERE / "analysis194.py", out / "analysis.json")
            records.verify_analysis(compare("analysis.json"))
            run(
                "-O",
                "-c",
                "import sys; from pathlib import Path; from compute194 import write; "
                "from logloss194 import audit; root=Path(sys.argv[1]); write(audit(root),root/'logloss.json')",
                out,
            )
            records.verify_loss(compare("logloss.json"), out)
            with (out / "RESULTS.json").open("xb") as stream:
                stream.write(records.encode(records.summarize(out)))
            compare("RESULTS.json")


if __name__ == "__main__":
    main()
