"""Authenticate original R4 bytes and run isolated verification or regeneration."""

import argparse
import ast
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

from replay import prepare, check, HERE

NAME = "NUMERIA_V186_M104R4"
ZIP = "42589782ee54b2969dacce87efe84e5af9864efa6d8a578f04b5f3fce523bbb3"
PATCH = "ac1e6ce020b3e8370c393ad71c292a46b53f9dd3cba6f40d757022ef8f87718d"


def authenticate(archive, patch, tmp):
    check(archive, ZIP)
    with ZipFile(archive) as z:
        z.extractall(tmp)
    pkg = tmp / NAME
    for folder in [pkg, *sorted((pkg / "deps").iterdir())]:
        entries = (folder / "SHA256SUMS").read_text().splitlines()
        for line in entries:
            digest, relative = line.split(maxsplit=1)
            check(folder / relative, digest)
        print(folder.name, len(entries), "hashes OK", flush=True)
    if patch:
        check(patch, PATCH)
        work = tmp / "diff"
        work.mkdir()
        subprocess.run(
            ["git", "apply", "--whitespace=nowarn", str(patch.resolve())],
            cwd=work,
            check=True,
        )

        def tree(folder):
            return {
                f.relative_to(folder): hashlib.sha256(f.read_bytes()).digest()
                for f in folder.rglob("*")
                if f.is_file()
            }

        expected = {k: v for k, v in tree(pkg).items() if k.parts[0] != "deps"}
        if tree(work / NAME) != expected:
            raise ValueError("ZIP/patch mismatch")
        print("patch agrees outside deps", len(expected), flush=True)
    return pkg


class ExplicitGuards(ast.NodeTransformer):
    def visit_Assert(self, node):
        error = ast.Call(
            ast.Name("AssertionError", ast.Load()),
            [node.msg or ast.Constant("guard")],
            [],
        )
        return ast.If(ast.UnaryOp(ast.Not(), node.test), [ast.Raise(error)], [])


def portable_tests(pkg):
    # Only the private extraction is modified. Never move a user's historical tree.
    history = pkg / "historical"
    shutil.copytree(pkg / "deps" / "NUMERIA_V186_M104R", history)
    for file in [
        pkg / "verify_m104r3.py",
        pkg / "test_smoke_stage4.py",
        pkg / "tamper_tests_m104r4.py",
        pkg / "tamper_tests_r4_bands.py",
        pkg / "deps/NUMERIA_V186_M104R3/test_m104r3.py",
        pkg / "deps/NUMERIA_V186_M104R3/tamper_tests_m104r3.py",
    ]:
        source = file.read_text().replace(
            'Path("/home/z/my-project/work_m96/NUMERIA_V186_M104R")',
            'Path(__file__).resolve().parent / "historical"',
        )
        # All paths are provided by prepare() and the authenticated deps list.
        tree = ast.parse(source)
        for stmt in tree.body[:]:
            if isinstance(stmt, ast.For) and getattr(stmt.target, "id", "") in (
                "_p",
                "_s",
            ):
                tree.body.remove(stmt)
            elif isinstance(stmt, ast.Expr) and ast.unparse(stmt).startswith(
                "sys.path.insert("
            ):
                tree.body.remove(stmt)
        # Integrity guards in the test harness must survive python -O.
        tree = ExplicitGuards().visit(tree)
        file.write_text(ast.unparse(ast.fix_missing_locations(tree)) + "\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("--patch", type=Path)
    parser.add_argument(
        "--mode", choices=["test", "regen", "matrix", "verify"], default="test"
    )
    parser.add_argument("--parity", choices=["0", "1"])
    parser.add_argument("--output", type=Path, default=Path("r4-results"))
    args = parser.parse_args()
    out = args.output.resolve()
    if args.mode == "regen" and out == HERE:
        parser.error("R4 output must be separate from independent M104 certificates")
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        pkg = authenticate(args.archive, args.patch, tmp)
        env = prepare(tmp)
        deps = [pkg / "deps" / ("NUMERIA_V186_M104R" + r) for r in ("3", "2", "")]
        env["PYTHONPATH"] = os.pathsep.join(
            [str(pkg), *map(str, deps), env["PYTHONPATH"]]
        )

        def run(*cmd):
            subprocess.run([sys.executable, *cmd], cwd=tmp, env=env, check=True)

        run("-c", "import flint,sys;sys.exit(flint.__version__ != '0.9.0')")
        if args.mode in ("regen", "matrix"):
            out.mkdir(exist_ok=True, parents=True)
            for p in ([args.parity] if args.parity else ["1", "0"]):
                name = f"sector-104-{p}.json"
                if args.mode == "regen":
                    run("-O", pkg / "m104r4.py", p, tmp / name, "104", "8000", "12000")
                    if (tmp / name).read_bytes() != (
                        pkg / "certificates" / name
                    ).read_bytes():
                        raise ValueError(f"regeneration differs: {name}")
                    shutil.copyfile(tmp / name, out / name)
                else:
                    run("-O", HERE / "r5.py", p, out / f"r5-{p}.json")
            return
        portable_tests(pkg)
        for flags in ([], ["-O"]):
            run(
                *flags,
                pkg / "verify_m104r4.py",
                out if args.mode == "verify" else pkg / "certificates",
            )
            run(*flags, pkg / "verify_m104r3.py", deps[0] / "certificates")
        if args.mode == "verify":
            for p in (0, 1):
                name = f"sector-104-{p}.json"
                if (out / name).read_bytes() != (
                    pkg / "certificates" / name
                ).read_bytes():
                    raise ValueError(name)
            return
        for flags in ([], ["-O"]):
            run(*flags, HERE / "test_r5.py")
        for flags in ([], ["-O"]):
            run(*flags, "-m", "unittest", "test_m104r4", "test_m104r3")
            run(*flags, pkg / "test_smoke_stage4.py")
            run(*flags, pkg / "tamper_tests_m104r4.py")
            run(
                *flags,
                pkg / "tamper_tests_r4_bands.py",
                pkg / "certificates/sector-104-1.json",
            )


if __name__ == "__main__":
    main()
