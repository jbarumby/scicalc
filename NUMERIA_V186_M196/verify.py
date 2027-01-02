"""Check manifest coverage and exact rational relationships without recomputing the matrices."""

from records196 import (
    HERE,
    PRIOR,
    CASES,
    BRIDGE,
    read,
    encode,
    summarize,
    hash_bytes,
    check,
)
from replay196 import PIN


def manifest(root):
    items = {}
    for line in (root / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        check(
            name not in items and root in (root / name).resolve().parents,
            "manifest entry",
        )
        check(hash_bytes((root / name).read_bytes()) == digest, name)
        items[name] = digest
    return set(items)


def verify():
    check(hash_bytes((PRIOR / "SHA256SUMS").read_bytes()) == PIN, "base digest")
    manifest(PRIOR)
    expected = {
        p.relative_to(HERE).as_posix()
        for p in HERE.rglob("*")
        if p.is_file() and p.suffix in (".md", ".py", ".json", ".sh")
    }
    check(manifest(HERE) == expected, "untracked evidence or manifest gap")
    check(
        {p.stem for p in (HERE / "certificates").glob("*.json")}
        == set(CASES) | set(BRIDGE) | {"analysis", "channel-0", "channel-1"},
        "sectors",
    )
    for name, result in zip(
        ("RESULTS.json", "FAILURE_DIAGNOSTICS.json"), summarize(HERE), strict=True
    ):
        raw = (HERE / name).read_bytes()
        check(encode(result) == raw and read(raw) == result, "summary " + name)
    print("M196 hashes, scope and rational checks passed. Full Arb replay is separate.")


if __name__ == "__main__":
    verify()
