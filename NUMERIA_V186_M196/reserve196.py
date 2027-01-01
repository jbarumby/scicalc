"""S37. Rebuild M193 after subtracting an additional reserve on Q_600."""

from fractions import Fraction as F
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / "NUMERIA_V186_M193"
BASE = "59fe94461f573812e71e1f237cc3e20348d4f46b"
PINS = {
    "verify193.py": "044b9784c337d15ffba308c793f46a6895e734665f2140e3e125c2df1aa430cb",
    "S37-0.json": "d0883abc49309fc740254b0763b1894beabd7c20ba3e4630fe15554feb6b6060",
    "S37-1.json": "f44135f34fe0a06a2443a8eebeb440ad8f1a659edd1366d7a1cfe527ea807e93",
}
EXTRA = F(1, 16)
FLAGS = (
    "S30_bridge",
    "full_1050",
    "L2_certified",
    "L3_certified",
    "RH_certified",
    "arbitrary_windows_certified",
)


def need(ok, label):
    if not ok:
        raise ValueError(label)


def pinned(name):
    raw = (ORIGINAL / name).read_bytes()
    need(sha256(raw).hexdigest() == PINS[name], name)
    return raw


def historical():
    pinned("verify193.py")
    spec = importlib.util.spec_from_file_location("_v193", ORIGINAL / "verify193.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def header(p):
    need(type(p) is int and p in (0, 1), "parity")
    return dict(
        stage="M196-S37",
        status="certified_positive",
        base_commit=BASE,
        source=PINS[f"S37-{p}.json"],
        parity=p,
        extra_reserve=dict(
            amount=str(EXTRA),
            start=600,
            returned_to=[193, 600],
            bands=[600, 3000, 6000],
            exterior=True,
        ),
        **dict.fromkeys(FLAGS, False),
    )


def verify(record, p):
    """Check directed bounds. Full validation also requires byte-for-byte replay."""
    original = header(p)
    fields = {"head", "accounting", "proposal", "certificate"}
    need(
        set(record) == fields | set(original)
        and all(
            record[k] == v and type(record[k]) is type(v) for k, v in original.items()
        ),
        "S37 metadata",
    )
    v = historical()
    old = v.load(pinned(f"S37-{p}.json"))
    v.verify_sector(old, "S37", p)
    need(record["head"] == old["head"], "M193 head")
    a, ref = record["accounting"], old["accounting"]
    changed = {"tail_loss", "ledger", "exterior_floor"}
    need(
        set(a) == (set(ref) - {"tail_loss"}) | {"tail_loss_with_reserve"}
        and all(a[key] == ref[key] for key in set(ref) - changed),
        "unchanged S37 charges",
    )

    def moved(x, y):
        need(abs(x - y - EXTRA) <= F(2) ** -720, "one reserve debit")

    moved(v.up(a["tail_loss_with_reserve"]), v.up(ref["tail_loss"]))
    moved(v.down(ref["exterior_floor"]), v.down(a["exterior_floor"]))
    need(len(a["ledger"]) == 2, "bands")
    for q, z in zip(a["ledger"], ref["ledger"], strict=True):
        need(
            set(q) == set(z) and all(q[k] == z[k] for k in set(z) - {"floor", "pivot"}),
            "same columns",
        )
        moved(v.down(z["floor"]), v.down(q["floor"]))
        need(0 < v.down(q["floor"]) and v.down(q["pivot"]) > 0, "shifted LDL")
    trial = record["proposal"]
    need(
        (trial["rows"], trial["columns"]) == (960, 600)
        and v.re.fullmatch("[0-9a-f]{64}", trial["digest"])
        and v.up(trial["central_defect_max"]) >= 0,
        "trial",
    )
    v.check_positive(record["certificate"], "S37", p, 600, v.down(a["reserve"]))


def wrap(p, params, data, proposal, result):
    stats = dict(data.stats)
    stats["tail_loss_with_reserve"] = stats.pop("tail_loss")
    record = dict(
        **header(p),
        head=params,
        accounting=stats,
        proposal=proposal,
        certificate=result,
    )
    record = json.loads(json.dumps(record))
    verify(record, p)
    return record


def produce(p):
    import flint
    from flint import ctx, arb
    import recovery as m
    from produce import head_input, w, b, EXPONENTS, gram_test, direct_bound

    need(sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "runtime")
    with w.geometry("S37"):
        need(
            (w.H, m.S, m.F, m.R, m.LIFT) == (193, 600, 6000, 864, 96)
            and tuple(m.CUTS) == (600, 3000, 6000),
            "S37 parameters",
        )
        params, mats = head_input("S37", p)
        beta = b.ball(EXTRA)
        need(beta.is_exact(), "dyadic debit")
        old_loss = m.loss
        try:
            # m.collect subtracts its common term on the whole of Q193.
            m.loss = lambda a, p, eps: old_loss(a, p, eps) + beta
            data = m.collect(params, mats)
        finally:
            m.loss = old_loss
        # Refund exactly those modes strictly below index 600.
        need(data.W.nrows() == data.W.ncols() == 600 - 193, "refund support")
        for i in range(600 - 193):
            data.W[i, i] += beta
        N, proposal = direct_bound(mats[0], data, arb((1, -7)))
        with ctx.workprec(1536):
            result = gram_test(N, arb((1, -EXPONENTS["S37"][p])))
        return wrap(p, params, data, proposal, result)


def summary(root):
    v = historical()
    out = []
    for p in (0, 1):
        raw = (Path(root) / "certificates" / f"reserve-{p}.json").read_bytes()
        record = v.load(raw)
        need(raw == v.encoded(record), "noncanonical record")
        verify(record, p)
        c = record["certificate"]
        out.append(
            dict(
                parity=p,
                status=record["status"],
                sha256=sha256(raw).hexdigest(),
                gram_error_upper=c["gram_error"]["dyadic"],
                physical_floor=c["physical_floor"]["dyadic"],
                reserve_193=str(F(2) ** -30),
                extra_reserve_600=str(EXTRA),
            )
        )
    return out


if __name__ == "__main__":
    sector, dest = sys.argv[1:]
    obj = produce(int(sector))
    with Path(dest).open("xb") as f:
        f.write(historical().encoded(obj))
