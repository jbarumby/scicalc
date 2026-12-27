"""Numerical certificates and loss comparison at a fixed normalization."""

import json
import hashlib
from fractions import Fraction
from pathlib import Path
import sys
import flint
from flint import arb, arb_mat, ctx

from certify import need, ball, b, subset
from assembly import box
import variational as v
import recovery as m
import binetaudit
from verify192 import SCOPES

PARENT = "713d8e112d8eb22a35aed4df077e2c526141951f"


def attempt(params, mats, data):
    p = params["p"]
    ypower, scan = m.scan(p, mats[0], data)
    cases = []
    for label, nlog, ntrans, k in [
        ("shifted", 0, 832, -6),
        ("recovered", m.LIFT, m.R, ypower),
    ]:
        M, debits, pivots = m.optimize(mats[0], data, arb((1, k)), nlog, ntrans)
        print(label, p, len(pivots), "metric blocks", flush=True)
        diagnostic, u = v.diagnose(M, p)
        with ctx.workprec(1536):
            scores = v.breakdown(M, mats[0], data.W, data.V, debits, v.direction(p))
            refined = v.breakdown(M, mats[0], data.W, data.V, debits, u)
            # Reference integer direction in the natural 600-coordinate order.
            coords = [
                str(int((x * arb((1, 256))).floor().unique_fmpz())) for x in u.entries()
            ]
            scaled = arb_mat(v.SIZE, 1, list(map(int, coords)))
            q = v.quad(M, scaled) / v.dot(scaled, scaled)
            if diagnostic["status"] == "negative_minorant":
                need(q < 0, "integer witness failed")
        cases.append(
            dict(
                label=label,
                translations=ntrans,
                log_tests=nlog,
                y_power=k,
                metric=pivots,
                diagnosis=diagnostic,
                historical_direction=scores,
                refined_direction=refined,
                integer_direction=coords,
                integer_rayleigh=box(q),
            )
        )
        del M, u
    return dict(
        head=params,
        tail_start=m.J,
        partition=list(m.CUTS),
        order=6,
        rank_angular=20,
        order_binet=20,
        bits=[m.b.HEAD_BITS, m.b.PROJECTION_BITS, m.b.CONTACT, m.b.WORK, 1536, 3072],
        accounting=data.stats,
        scan=scan,
        cases=cases,
    )


def replay_new(p):
    with m.configured():
        params, raw = m.b.head.assemble(p)
        mats = [m.b.head.canonical(x) for x in raw]
        del raw
        data = m.collect(params, mats)
        return attempt(params, mats, data)


def bound(x):
    n, e = x["dyadic"]
    return Fraction(int(n)) * Fraction(2) ** e


def comparison(old, new):
    pairs = []
    base = old["diagnosis"]
    for item in new["cases"]:
        d = item["diagnosis"]
        gain = [
            bound(d["sigma_lower"]) - bound(base["sigma_upper"]),
            bound(d["sigma_upper"]) - bound(base["sigma_lower"]),
        ]
        pairs.append(dict(to=item["label"], sigma_change=[str(x) for x in gain]))
        base = d
    return pairs


def local_changes(new, p):
    """Isolate direct low-block effects at J=193. No eliminated-band feedback."""
    with ctx.workprec(1536), m.configured():
        # The transpose of the boundary is handled by the factor 2.
        a = Fraction(new["head"]["width"])
        w = v.direction(p)
        x = subset(w, 0, m.H)
        u = subset(w, m.J, m.S)
        n = 2 * m.J + p
        old, now = arb((1, -16)), m.b.reserve()
        ledger = new["accounting"]
        eps, legacy, rho, loss = [
            arb(tuple(map(int, ledger[k]["dyadic"])))
            for k in ("eps", "legacy_eps", "rho", "tail_loss")
        ]
        headnorm, lownorm = v.dot(x, x), v.dot(u, u)
        # Compare to the old tail loss at the SAME cut. Then replace
        # the Binet constant and finally change both reserves.
        classical = sum(
            (
                u[i, 0] ** 2 * (2 * b(ball(a), n + 2 * i) + b(ball(a), n).sqrt() / 3)
                for i in range(u.nrows())
            ),
            arb(0),
        )
        tail = classical - (loss + legacy - eps) * lownorm
        remainder = (legacy - eps) * lownorm + (
            (legacy + rho) ** 2 - (eps + rho) ** 2
        ) * headnorm / old
        reserve = (
            2 * (old - now) * lownorm
            - (eps + rho) ** 2 * (1 / now - 1 / old) * headnorm
        )
        D = arb_mat(u.nrows(), m.H)
        m.b.correct_boundary(D, a, p)
        cross = 2 * v.dot(u, D * x)
        need(tail > 0 and remainder > 0 and reserve > 0, "direct low-block gains")
        return dict(
            classical_to_powers=box(tail),
            binet=box(remainder),
            reserve=box(reserve),
            signed_boundary=box(cross),
        )


def certificate(p, old, new):
    achieved = any(case["diagnosis"]["status"] == "positive" for case in new["cases"])
    return dict(
        stage="NUMERIA V186 M192R1-MANDL",
        base_commit=PARENT,
        python="3.12",
        flint="0.9.0",
        parity=p,
        index=v.Q,
        degree=2 * v.Q + p,
        M192=old,
        M192R1=new,
        changes=comparison(old, new),
        local_effects_on_historical_direction=local_changes(new, p),
        target_certified=achieved,
        **dict.fromkeys(SCOPES, False),
    )


def encode(obj):
    return (json.dumps(obj, sort_keys=True, indent=2) + "\n").encode("utf-8")


def save(path, obj):
    with path.open("xb") as f:
        f.write(encode(obj))


def summary(payloads, audit):
    sectors = []
    for raw in payloads:
        obj = json.loads(raw)
        p = obj["parity"]
        entry = dict(
            parity=p,
            degree=obj["degree"],
            sha256=hashlib.sha256(raw).hexdigest(),
            target_certified=obj["target_certified"],
        )
        names = ["M192", "shifted", "recovered"]
        for name, src in zip(
            names, [obj["M192"], *obj["M192R1"]["cases"]], strict=True
        ):
            d = src["diagnosis"]
            entry[name] = {
                k: d[k]
                for k in [
                    "sigma_lower",
                    "sigma_upper",
                    "sigma_display",
                    "status",
                    "physical_floor",
                ]
                if k in d
            }
        sectors.append(entry)
    return dict(
        stage="NUMERIA V186 M192R1-MANDL",
        base_commit=PARENT,
        scope="S37",
        head=193,
        tail_start=193,
        index=192,
        binet=audit,
        sectors=sectors,
        target_certified=all(s["target_certified"] for s in sectors),
        **dict.fromkeys(SCOPES, False),
    )


if __name__ == "__main__":
    need(
        sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0", "environment"
    )
    action, p, path = sys.argv[1:]
    if action == "M192":
        save(Path(path), v.replay_historical(int(p)))
    elif action == "M192R1":
        save(Path(path), replay_new(int(p)))
    elif action == "join":
        parts = [
            json.loads(Path(f"{tag}{p}.json").read_bytes()) for tag in ("old", "new")
        ]
        save(Path(path), certificate(int(p), *parts))
    elif action == "summarize":
        root = Path(path).parent
        data = [(root / f"sector-{i}.json").read_bytes() for i in (0, 1)]
        save(Path(path), summary(data, binetaudit.audit()))
    else:
        raise ValueError("unknown task")
