"""Recreate the authenticated S15 J3600 JSON member without an artifact download."""

from hashlib import sha256
import importlib.util
import json
from flint import arb, arb_mat, ctx
from bridge193 import ROOT, need, read_inputs, sources, point, dyadic

J_PIN = "38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82"
BESSEL_PIN = "64b3ace51f905d5955ae51f0e87a00851daeb863976bb6179a946de1543f3521"
PILOT_PIN = "049361c1fe88873805ce43ed37427ffce04b7fb9139e361a985102c4a2060fa8"


def recreate():
    # Use exactly the tile size and rounding sequence of response_pilot.py.
    path = ROOT / "NUMERIA_P93V40" / "bessel_energy.py"
    need(sha256(path.read_bytes()).hexdigest() == BESSEL_PIN, "Bessel source")
    need(
        sha256(
            (ROOT / "NUMERIA_V186S15" / "response_pilot.py").read_bytes()
        ).hexdigest()
        == PILOT_PIN,
        "S15 pilot",
    )
    spec = importlib.util.spec_from_file_location("bessel193", path)
    src = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(src)
    cells, refined, nodes, gram = read_inputs()[:4]
    with ctx.workprec(768):
        a, points, w, errors = sources(cells, refined, nodes, gram)
        pi = arb.pi()
        norm = [
            (-1) ** (n // 2) * (2 * a * (2 * n + 1) / pi).sqrt() for n in range(7200)
        ]
        raw = [arb_mat(12, 3000) for _ in range(2)]
        for start in range(0, 384, 16):
            tiles = arb_mat(
                12, 16, [w[i, k] for i in range(12) for k in range(start, start + 16)]
            )
            values = [[], []]
            for t in points[start : start + 16]:
                x = a * arb(t)
                bs = src.bessels_at_point(x.mid(), 7199)
                err = arb(0, (x.rad() / 2).upper())
                for p in (0, 1):
                    values[p].extend(
                        norm[n] * (bs[n] + err) for n in range(1200 + p, 7200, 2)
                    )
            for p in (0, 1):
                raw[p] += tiles * arb_mat(16, 3000, values[p])
        J = []
        for p in (0, 1):
            entries = gram["parities"][p]["projected"][0]["gram_intervals"]
            g = arb_mat([[point(l).union(point(h)) for l, h in row] for row in entries])
            I = arb_mat([[int(i == j) for j in range(12)] for i in range(12)])
            # S15 used the column-wise V87 factorization. Keep the operand
            # order even for scalar products, as Arb radii can differ.
            L = arb_mat(12, 12)
            for i in range(12):
                d = g[i, i] - sum((L[i, k] * L[i, k] for k in range(i)), arb(0))
                need(d > 0, "projected Gram")
                L[i, i] = d.sqrt()
                for j in range(i + 1, 12):
                    L[j, i] = (
                        g[j, i] - sum((L[i, k] * L[j, k] for k in range(i)), arb(0))
                    ) / L[i, i]
            inv = L.solve(I)
            for i in range(12):
                for k in range(3000):
                    raw[p][i, k] += arb(0, errors[i].upper())
            j = (inv * raw[p]).transpose()
            J.append(
                [
                    [
                        [dyadic(j[k, i].lower()), dyadic(j[k, i].upper())]
                        for i in range(12)
                    ]
                    for k in range(3000)
                ]
            )
        obj = dict(
            schema="NUMERIA.V186S15.J3600.1",
            N=3600,
            dimension=3000,
            rank=12,
            gram_sha256="04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a",
            source_nodes_sha256="1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a",
            J=J,
            old_J_overlap_count=1200,
            operator_certified=False,
        )
        actual = sha256(
            (json.dumps(obj, sort_keys=True, indent=2) + "\n").encode()
        ).hexdigest()
        need(actual == J_PIN, "J3600 member mismatch: " + actual)
        return obj
