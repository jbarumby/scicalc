"""S37 physical Schur inequalities and explicit conditions for a K400 comparison."""

from fractions import Fraction as F
from hashlib import sha256
import importlib.util
import json
from math import factorial
from pathlib import Path

from flint import arb, ctx
from reserve196 import EXTRA, FLAGS, need
from channel196 import CUTS, WEIGHT

ROOT = Path(__file__).resolve().parents[1]
PINS = {
    "NUMERIA_V186_M53/expand_m96_m128.py": "efc06b1a51d2feea92a05ca49e17ccf0921fe5ac958bce8ce5e8b0425471e3ac",
    "NUMERIA_V186_M53/m53.py": "8d3381fff09ac23e0aa257427dd31ee046bf79db24fc1aebbdffcc587a7a9d9d",
    "NUMERIA_V186_M104/verify.py": "f22714ac8b7bf35e3044e733d1baffb6001c65f8486b6fc25629a54a76839caa",
    "NUMERIA_V186_M104/sector-128-0.json": "b2c24a52cdf08ede541e291ea292b7b819d5491fcadf1997d84926040372232c",
    "NUMERIA_V186_M104/sector-128-1.json": "893083ca94f8790a50867c5e37c2275db67eaf530b78ee7a4b2f85de0fb972d0",
    "NUMERIA_V186_M195/bridge195.py": "ec272c22e7c17646355a58eeb3ef586e02a5c1300b11fd7955ebc7f150fc8eae",
}
D = F(2) ** -30
LAMBDA = D + EXTRA
RHO = F(1023, 16384)


def pinned(path):
    raw = (ROOT / path).read_bytes()
    need(sha256(raw).hexdigest() == PINS[path], path)
    return raw


def load(name, path):
    pinned(path)
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def restriction(a, p):
    v = load("_verify128", "NUMERIA_V186_M104/verify.py")
    raw = pinned(f"NUMERIA_V186_M104/sector-128-{p}.json")
    r = json.loads(raw)
    need(v.check(r, 128, p) and F(r["width"]) == a, "S37 M128")
    rows = {t["h"]: t for t in r["trials"]}
    for i, k in enumerate(("Schur", "physical")):
        need(0 < v.down(rows[128][k]) <= v.down(rows[96][k]), "M96 prefix floor")
    return dict(
        parity=p,
        prefix_verified=True,
        head_embedding=[96, 128],
        tail_start=r["J"],
        omitted=[96, 600],
        physical_inherited=rows[128]["physical"]["decimal_down"],
        physical_direct=rows[96]["physical"]["decimal_down"],
        schur_inherited=rows[128]["Schur"]["decimal_down"],
        schur_direct=rows[96]["Schur"]["decimal_down"],
    )


def alpha_upper(t):
    # Three shifts of Binet, including -log(pi).
    return ((7 + t) / (2 * arb.pi())).log() + arb(4) / 507


def physical(prior, data, width, p):
    a = prior.number(width)
    cap = F(data[f"S37-{p}.json"]["head"]["cap"]["cap"])
    modes = range(1200 + p, 2000, 2)
    B2 = 2 * sum(2 * m + 1 for m in modes) / a
    D2 = sum((2 * m + 1) * m * (m + 1) for m in modes) / (2 * a * a)
    T = 1_500_000
    log_tail = 2 * B2 / (arb.pi() * T) + D2 / (arb(1).exp() * T**2)
    pole = 4 * a * a.exp() * ((a / 2) ** 1200 / factorial(1200)) ** 2
    upper = alpha_upper(arb(T)) + log_tail + prior.number(cap) + pole
    need(0 < upper < 22 * arb(41) / 50 and LAMBDA * 352 > 22, "physical relative bound")
    return dict(
        parity=p,
        T=T,
        derivative_squared_upper=prior.endpoint(D2),
        endpoint_squared_upper=prior.endpoint(B2),
        log_tail_upper=prior.endpoint(log_tail),
        pole_upper=prior.endpoint(pole),
        trial_upper=prior.endpoint(upper),
        physical_1050=[
            ["193", str(F(2) ** (-376 + 12 * p))],
            ["407", str(D)],
            ["450", str(LAMBDA)],
        ],
        schur_1000_lower=str(LAMBDA * F(41, 50)),
        schur_1050_lower=str(LAMBDA * F(79, 100)),
    )


def power_bound(p, m):
    # Shared phase for all powers of each prime.
    lp = arb(p).log()
    coefficients = [-2 * lp / arb(p**k).sqrt() for k in range(1, m + 1)]

    def bound(i):
        x = arb(2 * i + 1 - 4096, 1) / 4096
        y, z = arb(1), x
        total = arb(0)
        for c in coefficients:
            total += c * z
            y, z = z, 2 * x * z - y
        return total.upper()

    return max(map(bound, range(4096)))


def k400(prior, cap):
    symbol = alpha_upper(arb(4500)) - 2 + power_bound(2, 4) + power_bound(3, 2)
    symbol += sum(2 * arb(q).log() / arb(q).sqrt() for q in (5, 7, 11, 13, 17, 19))
    # Exact beta is positive. Keep an allowance for MPFR replacement.
    upper = (symbol + prior.number(F(1, 10**12))) * (
        1 + prior.number(F(1, 10**128))
    ) + prior.number(2 - cap + RHO)
    need(0 < upper < 15 and 240 * LAMBDA > 15, "K400 upper bound")
    return dict(
        symbol_upper=prior.endpoint(symbol),
        with_h_and_recovery_upper=prior.endpoint(upper),
        S1000_over_K400_conditional="1/240",
        requires_identified_D_and_G=True,
        requires_scalar_signs=True,
    )


def relative(prior, data, width, cap):
    # Restrict the contour gain to panels separated from zero.
    a = prior.number(width)
    eps = prior.number(F(1, 10**128))

    def refined(start, stop, r):
        radius = prior.number(r)
        x = a * start * (radius - 1 / radius) / 2
        return arb.pi() / (8 * x) * prior.energy(a, 3600, stop, r)

    g6 = prior.energy(a, 3600, 4000, F(149, 100)) + refined(4000, 4250, F(149, 100))
    g7 = refined(4250, 4500, F(49, 40))
    need(
        0 < g6 < arb(187) / 10**129 and 0 < g7 < arb(5) / 10**19,
        "remote gain",
    )
    lam = prior.number(LAMBDA)
    channel = 1 / prior.number(WEIGHT) + (1 + eps) / lam
    need(
        CUTS == (4250, *range(4256, 4500, 16), 4500)
        and WEIGHT == F(1, 512)
        and channel < 529,
        "physical GL channel",
    )
    tau = 22**2 * g7 * 200 / 3
    _, _, edge, _ = prior.far(width, cap)
    tail = prior.number(F(16, 1000)) - 2 * tau * g7
    need(
        0 < tau < arb(161) / 10**16 and tail > arb(15) / 1000,
        "tail after channel",
    )
    rows = []
    for p in (0, 1):
        r = data[f"RESULT_P{p}.json"]
        e, h = F(r["inherited_e_exact"]), F(r["inherited_h_exact"])
        delta = arb(2) ** (-376 + 12 * p)
        mixed = 1 / (delta * lam).sqrt()
        # The beta variation in M195 includes the factor 4*(10^57+1).
        need(
            0 < h < F(15, 1000) and mixed + 1 / lam < 10**4 * (10**57 + 1),
            "scalar scale",
        )
        M = arb(45) / 10**90
        losses = dict(
            first_six=22**2 * g6 * (1 + eps) * 100 / delta,
            last=1058 * tau,
            edge_far=edge**2 * 200 / delta,
            edge_finite=edge * (2 * mixed + 1 / lam),
            omitted=22 * 512 * (2 * M * mixed + M**2 / lam),
            beta=arb(1) / 10**210,
            recovery=arb(2) ** -60,
        )
        eta = sum(losses.values())
        margin = (prior.number(e) - eta * 15) / (1 + eta)
        need(
            min(losses.values()) > 0
            and eta < prior.number(("1.44e-9", "1.78e-11")[p])
            and margin > prior.number(("0.00060218", "2.76e-8")[p]),
            "remote comparison",
        )
        rows.append(
            dict(
                parity=p,
                losses_upper={k: prior.endpoint(v) for k, v in losses.items()},
                relative_upper=prior.endpoint(eta),
                conditional_margin_lower=prior.lower(margin),
            )
        )
    return dict(
        subject_to_channel_replay=True,
        conditional_on_localization_and_historical_blocks=True,
        requires_S16_trace=False,
        requires_R_norm_upper=False,
        head_weight=str(WEIGHT),
        gl144_nodes=144 * (len(CUTS) - 1),
        channel_over_W_upper=prior.endpoint(channel),
        first_six_upper=prior.endpoint(g6),
        last_upper=prior.endpoint(g7),
        last_cost_upper=prior.endpoint(tau),
        tail_after_channel_lower=prior.lower(tail),
        parities=rows,
    )


def audit():
    for path in PINS:
        pinned(path)
    prior = load("_bridge195", "NUMERIA_V186_M195/bridge195.py")
    baseline = prior.audit()
    data = prior.inputs()
    width = F(baseline["half_width"])
    cap = F(data["moment_budget.json"]["trials"][-1]["global_exterior_cap_upper_exact"])
    with ctx.workprec(prior.BITS):
        return dict(
            stage="M196",
            bits=prior.BITS,
            sources=PINS.copy(),
            half_width=str(width),
            M195_digest=prior.digest(baseline),
            M96_from_M128=[restriction(width, p) for p in (0, 1)],
            physical_subject_to_reserve_replay=[
                physical(prior, data, width, p) for p in (0, 1)
            ],
            physical_S1000_over_S3600_lower="1/352",
            relative_intermediate_cost_upper="351/352",
            missing_intermediate_dimension=2600,
            K400=k400(prior, cap),
            remote=relative(prior, data, width, cap),
            K400_reconstructed=False,
            trace_recomputed=False,
            V86_spectral_recomputed=False,
            **dict.fromkeys(FLAGS, False),
        )


def validate(record):
    # Recompute the scalar proof, independently of both matrix replays.
    def canonical(d):
        return json.dumps(d, sort_keys=True, separators=(",", ":"), allow_nan=False)

    need(canonical(record) == canonical(audit()), "S30/S37 scalars")


if __name__ == "__main__":
    print(json.dumps(audit(), sort_keys=True, indent=2))
