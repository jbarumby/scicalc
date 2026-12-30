"""S30/S37 bridge. Bound constants, not the unarchived dense matrices."""

from fractions import Fraction as F
import csv
from hashlib import sha256
from io import BytesIO
import json
from math import comb, factorial
from pathlib import Path
from zipfile import ZipFile

from flint import arb, ctx, fmpq

ROOT = Path(__file__).resolve().parents[1]
BITS = 1024
BANDS = (0, 500, 1000, 2000, 3000, 4000, 4250, 4500)
RADII = (18, 9, F(9, 2), F(11, 4), F(7, 4), F(8, 5), F(4, 3))
A = F(1568, 1000)
OMEGA = 150_000_000
PINS = {
    "NUMERIA_P93V87/evidence/v86-table.zip": "2e117f8bd71205c6a3d875497f34465630034f918aa5a7031ca0de5a97185553",
    "NUMERIA_P93V87/localization.json": "cee5f89f984e6e9acf7ba2b453f543bf6607e309aa6cea4062e54509e801443e",
    "NUMERIA_P93V87/moment_budget.json": "db0f6410300552551ab35a4cc1ad5c9fc2942982571a49f8e43b5a7dd23f7e88",
    "NUMERIA_P93V87/refine.json": "e85c972e489dd993264a6f49a8afb2e2757d9d185b137d3d9e85d37732cbf0b8",
    "NUMERIA_V186S16/RECEIPT.json": "d4be8b018e521008704f5b631b4e205751bdf96a167b64cb13e380d2f5b61992",
    "NUMERIA_V186S27C/PROOF.md": "0dd39dc351cd3af44fcde1d4299a4c401c515738efee7e4a448244c72c237b9b",
    "NUMERIA_V186S27C/evidence/GL144.json": "052e54bf1e9aa230195ed4cfd56b6fdd71573dfaafb3ce02ab2bf2ea5fe9bfb3",
    "NUMERIA_V186S27C/pinned/beta.json": "6b3d0923571b9fd66031ce918b121e1adbf7fa426d139fd3f5fad145f2cf3adf",
    "NUMERIA_V186S30/DEBITS.json": "648aa1779600d7eefacb8bb34a499977451fcdf13ba91a306ccfb808be58aec5",
    "NUMERIA_V186S30/final/RESULT_P0.json": "180a2e1920e9c02a12bc86658753c29e4b4c4cbb8e2ae9289dfb03fa409c5a4d",
    "NUMERIA_V186S30/final/RESULT_P1.json": "a4fcf84bf956b2efbc6d5ccfce0e78df9fce39a958a8cf6c9bca49880ea19fa3",
    "NUMERIA_V186S30/REPLAY.json": "f2c65963edd4a13778364bf2523b987f46ce93b7bfc45b6900ff9af0c1a94e21",
    "NUMERIA_V186S30/RESULTS_V186S30.json": "f711e5799648df08143c8fec082c1b9d15e9617eb1ded76b34eaed86189822f2",
    "NUMERIA_V186S37/replay/NUMERIA_V186S32/evidence/CAP.json": "a2691ecaf3c85c3fae5bc1b0fa647676b9db51895509998178a3ddb064d8f501",
    "NUMERIA_V186_M193/evidence.json": "8c84c8de7559a9cd9fc55cf5f6c5dec96a67214afedc605475eb3052dd2ef548",
    "NUMERIA_V186_M193/S37-0.json": "d0883abc49309fc740254b0763b1894beabd7c20ba3e4630fe15554feb6b6060",
    "NUMERIA_V186_M193/S37-1.json": "f44135f34fe0a06a2443a8eebeb440ad8f1a659edd1366d7a1cfe527ea807e93",
}


def need(ok, why):
    if not ok:
        raise ArithmeticError(why)


def inputs():
    data = {}
    for path, pin in PINS.items():
        raw = (ROOT / path).read_bytes()
        need(sha256(raw).hexdigest() == pin, path)
        data[Path(path).name] = json.loads(raw) if path.endswith(".json") else raw
    return data


def number(x):
    t = F(x)
    return arb(fmpq(t.numerator, t.denominator))


def endpoint(x, *, upper=True):
    with ctx.workprec(104):
        y = x.upper() if upper else x.lower()
        need(
            y.is_exact() and y.is_finite() and (y >= x if upper else y <= x), "endpoint"
        )
        m, e = y.man_exp()
        return [str(m), int(e)]


def lower(x):
    return endpoint(x, upper=False)


def digest(x):
    return sha256(
        json.dumps(x, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def rule(d):
    rec = d["GL144.json"]
    cuts = sorted({*(F(i, 4) for i in range(65)), *range(16, 4500, 16), *BANDS})
    panels = []
    counts = [0] * 7
    for left, right in zip(cuts, cuts[1:]):
        group = next(i for i, b in enumerate(BANDS[1:]) if right <= b)
        need(
            BANDS[group] <= left < right
            and right - left <= (16 if left >= 16 else F(1, 4)),
            "panel coverage",
        )
        panels.append([str(left), str(right), group])
        counts[group] += 1
    need(
        len(panels) == rec["panels"] == 349
        and digest(panels) == rec["schedule_sha256"],
        "GL144 mesh",
    )
    omitted = (*range(93), 96, 97)
    length = sum(cuts[i + 1] - cuts[i] for i in omitted)
    need(
        len(omitted) == 95
        and length == 512
        and cuts[max(omitted) + 1] == 544
        and counts[-1] == 17,
        "omission mesh",
    )
    # Recover the canonical bounds from independent Arb Legendre evaluations.
    n = 144
    scale = 2**768
    curvature = sum(
        comb(n, j) * comb(2 * n - 2 * j, n) * (n - 2 * j) * (n - 2 * j - 1)
        for j in range(n // 2)
    )
    error = number(F(curvature, 2 ** (n + 769)))
    nodes = [arb.legendre_p_root(n, j, weight=True) for j in range(n)]
    roots = sorted([(x, w) for x, w in nodes if x > 0], key=lambda v: v[0].mid())
    need(len(roots) * 2 == rec["roots"] == n and rec["moments"] == 2 * n, "GL degree")
    rows = []
    for x, w in roots:
        k = int((x * scale).floor().unique_fmpz())
        l = arb((k, -768))
        u = arb((k + 1, -768))
        mid = arb((2 * k + 1, -769))
        sign = 1 if l.legendre_p(n) > 0 else -1
        need(
            l < x < u and u < 1 and sign * l.legendre_p(n) > 0 > sign * u.legendre_p(n),
            "root bracket",
        )
        deriv = abs(
            n * (mid.legendre_p(n - 1) - mid * mid.legendre_p(n)) / (1 - mid**2)
        )
        need(deriv > error, "simple root")
        lo = int(
            (2 * scale / ((1 - l * l) * (deriv + error) ** 2)).floor().unique_fmpz()
        )
        hi = int(
            (2 * scale / ((1 - u * u) * (deriv - error) ** 2)).ceil().unique_fmpz()
        )
        need(0 < lo < w * scale < hi, "weight")
        rows.append(
            dict(x=[str(k), str(k + 1)], w=[str(lo), str(hi)], signs=[sign, -sign])
        )
    need(digest(rows) == rec["rows_sha256"], "canonical GL weights")
    for j in range(2 * n):
        moment = sum((w * x**j for x, w in nodes), arb(0))
        need(
            moment.contains(number(F(1 + (-1) ** j, j + 1)))
            and moment.rad() < arb((1, -970)),
            "Arb moment",
        )
    return dict(
        panels=len(panels),
        band_panels=counts,
        omitted=len(omitted),
        omitted_length=int(length),
        evaluated_nodes=(len(panels) - len(omitted)) * n,
        moments=2 * n,
        rows_sha256=digest(rows),
        schedule_sha256=digest(panels),
    )


def ordinary(d):
    local = d["localization.json"]
    with ZipFile(BytesIO(d["v86-table.zip"])) as z:
        raw = z.read("deficit12.csv")
    need(
        sha256(raw).hexdigest()
        == local["table_sha256"]
        == d["CAP.json"]["spectral"]["table_sha256"],
        "deficit table",
    )
    rows = csv.reader(raw.decode("ascii").splitlines())
    need(next(rows) == ["left16", "right16", "deficit_micro"], "table header")
    groups = []
    end = 0
    for row in rows:
        l, r, v = map(int, row)
        need(l >= end and r == l + 1 and v > 0, "ordinary partition")
        if l > end + 32:
            groups.append([])
        groups[-1].append(v)
        end = r
    exc = local["exceptional_blocks"]
    regular = [g for j, g in enumerate(groups) if j not in exc]
    weights = local["ordinary_young_factors"]
    need(
        exc == [68, 175, 424]
        and len(groups) == 5157
        and len(regular) == len(weights) == 5154
        and min(weights) > 1
        and sum(map(len, regular)) == 36990,
        "Young factors",
    )
    mass = F(sum(k * sum(g) for k, g in zip(weights, regular, strict=True)), 16_000_000)
    need(
        mass == F(73845799753, 16_000_000) and arb.pi() > number(F(157, 50)),
        "ordinary mass",
    )
    coarse = (
        mass
        * 2
        * A
        / F(157, 50)
        * (2 * A / 16) ** 48
        / (factorial(48) * 49 * comb(48, 24) ** 2)
    )
    ratio = (
        sum(
            (comb(48, j) / arb((2 * j + 1) * (97 - 2 * j)).sqrt() for j in range(49)),
            arb(0),
        )
        / 2**48
    )
    need(
        0 < ratio < arb(21) / 1000 and number(coarse) * ratio < arb(17) / 10**123,
        "GL24 operator",
    )
    return dict(
        cells=36990,
        groups=len(regular),
        mass=str(mass),
        order=24,
        ratio_upper=endpoint(ratio),
        error_upper=endpoint(number(coarse) * ratio),
    )


def symbol(width):
    a = number(width)
    pi = arb.pi()
    kappa = arb(23).log() / arb(23).sqrt()
    delta = 2 * a - arb(23).log()
    need(0 < delta < arb(501) / 10**79 and 2 * a < arb(25).log(), "support")
    powers = []
    for r in range(2, 23):
        if all(r % j for j in range(2, r)):
            q = r
            while q < 23:
                powers.append((q, r))
                q *= r
    need(len(powers) == 12, "one regular term per power")
    mass = sum((2 * arb(r).log() / arb(q).sqrt() for q, r in powers), arb(0))
    alpha0 = (arb(1) / 4).digamma() - pi.log()

    def bounds(t):
        u = arb(1) / 4
        y = arb(t) / 2

        def g(x):
            return y**2 / (x * (x * x + y * y))

        s = alpha0 + sum((g(u + j) for j in range(1024)), arb(0))
        s += (1 + (y / (u + 1024)) ** 2).log() / 2
        return s, s + g(u + 1024)

    cap = max(2 + mass - alpha0, bounds(4500)[1] - 2 + mass)
    first = bounds(21_000_000)[0] - 2 - mass
    second = bounds(OMEGA)[0] - 2 - mass - kappa * arb(23) / 8
    need(
        cap < 21 and first > arb(1) / 200 and second > arb(9) / 100,
        "regular multiplier",
    )
    gamma = 4 * kappa * arb(23) / 15 * delta
    epsilon = gamma * delta**2 * OMEGA**3 / (9 * pi)
    need(
        OMEGA / pi < 48_000_000
        and gamma < arb(2005) / 10**79
        and epsilon < arb(6) / 10**206,
        "edge 23",
    )
    pole = (
        4
        * (2 * a.sinh()).sqrt()
        * (2 * a).sqrt()
        * (a / 2).exp()
        * (a / 2) ** 1200
        / factorial(1200)
    )
    need(pole < arb((1, -9000)), "projected pole")
    envelopes = []
    for y, shift, M in ((arb(15) / 64, 0, 100), (arb(15), 8, 10**41)):
        L = arb(1) / 4 + shift - y / 2
        U = arb(1) / 4 + shift + ((4500 if shift else 16) + 8 + y * 2) / 2
        need(0 < L and U * L > 1, "Binet domain")
        psi = (
            U.log()
            + pi / 2
            + 1 / (2 * L)
            + 1 / (12 * L**2)
            + (arb(16) / 7 if shift else 0)
        )
        b = 2 * a / pi * (2 * a * y).exp()
        env = b * (psi + pi.log() + 2 + mass * (arb(19).log() * y).cosh())
        need(0 < b < env < M, "GL144 analytic bound")
        envelopes.append(endpoint(env))
    gl = F(16 * (16 * 100 + 4484 * 10**41), 3 * 4**288)
    need(gl < F(1, 10**128), "GL144 error")
    return dict(
        regular=[list(q) for q in sorted(powers)],
        gap23_lower=lower(delta),
        weight23_upper=endpoint(kappa),
        low_upper=endpoint(cap),
        first_margin_lower=lower(first),
        edge_margin_lower=lower(second),
        gamma_upper=endpoint(gamma),
        epsilon_upper=endpoint(epsilon),
        pole_error_upper=endpoint(pole),
        envelopes_upper=envelopes,
        gl144_error=str(gl),
    )


def energy(a, cut, stop, radius):
    r = number(radius)
    d = r - 1 / r
    return (
        8 * (a * stop * d).exp() * r ** (-4 * cut) / (arb.pi() * d * (1 - 1 / r) ** 2)
    )


def beta(d, width, cap):
    data = d["beta.json"]
    a = number(width)
    weights = (F(1, 1024),) * 6 + (F(127, 128),)
    need(
        sum(weights) + F(2, 1024) == 1
        and data["source_moment_budget_sha256"]
        == PINS["NUMERIA_P93V87/moment_budget.json"],
        "beta source",
    )
    variation = F(0)
    rows = []
    for j, (raw, w, r) in enumerate(
        zip(data["coefficients"], weights, RADII, strict=True)
    ):
        b = F(raw["beta_exact_fraction"])
        g = F(raw["concentration_upper_exact"])
        l = F(raw["mpfr_lower_exact_binary_fraction"])
        u = F(raw["mpfr_upper_exact_binary_fraction"])
        need(
            raw["j"] == j
            and 0 < l <= b <= u < 1
            and g > 0
            and F(raw["band_weight_exact"]) == w,
            "beta band",
        )
        if not j:
            mu = 441 * g / (b * w)
        need(mu * b * w == 441 * g, "same beta scale")
        concentration = energy(a, 3675, BANDS[j + 1], r)
        need(0 < concentration < number(g), "3675 concentration")
        variation += max(u - b, b - l) * (BANDS[j + 1] - BANDS[j])
        rows.append(
            dict(
                band=j,
                weight=str(w),
                concentration_upper=endpoint(concentration),
                beta_upper=endpoint(number(b)),
            )
        )
    variation *= 4 * (10**57 + 1)
    need(variation < F(1, 10**214), "beta variation")
    gamma_max = F(2006, 10**79)
    need(
        F(2005, 10**79) + F(2005, 10**79) ** 2 * 48_000_000 * 1024 / mu < gamma_max,
        "edge reserve",
    )
    need(
        number(F(46, 1000))
        < number(mu)
        < 2
        - number(cap)
        - 22 * concentration
        - number(gamma_max) * 48_000_000
        - number(F(2, 10**122)),
        "3675 floor",
    )
    # Uniform bound on every omitted abscissa. Both the head and its transforms
    # keep the full GL rule. Only the cross and the new block are omitted.
    r = arb(12) / 5
    m = (
        (2 * number(A) / arb.pi()).sqrt()
        * 2
        * (number(A) * 544 * (r - 1 / r) / 2).exp()
        * r**-1200
        / (1 - 1 / r)
    )
    om = 22 * 512 * (10**57 * m + m * m)
    need(0 < m < arb(45) / 10**90 and om < arb(5) / 10**28, "95 omissions")
    return dict(
        rows=rows,
        mu_lower=lower(number(mu)),
        variation_upper=endpoint(number(variation)),
        trace_600_vector_upper=endpoint(m),
        omission_upper=endpoint(om),
    )


def recovery(d):
    blocks = d["refine.json"]["blocks"]
    need(
        [b["block"] for b in blocks] == [68, 175, 424]
        and all(
            0 < b["support_units_16"][1] - b["support_units_16"][0] <= 18
            for b in blocks
        ),
        "exceptional blocks",
    )
    mass = sum(F(b["fine_mass_upper_exact"]) for b in blocks)
    need(mass == F(6112960401, 512000000) < 12, "exceptional weight")
    a = number(A)
    r = arb(59)
    err = 2 * (a * 9 * (r - 1 / r) / 32).exp() * r**-26 / (1 - 1 / r)
    eps = 12 * 2 * a / arb.pi() * err**2
    debit = 16 * 1023 * eps**2
    need(
        0 < eps < arb(161) / 10**70
        and 0 < debit * arb(2) ** 376 < arb((1, -60))
        and debit * 10**114 < arb(5) / 10**18,
        "rank remainder",
    )
    return dict(
        blocks=3,
        mass=str(mass),
        degree_limit=26,
        known_moments=4,
        rank_upper=3 * (26 - 4),
        polynomial_error_upper=endpoint(err),
        coupling_error_upper=endpoint(eps),
        residual_debit_upper=endpoint(debit),
        relative_loss_bits=60,
        recovered_coefficient="1023/16384",
    )


def far(width, cap):
    a = number(width)
    low = energy(a, 3600, 4250, F(149, 100))
    last = energy(a, 3600, 4500, F(49, 40))
    edge = number(F(2006, 10**79)) * 48_000_000
    floor = 2 - number(cap) - 22 * last - edge - number(F(2, 10**122))
    need(
        0 < low < arb(13) / 10**124
        and 0 < last < arb(18) / 10**16
        and floor > arb(46) / 1000,
        "3600 energy",
    )
    return (
        low,
        last,
        edge,
        dict(
            cut=3600,
            first_six_upper=endpoint(low),
            all_seven_upper=endpoint(last),
            floor_lower=lower(floor),
            young_cost="3/100",
            retained_floor="2/125",
            trace_norm_squared_assumption=128,
        ),
    )


def parity(d, width, p, cap, low, last, edge):
    name = ("even", "odd")[p]
    geo = d["evidence.json"]["geometry"]["sectors"][p]
    physical = d[f"S37-{p}.json"]
    n = (376, 364)[p]
    need(
        F(physical["head"]["width"]) == width
        and physical["parity"] == geo["parity"] == p
        and physical["certificate"]["status"] == "positive"
        and physical["certificate"]["physical_floor"]["dyadic"]
        == geo["physical_E1050_floor"]
        == ["1", -n]
        and physical["accounting"]["reserve"]["dyadic"]
        == geo["physical_schur_193_to_1049_floor"]
        == ["1", -30]
        and geo["gram_1000_floor"] == "41/50"
        and geo["gram_1050_floor"] == "79/100"
        and geo["J_plus_rank"] == 12
        and geo["overlap_J3600"] == 5400,
        "physical basis",
    )
    evidence = d["CAP.json"]
    s = evidence["parities"][name]
    ordinary_cap = F(s["ordinary_cap_exact"])
    exceptional_cap = F(evidence["exceptional_refined_projected_norm_upper_exact"])
    total = ordinary_cap + exceptional_cap + F(1, 16)
    need(
        ordinary_cap == F(d["localization.json"]["ordinary_caps_exact"][name])
        and s["rows_verified"] == 5154
        and total
        == F(s["refined_exceptional_localization_cap_exact"])
        <= cap
        < F(49, 25),
        "localized cap",
    )
    record = d[f"RESULT_P{p}.json"]
    stage = d["RESULTS_V186S30.json"]["both_parities"][p]
    row = d["DEBITS.json"]["parities"][p]
    e, h = F(record["inherited_e_exact"]), F(record["inherited_h_exact"])
    need(
        record["parity"] == stage["parity"] == row["parity"] == p
        and record["K400_sha256"]
        == stage["K400_sha256"]
        == d["REPLAY.json"]["parities"][p]["K400_sha256"]
        and record["schur250_sha256"] == stage["schur250_sha256"]
        and stage["conditional_finite_positive"] is True
        and record["analytic_debits_extended_to_N1000_certified"] is False
        and F(record["metric400_floor_exact"]) > F(78, 100),
        "historical receipts",
    )
    need(
        sum(F(row[k]) for k in ("first_six", "edge_far", "last_band"))
        == F(row["far_total"])
        and F(row["far_total"]) + F(row["omitted_total"]) + F(1, 10**11) + F(1, 10**214)
        == e,
        "e identity",
    )
    # If gamma <= 1 and the S30 formula holds, this bounds ||R||_F.
    R = (2 * 10**56, 7 * 10**53)[p]
    need(
        0 < h < F(16, 1000)
        and 0 < e < 1
        and 0 < F(9, 10) * (1 - e) / h < R * R / (1 + F(1, 10**128)),
        "conditional R bound",
    )
    need(F(d["RECEIPT.json"]["trace_upper_rounded_up"][p]) < F(37, 100), "trace report")
    # Alternative charges replace all the historical e components at once.
    first_loss = 22**2 * low * R**2 * 100
    last_loss = 22**2 * last * (128 + 2) * 200 / 3
    edge_loss = edge**2 * R**2 * 200
    joint = edge * (R + 1) + number(F(5, 10**28) + F(1, 10**214) + F(5, 10**18))
    total_loss = first_loss + last_loss + edge_loss + joint
    margin = number(e) - total_loss
    need(
        first_loss > 0
        and last_loss > 0
        and edge_loss > 0
        and joint > 0
        and margin > arb(1) / 10**8,
        "Schur transfer budget",
    )
    need(
        e > (F("0.0006022047"), F("0.000000027892"))[p]
        and total_loss < number(("0.000002366", "0.000000007258")[p])
        and margin > number(("0.00059983", "0.00000002063")[p]),
        "displayed budget bounds",
    )
    return dict(
        parity=p,
        physical_floor_bits=n,
        schur_tail_bits=30,
        J1050_sha256=geo["J1050_sha256"],
        metric400_floor="41/50",
        metric450_floor="79/100",
        cap=str(total),
        diagonal_cap_without_young=str(total - F(1, 16)),
        K400_sha256=record["K400_sha256"],
        h_lower=lower(number(h)),
        e_lower=lower(number(e)),
        R_norm_conditional_upper=str(R),
        alternative_costs_upper=dict(
            first_six=endpoint(first_loss),
            last=endpoint(last_loss),
            edge_far=endpoint(edge_loss),
            finite=endpoint(joint),
        ),
        total_cost_upper=endpoint(total_loss),
        unused_e_lower=lower(margin),
        conditional_gain_dimensions_min=334,
    )


def audit():
    d = inputs()
    data = d["RESULTS_V186S30.json"]
    need(
        data["N"] == 1000
        and data["dimension_per_parity"] == 1012
        and data["K_dimension"] == 400
        and data["far_cut_retained"] == 3600
        and data["schur_split"] == [150, 250]
        and data["N1000_complement_eliminated"] is False
        and data["operator_identity_certified"] is False
        and d["DEBITS.json"]["original_analytic_operator_identity_certified"] is False
        and d["RECEIPT.json"]["trace_nodal_arithmetic_independently_recomputed"]
        is False
        and d["RECEIPT.json"]["geometry_member_sha256"]
        == d["evidence.json"]["J3600_member_sha256"],
        "historical scope",
    )
    width = F(d["CAP.json"]["width_exact"])
    need(
        0 < width < A
        and all(
            F(d[key]["width_exact"]) == width
            for key in ("refine.json", "localization.json", "moment_budget.json")
        )
        and d["CAP.json"]["cap_49_over_25_certified_on_matched_localized_complement"]
        is True
        and d["CAP.json"]["V86_spectral_recomputed_locally_in_this_run"] is False,
        "common geometry",
    )
    cap = F(d["moment_budget.json"]["trials"][-1]["global_exterior_cap_upper_exact"])
    with ctx.workprec(BITS):
        low, last, edge, far_record = far(width, cap)
        return dict(
            stage="M195",
            bits=BITS,
            half_width=str(width),
            sources=PINS.copy(),
            conditional_block_only=True,
            S30_bridge=False,
            full_1050=False,
            L2_certified=False,
            L3_certified=False,
            RH_certified=False,
            K400_reconstructed=False,
            trace_recomputed=False,
            V86_spectral_recomputed=False,
            missing_intermediate_dimension=2600,
            quadrature=rule(d),
            ordinary=ordinary(d),
            symbol=symbol(width),
            beta=beta(d, width, cap),
            exceptional=recovery(d),
            remote=far_record,
            parities=[parity(d, width, p, cap, low, last, edge) for p in (0, 1)],
        )


if __name__ == "__main__":
    print(json.dumps(audit(), sort_keys=True, indent=2))
