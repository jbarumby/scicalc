"""Independent reconstruction of the physical enriched geometry through index 1049."""

import csv
import json
from hashlib import sha256
from io import BytesIO
from math import factorial
from pathlib import Path
from zipfile import ZipFile

from flint import acb, arb, arb_mat, ctx, fmpq, fmpq_poly

ROOT = Path(__file__).resolve().parents[1]
SOURCE = {
    "NUMERIA_P93V87/evidence/v86-table.zip": "2e117f8bd71205c6a3d875497f34465630034f918aa5a7031ca0de5a97185553",
    "NUMERIA_P93V87/refine.json": "e85c972e489dd993264a6f49a8afb2e2757d9d185b137d3d9e85d37732cbf0b8",
    "NUMERIA_P93V127/evidence/responses.json": "ec6f16a2fe776173daa93d74bf4a0b6847877cbb9a758a66c719f7537a90bda3",
    "NUMERIA_V186_M192R1/sector-0.json": "1b34e030c478fba71a55f6967c8515cff3f8341f2157131becdbba86c166856b",
    "NUMERIA_V186_M192R1/sector-1.json": "ec035e7c62f51897e2d89f5177a8c9d9970eb0f641c722a40b860acfc838a6dc",
    "NUMERIA_V186S30/PROOF_V186S30.md": "d3747d871bb90495237761a5b83fdf092d3c97a9715c2843188f01f5de4ed2ce",
    "NUMERIA_V186S30/REPLAY.json": "f2c65963edd4a13778364bf2523b987f46ce93b7bfc45b6900ff9af0c1a94e21",
    "NUMERIA_V186S30/RESULTS_V186S30.json": "f711e5799648df08143c8fec082c1b9d15e9617eb1ded76b34eaed86189822f2",
}
PREPARED = "e7e9db934bb073dcc7d01019ff89bc967af7abb1ce0915a160306053ca9c5f8a"
S43 = "e14a0ebbfcbc13d60bbca9d1edbf95de42c122d27bf4d18b745dae0f7d9851ce"
BANDS = ((68, 84258, 84276), (175, 107610, 107628), (424, 170839, 170856))
POWERS = (
    (2, 2),
    (3, 3),
    (4, 2),
    (5, 5),
    (7, 7),
    (8, 2),
    (9, 3),
    (11, 11),
    (13, 13),
    (16, 2),
    (17, 17),
    (19, 19),
)
BITS = 1408


def need(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def digest(data):
    return sha256(data).hexdigest()


def read_inputs():
    raw = {}
    for name, pin in SOURCE.items():
        data = (ROOT / name).read_bytes()
        need(digest(data) == pin, name)
        raw[Path(name).name] = data
    record = json.loads(raw["REPLAY.json"])
    stage = json.loads(raw["RESULTS_V186S30.json"])
    need(
        stage["N"] == 1000
        and stage["K_dimension"] == 400
        and stage["N1000_complement_eliminated"] is False
        and stage["dimension_per_parity"] == 1012
        and stage["far_cut_retained"] == 3600
        and stage["schur_split"] == [150, 250]
        and stage["localized_pole_independently_reproved"] is False
        and all(
            stage["both_parities"][p]["K400_sha256"]
            == record["parities"][p]["K400_sha256"]
            for p in (0, 1)
        )
        and record["operator_identity_certified"] is False
        and record["full_continuous_quadrature_certified"] is False,
        "historical scope",
    )
    receipt = Path("s43/NUMERIA_V186S43/HISTORICAL_BRIDGE.json").read_bytes()
    need(digest(receipt) == S43, "S43")
    historic = json.loads(receipt)
    prepared = Path("s37/NUMERIA_V186S32/sources/v97-prepared.zip").read_bytes()
    need(
        digest(prepared) == historic["V97_prepared_sha256"] == PREPARED, "V97 prepared"
    )
    with ZipFile(BytesIO(prepared)) as z:
        nodes, gram = z.read("nodes.json"), z.read("refined-gram.json")
    prior = json.loads(raw["responses.json"])
    need(
        digest(nodes) == historic["V97_nodes_sha256"]
        and digest(gram) == historic["V97_refined_gram_sha256"] == prior["gram_sha256"],
        "source geometry",
    )
    nodes, gram = json.loads(nodes), json.loads(gram)
    with ZipFile(BytesIO(raw["v86-table.zip"])) as z:
        table = z.read("deficit12.csv")
    need(digest(table) == gram["table_sha256"], "V86 table")
    cells = {
        int(i): int(w)
        for i, _, w in list(csv.reader(table.decode("ascii").splitlines()))[1:]
    }
    refined = json.loads(raw["refine.json"])
    need(
        nodes["nodes"] == gram["nodes_per_block"] == 128
        and nodes["width_exact"] == gram["width_exact"] == refined["width_exact"]
        and nodes["bits"] == gram["bits"] == prior["bits_fractional"] == 768,
        "geometry dimensions",
    )
    r1 = [json.loads(raw[f"sector-{p}.json"]) for p in (0, 1)]
    return cells, refined, nodes, gram, prior["geometry"], historic["parities"], r1


def moments(cells, left, right):
    # Regenerate only the three V87 source densities for the historical moments.
    # The physical matrix always includes 23 separately from this source recipe.
    with ctx.workprec(256):
        terms = [(arb(q).log(), 2 * arb(r).log() / arb(q).sqrt()) for q, r in POWERS]
        curvature = sum((v * w * w for w, v in terms), arb(0))
        step = arb(1) / 1024
        center = 32 * (left + right)
        density = []
        for k in range(64 * left, 64 * right):
            a = step * k
            arch = acb(arb(1) / 4, a / 2).digamma().real - arb.pi().log()
            value, slope = arb(0), arb(0)
            for w, v in terms:
                s, c = (w * (a + step / 2)).sin_cos()
                value += v * c
                slope -= v * w * s
            upper = 10**6 * (
                2 - arch + value + abs(slope) * step / 2 + curvature * step**2 / 8
            )
            tick = int(upper.ceil().unique_fmpz())
            density.append((k - center, max(0, min(cells[k // 64], tick))))
    return [
        fmpq(sum(w * ((i + 1) ** k - i**k) for i, w in density), 10**6 * k * 1024**k)
        for k in range(1, 132)
    ]


def sources(cells, refined, nodes, gram):
    a = fmpq(nodes["width_exact"])
    points, errors = [], []
    coeff = arb_mat(12, 384)
    for index, (label, left, right) in enumerate(BANDS):
        ref = refined["blocks"][index]
        node = nodes["blocks"][index]
        need(
            ref["block"] == node["block"] == label
            and ref["support_units_16"] == [left, right],
            "source supports",
        )
        ms = moments(cells, left, right)
        need(
            ms[0] == fmpq(ref["fine_mass_upper_exact"])
            and all(
                ms[k] == fmpq(ref["centered_even_moments_exact"][str(k)])
                for k in (6, 8)
            ),
            "source moments",
        )
        mid = fmpq(left + right, 32)
        length = fmpq(right - left, 16)
        offsets = [fmpq(t) - mid for t in node["nodes_exact"]]
        need(
            len(offsets) == 128 and all(abs(t) < length / 2 for t in offsets),
            "interpolation nodes",
        )
        polynomial = fmpq_poly([1])
        for t in offsets:
            polynomial *= fmpq_poly([-t, 1])
        l1 = [fmpq(0) for _ in range(4)]
        for i, t in enumerate(offsets):
            points.append(t + mid)
            numerator, remainder = divmod(polynomial, fmpq_poly([-t, 1]))
            denom = numerator(t)
            need(remainder == 0 and denom != 0, "cardinal polynomial")
            for j in range(4):
                value = (
                    sum((numerator[k] * ms[k + j] for k in range(128)), fmpq(0)) / denom
                )
                l1[j] += abs(value)
                coeff[4 * index + j, 128 * index + i] = arb(value)
        need(l1 == list(map(fmpq, node["weight_l1_exact"])), "exact V97 interpolation")
        epsilon = [
            2 * ms[0] * (length / 2) ** j * (a * length) ** 128 / factorial(128)
            for j in range(4)
        ]
        need(epsilon == list(map(fmpq, node["source_errors_exact"])), "source error")
        errors.extend(epsilon)
    need(
        errors == list(map(fmpq, gram["source_interpolation_errors_exact"])),
        "Gram source errors",
    )
    return arb(a), points, coeff, list(map(arb, errors))


def kernels(a, points):
    # Exact plane-wave kernel and direct interval Bessel recurrence, 0..2101.
    n = len(points)
    pi = arb.pi()
    norm = [(-1) ** (k // 2) * (2 * a * (2 * k + 1) / pi).sqrt() for k in range(2102)]
    samples = [arb_mat(n, 1051), arb_mat(n, 1051)]
    gram = [arb_mat(n, n), arb_mat(n, n)]
    for i, t in enumerate(points):
        x = arb(t) * a
        s, c = x.sin_cos()
        prev = s / x
        v = (prev - c) / x
        samples[0][i, 0] = prev * norm[0]
        samples[1][i, 0] = v * norm[1]
        for k in range(2, 2102):
            prev, v = v, (2 * k - 1) * v / x - prev
            samples[k % 2][i, k // 2] = v * norm[k]
        for j in range(i + 1):
            left, right = arb(t - points[j]), arb(t + points[j])
            u = a if i == j else (a * left).sin() / left
            w = (a * right).sin() / right
            gram[0][i, j] = gram[0][j, i] = (u + w) / pi
            gram[1][i, j] = gram[1][j, i] = (u - w) / pi
    return samples, gram


def columns(m, lo, hi):
    return arb_mat(12, hi - lo, [m[i, j] for i in range(12) for j in range(lo, hi)])


def dyadic(x):
    m, e = x.man_exp()
    return [str(m), int(e)]


def cholesky(m):
    n = m.nrows()
    L = arb_mat(n, n)
    for i in range(n):
        for j in range(i + 1):
            value = m[i, j] - sum((L[i, k] * L[j, k] for k in range(j)), arb(0))
            if i == j:
                need(value > 0, "nonpositive Cholesky pivot")
                L[i, j] = value.sqrt()
            else:
                L[i, j] = value / L[j, j]
    return L


def pivot(m):
    L = cholesky(m)
    return dyadic(min(L[i, i].lower() for i in range(12)))


def point(x):
    return arb((int(x[0]), x[1]))


def positive_or_negative(M):
    # A failed interval test cannot certify a negative direction. A strictly
    # negative pivot after positive pivots gives a shorted negative square.
    m = arb_mat(M)
    for k in range(m.nrows()):
        d = m[k, k]
        if d < 0:
            return False
        need(d > 0, "undecidable sign in the metric pencil")
        for i in range(k + 1, m.nrows()):
            for j in range(k + 1, i + 1):
                m[i, j] -= m[i, k] * m[j, k] / d
    return True


def bracket(B, A, bits=56):
    """Tight bounds for min <x,Bx>/<x,Ax> with A positive definite."""
    lo, hi = 0, 1 << bits
    need(
        positive_or_negative(A)
        and positive_or_negative(B)
        and not positive_or_negative(B - A),
        "pencil bracket",
    )
    while hi - lo > 1:
        k = (lo + hi) // 2
        if positive_or_negative(B - arb((k, -bits)) * A):
            lo = k
        else:
            hi = k
    return [[str(lo), -bits], [str(hi), -bits]]


def leakage(A, eye):
    """Squared operator norm of the old projector restricted to Q_N."""
    lo, hi = map(point, bracket(eye - A, eye, bits=128))
    need(0 < lo < hi < 1, "strict projection angle")
    return [dyadic(1 - hi), dyadic(1 - lo)]


def pole(p, a, cut, projections, errors, factor):
    """Bounds for the physical pole outside E_cut plus all 12 moments."""
    col = columns(projections, cut, cut + 1)
    for i in range(12):
        col[i, 0] += arb(0, errors[i].upper())
    coeff = factor.solve(col)
    norm2 = sum((x * x for x in coeff.entries()), arb(0))
    need(0 < norm2 < arb(1) / 2, "moment projection of the first omitted mode")
    n = 2 * cut + p
    t = a / 2
    # Rodrigues, with the even weight integrated exactly at t=0.
    leading = (
        (2 * a * (2 * n + 1)).sqrt()
        * t**n
        * (2**n * factorial(n))
        / factorial(2 * n + 1)
    )
    ratio = ((2 * n + 5) / arb(2 * n + 1)).sqrt() * t**2 / ((2 * n + 3) * (2 * n + 5))
    need(0 < ratio < arb((1, -20)), "pole ratio")
    tail = leading * t.cosh() / (1 - ratio**2).sqrt()
    low = leading * (1 - norm2).sqrt() - ratio * tail
    debit = 4 * (2 * a.sinh()).sqrt() * tail
    need(0 < low < tail and debit < arb((1, -12000)), "nonlocal pole")
    return dict(
        cut=cut,
        first_degree=n,
        projection2_upper=dyadic(norm2.upper()),
        residual=[dyadic(low.lower()), dyadic(tail.upper())],
        operator_error_upper=dyadic(debit.upper()),
        sign=(-1) ** p,
    )


def physical(p, a, source):
    r = source["M192R1"]
    need(
        source["parity"] == p
        and source["target_certified"] is True
        and r["tail_start"] == 193
        and a.overlaps(arb(fmpq(r["head"]["width"]))),
        "physical scope",
    )
    d = r["cases"][1]["diagnosis"]
    shift = d["physical_floor"]["dyadic"]
    need(
        d["status"] == "positive" and shift == ["1", -(376, 364)[p]],
        "positive physical floor",
    )
    reserve = point(r["accounting"]["reserve"]["dyadic"])
    need(reserve == arb((1, -30)) and reserve > point(shift), "tail reserve")
    common = (2 * arb.pi()).log() + arb(fmpq(r["head"]["cap"]["cap"]))
    common += sum(
        (point(r["accounting"][key]["dyadic"]) for key in ("tail_loss", "tail_pole")),
        arb(0),
    )
    tail = []
    for j in (1000, 1050):
        n = 2 * j + p
        b = 4 * a * a / ((2 * n - 1) * (2 * n + 3))
        bound = -b.log() / 2 - common
        need(bound > arb(fmpq(625 if j == 1000 else 674, 1000)), "physical tail")
        tail.append(dict(first=j, floor=dyadic(bound.lower())))
    b = 5 - arb(fmpq(r["head"]["cap"]["cap"]))
    loss = 5 + arb.pi().log() - (arb(1) / 4).digamma() + 4 * p * a.sinh()
    need(b > arb(fmpq(31, 100)) and 0 < loss < 21, "S32 channels")
    gap = (point(shift) / (21 + point(shift))).lower()
    need(gap > point(shift) / 22, "Birman-Schwinger gap")
    return dict(
        physical_S32=dict(
            B_floor=dyadic(b.lower()),
            U_squared_upper=dyadic(loss.upper()),
            birman_schwinger_gap=dyadic(gap),
        ),
        physical_E1050_floor=shift,
        physical_schur_1050_floor=shift,
        tail=tail,
        physical_schur_193_to_1049_floor=dyadic(reserve),
        enriched_schur_400_floor=dyadic((reserve * arb(fmpq(41, 50))).lower()),
        enriched_schur_450_floor=dyadic((reserve * arb(fmpq(79, 100))).lower()),
        enriched_last_50_floor=dyadic((reserve * arb(fmpq(24, 25))).lower()),
    )


def hash_coordinates(transpose):
    """A portable outward rounding of the 450 by 12 table, row-major."""
    need((transpose.nrows(), transpose.ncols()) == (12, 450), "coordinate shape")
    fingerprint = sha256()
    for j in range(450):
        for i in range(12):
            value = transpose[i, j] * arb((1, 320))
            left = int(value.lower().floor().unique_fmpz())
            right = int(value.upper().ceil().unique_fmpz())
            need(0 < right - left <= 2, "outward coordinate width")
            fingerprint.update(f"{left},{right}\n".encode("ascii"))
    return fingerprint.hexdigest()


def compare_j3600(transpose, p, j3600):
    if j3600 is None:
        return None
    need(
        j3600["schema"] == "NUMERIA.V186S15.J3600.1"
        and (j3600["N"], j3600["dimension"], j3600["rank"]) == (3600, 3000, 12)
        and j3600["gram_sha256"]
        == "04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a"
        and j3600["source_nodes_sha256"]
        == "1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a"
        and len(j3600["J"]) == 2
        and len(j3600["J"][p]) == 3000,
        "J3600 context",
    )
    count = 0
    for j, row in enumerate(j3600["J"][p][:450]):
        need(len(row) == 12, "J3600 columns")
        for i, pair in enumerate(row):
            lo, hi = map(point, pair)
            x = transpose[i, j]
            need(lo <= hi and lo <= x.upper() and x.lower() <= hi, "J3600 entry")
            count += 1
    need(count == 5400, "J3600 extent")
    return count


def embedding(p, a, cut, approx, projections, norms, errors, L, J, metric, eye):
    """Recompute the raw Q_cut Gram before transporting U600 into E_cut + U_cut."""
    P = columns(projections, 0, cut)
    raw = approx - P * P.transpose()
    for i in range(12):
        for j in range(12):
            debit = errors[i] * norms[j] + errors[j] * norms[i] + errors[i] * errors[j]
            raw[i, j] += arb(0, debit.upper())
    factor = cholesky(raw)
    transported = L * cholesky(metric)
    need(
        all(
            x.overlaps(y)
            for x, y in zip(factor.entries(), transported.entries(), strict=True)
        ),
        "two factorizations of the projected moment Gram",
    )
    inverse = factor.solve(eye)
    floor = (1 / sum((x.abs_upper() ** 2 for x in inverse.entries()), arb(0))).lower()
    need(floor > 0, "projected moment floor")
    block = L.solve(factor)
    check = J * J.transpose() + block * block.transpose() - eye
    err = max(x.abs_upper() for x in check.entries())
    need(
        all(x.contains(0) for x in check.entries()) and err < arb((1, -380)),
        "isometric embedding of the twelve columns",
    )
    return dict(
        cut=cut,
        projection_leakage_squared=leakage(metric, eye),
        pole=pole(p, a, cut, projections, errors, factor),
        gram_floor=dyadic(floor),
        factor_overlaps=144,
        isometry_entries=144,
        max_defect_upper=dyadic(err),
    )


def sector(p, a, sample, raw, coeff, errors, gram, prior, historic, j3600):
    projections = coeff * sample
    approx = coeff * raw * coeff.transpose()
    base = columns(projections, 0, 600)
    residual = approx - base * base.transpose()
    norms = [approx[i, i].sqrt().upper() for i in range(12)]
    enlarged = columns(projections, 600, 1050)
    old = gram["parities"][p]["projected"][0]
    need(
        gram["parities"][p]["parity"] == p
        and old["removed_legendre_modes"] == 600
        and historic[p]["parity"] == p
        and historic[p]["S42_contained_entries"] == 4800,
        "Gram cut",
    )
    for i in range(12):
        for j in range(12):
            err = errors[i] * norms[j] + errors[j] * norms[i] + errors[i] * errors[j]
            residual[i, j] += arb(0, err.upper())
            lo, hi = map(point, old["gram_intervals"][i][j])
            x = residual[i, j]
            need(lo <= hi and lo <= x.upper() and x.lower() <= hi, "V97 Gram")
        for j in range(450):
            enlarged[i, j] += arb(0, errors[i].upper())
    L = cholesky(residual)
    J = L.solve(enlarged)
    need(
        all(x.rad() < arb((1, -400)) for x in J.entries()),
        "precision of physical coordinates",
    )
    need(
        prior[p]["parity"] == p
        and len(prior[p]["J_intervals_lattice"]) == 50
        and all(len(row) == 12 for row in prior[p]["J_intervals_lattice"]),
        "archived geometry",
    )
    for j, row in enumerate(prior[p]["J_intervals_lattice"]):
        for i, (l, h) in enumerate(row):
            lo, hi = arb((int(l), -768)), arb((int(h), -768))
            x = J[i, j]
            need(lo <= hi and lo <= x.upper() and x.lower() <= hi, "V127 geometry")
    eye = arb_mat([[int(i == j) for j in range(12)] for i in range(12)])
    j0 = columns(J, 0, 400)
    plus = columns(J, 400, 450)
    old_metric = eye - j0 * j0.transpose()
    tail = plus * plus.transpose()
    current = old_metric - tail
    g0 = fmpq(82, 100)
    g = fmpq(79, 100)
    theta = fmpq(96, 100)
    tests = dict(
        metric_1000=pivot(old_metric - arb(g0) * eye),
        metric_1050=pivot(current - arb(g) * eye),
        addition=pivot(arb(1 - theta) * old_metric - tail),
        rank=pivot(tail),
    )
    intervals = dict(
        metric_1000=bracket(old_metric, eye),
        metric_1050=bracket(current, eye),
        addition=bracket(current, old_metric),
    )
    for i, name in enumerate(("metric_1000", "metric_1050")):
        archived = historic[p]["metrics"][i]
        left, right = map(point, intervals[name])
        need(
            archived["physical_Legendre_cut"] == 1000 + 50 * i
            and point(archived["lambda_min_lower"])
            <= left
            < right
            <= point(archived["lambda_min_upper"]),
            "independent spectral enclosure versus S43",
        )
    return dict(
        parity=p,
        gram_entries=144,
        overlap_V127=600,
        overlap_J3600=compare_j3600(J, p, j3600),
        coordinates=5400,
        pole_600=pole(p, a, 600, projections, errors, L),
        embeddings=[
            embedding(p, a, cut, approx, projections, norms, errors, L, j, metric, eye)
            for cut, j, metric in ((1000, j0, old_metric), (1050, J, current))
        ],
        J1050_grid_bits=320,
        J1050_sha256=hash_coordinates(J),
        minimum_eigenvalue=intervals,
        gram_1050_floor=str(g),
        gram_1000_floor=str(g0),
        additional_metric_floor=str(theta),
        J_plus_rank=12,
        new_directions_orthogonal_to_enriched_1000=38,
        pivots=tests,
    )


def audit(j3600=None):
    cells, refined, nodes, gram, prior, historic, r1 = read_inputs()
    with ctx.workprec(BITS):
        a, points, coeff, errors = sources(cells, refined, nodes, gram)
        samples, k = kernels(a, points)
        result = [
            sector(p, a, samples[p], k[p], coeff, errors, gram, prior, historic, j3600)
            for p in range(2)
        ]
        for p in (0, 1):
            need(
                r1[p]["M192R1"]["head"]["width"] == nodes["width_exact"],
                "width identity",
            )
            result[p].update(physical(p, a, r1[p]))
    return dict(
        sources=SOURCE,
        v97_sha256=PREPARED,
        s43_receipt_sha256=S43,
        width=nodes["width_exact"],
        bits=BITS,
        sectors=result,
        geometry_S30=dict(
            legendre=1000, moments=12, dimension=1012, far_cut=3600, schur=400
        ),
        physical_E1050_Q1050_certified=True,
        physical_schur_1050_certified=True,
        S30_bridge=False,
        full_1050=False,
        L2_certified=False,
        L3_certified=False,
        RH_certified=False,
    )
