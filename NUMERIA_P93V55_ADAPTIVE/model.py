"""Assemble the common head, merged chord, and explicit spectral columns."""

from fractions import Fraction as F
from math import factorial

from flint import arb, arb_mat

from NUMERIA_P93V40.assembly import T, WIDTH, band_gram, spectral_panel_sum
from NUMERIA_P93V40.edge_schur import OMEGA, edge_constants
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V40.transfer import ball
from NUMERIA_P93V48_DEFICIT.upgrade import NEW, OLD
from NUMERIA_P93V49_DIRECT.direct_budget import GAMMA, check

from .budget import CUT, ORDER, RANKS


def explicit_columns(max_rows, maximum=max(RANKS)):
    raw, err, count = spectral_panel_sum(
        CUT+maximum, order=ORDER, panel_slice=slice(343, None), inherited_modes=CUT,
    )
    check(count == 2, "explicit columns cover the two full GL panels")
    error = arb(0, ball(err).upper())
    return tuple(arb_mat(max_rows, maximum, [r[i, j]+error
                                            for i in range(max_rows) for j in range(maximum)])
                 for r in raw)


def _debits(modes, retained, bands, panels):
    weights = {}

    def interval(left, right, weight):
        weights[left] = weights.get(left, F(0))-weight
        weights[right] = weights.get(right, F(0))+weight

    for band in bands:
        interval(band["left"], band["right"], F(band["schur_gram_coefficient_upper"]))
    for row in panels:
        interval(row["left"], row["right"], F(row["coefficient"])*F(row["constant"]))
    endpoints = sorted((t, w) for t, w in weights.items() if t and w)
    blocks = band_gram(endpoints, modes, inherited_modes=retained)
    remainder = F(0)
    for row in panels:
        coefficient = F(row["coefficient"])*F(row["linear"])
        if not coefficient:
            continue
        left = row["left"]
        index = 64+(left-16)//16
        check(left == 16+16*(index-64) and row["right"] == min(T, left+16), "GL panel alignment")
        parts, error, count = spectral_panel_sum(
            modes, order=ORDER, panel_slice=slice(index, index+1), inherited_modes=retained,
        )
        check(count == 1, "one active GL panel")
        remainder += abs(coefficient)*error
        for p in (0, 1):
            blocks[p] += parts[p]*ball(coefficient)
    return blocks, remainder


def _merge_panels(data, rank):
    coefficient = data["ranks"][str(rank)]["gram_coefficient"]
    return [{**row, "coefficient": coefficient} for row in data["merged_panels"]]


def assemble_head(base, data, *, rank=None, previous=()):
    """Enclose H_r, or the rank-independent head when rank is omitted."""
    modes = base[0].nrows()
    retained = previous[0].nrows() if previous else 0
    gamma, epsilon, _ = edge_constants()
    check(0 <= retained < modes and gamma < ball(GAMMA), "head dimensions and edge cap")
    record = data["outer"]
    panels = data["common_panels"] + (_merge_panels(data, rank) if rank is not None else [])
    debit, remainder = _debits(modes, retained, record["bands"], panels)
    radius = arb(0, ball(remainder).upper())
    scalar = epsilon + ball(F(48, factorial(2*CUT))**2 /
                            (F(record["pole_weight"])*F(record["tail_floor"])))
    edge = ball(F(record["edge_total_coefficient_upper"]))
    upgrade = ball(OLD-NEW)
    endpoints = endpoint_coefficients(modes, width=WIDTH, omega=OMEGA)
    heads = []
    for p, u in enumerate(endpoints):
        head = arb_mat(modes, modes)
        if previous:
            for i in range(retained):
                for j in range(i+1):
                    head[i, j] = head[j, i] = previous[p][i, j]
        for j in range(retained, modes):
            for i in range(j+1):
                term = debit[p][i, j-retained]
                if i >= retained:
                    term = term.intersection(debit[p][j, i-retained])
                value = base[p][i, j]-term-edge*u[i]*u[j]+radius
                if i == j:
                    value -= scalar
                    if i >= 600:
                        value += upgrade
                if not value.is_finite():
                    raise ArithmeticError(f"nonfinite residual head entry ({p}, {i}, {j})")
                head[i, j] = head[j, i] = value
        heads.append(head)
    return tuple(heads), remainder


def merged_chord(modes, data):
    debit, remainder = _debits(modes, 0, (), data["merged_panels"])
    radius = arb(0, ball(remainder).upper())
    for matrix in debit:
        for i in range(modes):
            for j in range(i+1):
                value = matrix[i, j].intersection(matrix[j, i])+radius
                matrix[i, j] = matrix[j, i] = value
    return tuple(debit), remainder


def select_columns(cross, parity, modes, rank):
    return arb_mat(modes, rank, [cross[parity][i, j] for i in range(modes) for j in range(rank)])
