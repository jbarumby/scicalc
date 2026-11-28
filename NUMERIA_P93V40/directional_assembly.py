"""Assemble new columns of the localized minorant with directed Arb."""

from concurrent.futures import ProcessPoolExecutor
import json

from flint import arb, arb_mat, ctx

from .assembly import (
    ARCHIVE, LOCALIZATION, WIDTH, _ball, band_gram, deficit_endpoints,
    spectral_panel_sum,
)


def _encode(matrix):
    entries = [(tuple(map(int, x.mid().man_exp())), tuple(map(int, x.rad().man_exp())))
               for x in matrix.entries()]
    return matrix.nrows(), matrix.ncols(), entries


def _decode(data):
    n, m, entries = data
    return arb_mat(n, m, [arb(mid, radius) for mid, radius in entries])


def _spectral_slice(modes, inherited_modes, bits, start, stop, order):
    with ctx.workprec(bits):
        values, remainder, count = spectral_panel_sum(
            modes, order=order, panel_slice=slice(start, stop),
            inherited_modes=inherited_modes,
        )
        return tuple(_encode(matrix) for matrix in values), remainder, count


def _deficit_matrix(modes, bits, inherited_modes):
    with ctx.workprec(bits):
        endpoints, stats = deficit_endpoints(ARCHIVE)
        penalty = band_gram(endpoints, modes, inherited_modes=inherited_modes)
        return tuple(_encode(matrix) for matrix in penalty), stats


def assemble_directional_base(modes, bits, inherited=(), *, order=120):
    """Return the two localized polynomial heads, reusing a verified prefix."""
    if modes < 1 or bits < 384 or order < 100:
        raise ValueError("invalid matrix dimensions or precision")
    inherited_modes = inherited[0].nrows() if inherited else 0
    if inherited and (len(inherited) != 2 or not 0 < inherited_modes < modes
                      or any(m.nrows() != inherited_modes or m.ncols() != inherited_modes
                             for m in inherited)):
        raise ValueError("incompatible inherited parity blocks")

    localized_modes = min(modes, LOCALIZATION)
    new_deficit_columns = inherited_modes < localized_modes
    panel_cut = 120 if new_deficit_columns else 172
    with ProcessPoolExecutor(max_workers=2) as pool:
        first = pool.submit(_spectral_slice, modes, inherited_modes, bits, 0, panel_cut, order)
        second = pool.submit(_spectral_slice, modes, inherited_modes, bits, panel_cut, None, order)
        deficit = (pool.submit(_deficit_matrix, localized_modes, bits, inherited_modes)
                   if new_deficit_columns else None)
        left, left_error, left_count = first.result()
        right, right_error, right_count = second.result()
        if deficit is not None:
            penalty, stats = deficit.result()
        else:
            penalty, stats = (None, None), {"deficit_block_reused": True}

    with ctx.workprec(bits):
        remainder = left_error + right_error
        error = arb(0, _ball(remainder).upper())
        a = _ball(WIDTH)
        c = (_ball(json.loads((ARCHIVE / "hybrid39.json").read_text())["c"])
             if modes > LOCALIZATION else None)
        pole_argument = a / 2
        pole_scale = (arb.pi() / (2 * pole_argument)).sqrt()
        heads = []
        for parity, (low_left, low_right, penalty_data) in enumerate(zip(left, right, penalty, strict=True)):
            low = _decode(low_left) + _decode(low_right)
            b = _decode(penalty_data) if penalty_data is not None else None
            head = arb_mat(modes, modes)
            poles = [pole_scale * (2 * a * (2 * n + 1)).sqrt()
                     * pole_argument.bessel_i(arb(2 * n + 1) / 2)
                     for n in range(parity, 2 * modes, 2)]
            for j in range(inherited_modes, modes):
                for i in range(j + 1):
                    value = low[i, j-inherited_modes]
                    if i >= inherited_modes:
                        value = value.intersection(low[j, i-inherited_modes])
                    debit = b[i, j-inherited_modes] if j < localized_modes else arb(0)
                    value += 2 * (-1)**parity * poles[i] * poles[j] + error - debit
                    if i == j:
                        value += 2
                        if j >= LOCALIZATION:
                            value -= c
                    if not value.is_finite():
                        raise ArithmeticError(f"nonfinite base entry at ({parity}, {i}, {j})")
                    head[i, j] = head[j, i] = value
            # Give live and checkpointed assemblies the same outward
            # radius conversion. Keep the reused entries verbatim.
            head = _decode(_encode(head))
            if inherited:
                previous = inherited[parity]
                for i in range(inherited_modes):
                    for j in range(i + 1):
                        head[i, j] = head[j, i] = previous[i, j]
            heads.append(head)
    return tuple(heads), {
        "quadrature_order": order, "quadrature_panels": left_count + right_count,
        "quadrature_entry_error_exact": str(remainder),
        "inherited_modes": inherited_modes, **stats,
    }
