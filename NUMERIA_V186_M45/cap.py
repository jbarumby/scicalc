from fractions import Fraction as F
from AUDIT_REPLAY_FULL.hybrid_tail import threshold_data, shared_threshold_rows
from NUMERIA_V186S32.spatial_tail import COEFFICIENT_SCALE as S, WEIGHT_SCALE as SCALE
from hashlib import sha256
from certify import need


def improve(width, w0, cells=32768, rounds=32):
    need(cells >= len(w0) and cells % len(w0) == 0, "cells")
    w = [x for x in w0 for _ in range(cells // len(w0))]
    records = threshold_data(width, cells)
    for i in range(rounds):
        values = [a + S * b for a, b in zip(shared_threshold_rows(w, records), w, strict=True)]
        norm = max(values)
        w = [(x * SCALE + norm // 2) // norm for x in values]
    need(min(w) > 0, "weights")
    rows = shared_threshold_rows(w, records)
    cap = max(F(x, S * y) for x, y in zip(rows, w, strict=True))
    return cap, dict(
        cells=cells,
        iterations=rounds,
        coefficient_scale=S,
        weights_sha256=sha256(" ".join(map(str, w)).encode()).hexdigest(),
        minimum_weight=min(w),
        cap=str(cap),
    )
