"""Arb implementation of the V113 residual Schur lower bound.

The production path applies T to blocks associatively as R^*(H(RY)); it
never materializes or refactors T.  Every proof decision is at most 768 bits.
"""
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

BITS = 768
ARTIFACT_SHA256 = "b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed"
SOURCE_JOINT_SHA256 = "79305a3f26ce86e22ea7debce0942b078908d32819b4b0d6a875dd914bdc9ec4"
SOURCE_ORDINARY_SHA256 = "da0a3cb31df83652f385f457b1d1b87dab83211b2bd1ec206da152b01f011de5"
SOURCE_PREPARED_SHA256 = "1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82"
_AUTHENTICATED_HEAD_TOKEN = object()


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def _dyadic(pair) -> arb:
    _require(len(pair) == 2, "invalid dyadic pair")
    return arb((int(pair[0]), int(pair[1])))


def _interval(bounds) -> arb:
    _require(len(bounds) == 2, "invalid interval endpoints")
    lo, hi = (_dyadic(x) for x in bounds)
    _require(lo <= hi, "reversed interval endpoints")
    return arb(((lo + hi) / 2).mid(), ((hi - lo) / 2).upper())


def _symmetric(matrix: arb_mat) -> arb_mat:
    _require(matrix.nrows() == matrix.ncols(), "matrix must be square")
    n = matrix.nrows()
    out = arb_mat(n, n)
    for i in range(n):
        out[i, i] = matrix[i, i]
        for j in range(i):
            value = matrix[i, j].intersection(matrix[j, i])
            _require(value.is_finite(), f"matrix symmetry is not enclosed at ({i},{j})")
            out[i, j] = out[j, i] = value
    return out


def _row_floor(matrix: arb_mat) -> arb:
    """Rigorous Gershgorin lower bound for a symmetric Arb interval matrix."""
    a = _symmetric(matrix)
    rows = []
    for i in range(a.nrows()):
        lower = a[i, i].lower()
        for j in range(a.ncols()):
            if i != j:
                lower -= abs(a[i, j]).upper()
        rows.append(lower.lower())
    return min(rows)


def _decode_upper(pairs, n: int) -> arb_mat:
    _require(len(pairs) == n * (n + 1) // 2, "compact R has wrong length")
    values = []
    k = 0
    for i in range(n):
        for j in range(n):
            if i <= j:
                x = _dyadic(pairs[k])
                _require(x.is_exact(), "R entry is not an exact dyadic")
                values.append(x)
                k += 1
            else:
                values.append(arb(0))
    return arb_mat(n, n, values)


def _decode_intervals(bounds, rows: int, cols: int) -> arb_mat:
    _require(len(bounds) == rows and all(len(row) == cols for row in bounds),
             "interval matrix has wrong shape")
    return arb_mat(rows, cols, [_interval(x) for row in bounds for x in row])


def load_v112_baseline(path: str | Path, expected_sha256: str = ARTIFACT_SHA256):
    """Authenticate the reusable R and its archived Arb positivity floor.

    V112 stores R and the certified lower floors, not the dense matrix T.
    The source head is authenticated separately; applications use
    R^*(H(RY)) so no cubic reconstruction of T is performed.
    """
    path = Path(path)
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    _require(digest == expected_sha256, "V112 artifact SHA-256 mismatch")
    data = json.loads(gzip.decompress(raw))
    _require(data.get("schema") == "NUMERIA.P93V112.V108_REUSABLE_CONGRUENCE.1",
             "unexpected V112 artifact schema")
    _require(data.get("precision_bits") == BITS, "V112 precision is not 768 bits")
    _require(data.get("source_joint_sha256") == SOURCE_JOINT_SHA256
             and data.get("source_ordinary_sha256") == SOURCE_ORDINARY_SHA256
             and data.get("source_prepared_sha256") == SOURCE_PREPARED_SHA256,
             "V112 source lineage mismatch")
    _require(data.get("quadrature_recomputed") is False
             and data.get("GL_debit_reapplied") is False,
             "V112 artifact claims a repeated quadrature or GL debit")
    _require(len(data.get("parities", [])) == 2, "both parity records are required")

    output = {}
    with ctx.workprec(BITS):
        for row in data["parities"]:
            p, n = row["parity"], row["dimension"]
            _require(p in (0, 1) and n == 612 and row["precision_bits"] == BITS,
                     "unexpected baseline parity/dimension/precision")
            _require(row.get("factor_reused_from_v108") is False
                     and row.get("factor_generated_once_for_future_low_rank_updates") is True,
                     "unexpected factor generation metadata")
            R = _decode_upper(row["R_upper_triangular_exact_dyadic"], n)
            gamma_pair = row["baseline_transformed_gershgorin_floor_lower_dyadic"]
            gamma = _dyadic(gamma_pair)
            _require(gamma.is_exact() and gamma > 0,
                     f"archived transformed floor is not positive in parity {p}")
            delta = gamma / 2
            _require(delta.is_exact() and delta > 0, "positive dyadic delta unavailable")
            output[p] = {
                "R": R,
                "parity": p,
                "saved_gamma": gamma,
                "delta": delta,
                "saved_gamma_dyadic": gamma_pair,
                "delta_dyadic": [gamma_pair[0], int(gamma_pair[1]) - 1],
                "dimension": n,
                "artifact_sha256": digest,
                "source_joint_sha256": data["source_joint_sha256"],
                "source_ordinary_sha256": data["source_ordinary_sha256"],
                "source_prepared_sha256": data["source_prepared_sha256"],
                "source_run": data["source_run"],
                "source_commit": data["source_commit"],
            }
    _require(set(output) == {0, 1}, "missing parity")
    return output


def load_v97_heads(path: str | Path):
    """Load both archived V97 heads from one authenticated source read."""
    path = Path(path)
    raw = path.read_bytes()
    _require(hashlib.sha256(raw).hexdigest() == SOURCE_JOINT_SHA256,
             "V97 joint source SHA-256 mismatch")
    data = json.loads(gzip.decompress(raw))
    _require(data.get("schema") == "NUMERIA.P93V97.PILOT600.1"
             and data.get("bits") == BITS and data.get("pilot600_certified") is True
             and data.get("prepared_sha256") == SOURCE_PREPARED_SHA256
             and data.get("ordinary_sha256") == SOURCE_ORDINARY_SHA256,
             "V97 head lineage/status mismatch")
    output = {}
    for parity in (0, 1):
        row = next((x for x in data["parities"] if x.get("parity") == parity), None)
        _require(row is not None, f"V97 parity {parity} missing")
        H = _decode_intervals(row["head_lower_intervals"], 612, 612)
        output[parity] = {"H": H, "parity": parity,
                          "joint_sha256": SOURCE_JOINT_SHA256,
                          "prepared_sha256": SOURCE_PREPARED_SHA256,
                          "ordinary_sha256": SOURCE_ORDINARY_SHA256,
                          "_auth_token": _AUTHENTICATED_HEAD_TOKEN}
    return output


def transform_coupling(R: arb_mat, B: arb_mat) -> arb_mat:
    """Return C=R*B using the cached exact triangular congruence factor."""
    _require(R.nrows() == R.ncols() == B.nrows(), "R/B dimension mismatch")
    _require(all(R[i, j].is_exact() and (i > j and R[i, j].is_zero() or i <= j)
                 for i in range(R.nrows()) for j in range(R.ncols())),
             "R must be exact and upper triangular")
    return R.transpose() * B


def apply_transformed_head(R: arb_mat, H: arb_mat, Y: arb_mat) -> arb_mat:
    """Compute TY=R*(H(RY)) associatively, without forming T=R*HR."""
    n = R.nrows()
    _require(R.ncols() == n and H.nrows() == H.ncols() == n
             and Y.nrows() == n, "incompatible R/H/Y dimensions")
    _require(all(x.is_finite() for m in (R, H, Y) for x in m.entries()),
             "non-finite Arb input")
    with ctx.workprec(BITS):
        return R.transpose() * (H * (R * Y))


def certify_residual_from_products(TY: arb_mat, C: arb_mat, D: arb_mat,
                                   Y: arb_mat, delta: arb):
    """Certify the V113 lower residual once T>=delta I is authenticated.

    For E=C-TY and T >= delta I,
      S = D-C* T^-1 C >= D-C*Y-Y*C+Y*TY-E*E/delta.
    T's floor must come from the authenticated V112 baseline object returned
    by load_v112_baseline; if H changes, that certificate is not reusable.
    """
    n, k = TY.nrows(), C.ncols()
    _require(C.nrows() == n and Y.nrows() == n and Y.ncols() == k
             and D.nrows() == D.ncols() == k,
             "incompatible V113 block dimensions")
    _require(all(x.is_finite() for m in (TY, C, D, Y) for x in m.entries()),
             "non-finite Arb input")
    _require(all(x.is_exact() for x in Y.entries()),
             "Y must be a fixed exact dyadic proposal")
    _require(delta.is_exact() and delta > 0,
             "delta must be a positive exact dyadic")
    with ctx.workprec(BITS):
        E = C - TY
        residual = _symmetric(D - C.transpose() * Y - Y.transpose() * C
                              + Y.transpose() * TY
                              - (E.transpose() * E) / delta)
        residual_floor = _row_floor(residual)
        status = "certified" if residual_floor > 0 else "inconclusive_residual"
        return {"status": status, "E": E, "residual": residual,
                "residual_floor": residual_floor,
                "dimension": k, "precision_bits": BITS}


def certify_incremental(baseline, head_record, B: arb_mat, D: arb_mat,
                        Y: arb_mat):
    """Run V113 on real interval blocks after authenticating the old head.

    B and D must be the new-mode Arb enclosures with all debits applied once.
    This API intentionally cannot run from midpoint or unbound baseline data.
    """
    _require(baseline["source_joint_sha256"] == SOURCE_JOINT_SHA256
             and head_record.get("_auth_token") is _AUTHENTICATED_HEAD_TOKEN
             and head_record.get("joint_sha256") == SOURCE_JOINT_SHA256
             and head_record.get("prepared_sha256") == SOURCE_PREPARED_SHA256
             and head_record.get("ordinary_sha256") == SOURCE_ORDINARY_SHA256
             and head_record.get("parity") == baseline["parity"],
             "incremental head source is not the authenticated V97 baseline")
    H = head_record["H"]
    _require(H.nrows() == H.ncols() == baseline["dimension"],
             "old head shape mismatch")
    _require(D.nrows() == D.ncols() == B.ncols(), "new block shape mismatch")
    with ctx.workprec(BITS):
        R = baseline["R"]
        C = transform_coupling(R, B)
        TY = apply_transformed_head(R, H, Y)
        return certify_residual_from_products(TY, C, D, Y, baseline["delta"])
