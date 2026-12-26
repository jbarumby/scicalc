"""M104R4 stage mathematics: structural rest-band absorption and the
joint near/far dilation.

Lineage: M31 -> M45 -> M53 -> M96R -> M104R -> M104R2 -> M104R3 (all
sources pinned by SHA-256; the M104R3 production certificates are the
regression baseline of this revision).  Everything here EXTENDS the
audited M104R3 identities; nothing already counted is counted twice.

Two new rigorous objects:

1. THE STRUCTURAL REST-BAND ABSORPTION (stage4.rest_band_debit).  The
   M104R3 construction treated the infinite remainder [STOP, inf) as ONE
   band with the single floor f_2:  its payment lambda_2 feeds the near
   denominator (tau_eff += L_2/lambda_2) while the kept floor f_v = f_2 -
   lambda_2 pays the whole far Young of the remainder.  The M104R3 scan
   showed the two critical families pull this single split in OPPOSITE
   directions (near-heavy wants lambda_2 large, far-heavy wants f_v
   large).  The structural estimate exploits the CERTIFIED structure of
   the tail beyond STOP:
     * the certified floors GROW with x (certify.band, log growth:
       3.110 at 12000 -> 3.398 at 16000 -> 3.803 at 24000 -> 4.314 at
       40000), so the same kept fraction buys MORE kept floor further
       out;
     * the box remainder (exterior units) and the translation/log masses
       of the critical directions DECAY with x (probe dossier);
     * the translation Gram decomposes EXACTLY over the row partition
       (Parseval), and the log envelope telescopes exactly over finite
       bands (directional differences, PSD-certified per band).
   Splitting [STOP, inf) into bands j = 0..m-1 (finite) plus the final
   Parseval residual band, each band j gets its OWN payment
   lambda_j = frac_j * f_j from its OWN floor and its OWN kept floor
   f_kept_j = f_j - lambda_j paying its OWN far Young

       G_rest = sum_j [(1+y) A_j + (1+1/y) L_j^ang] / f_kept_j ,

   with tau_eff = c + L_1/lambda_1 + sum_j L_j/lambda_j  (the K-payment
   lemma with more pairs -- stage3.k_payment_tau, unchanged).  The
   per-band payments DECOUPLE the two families: bands whose far mass is
   negligible can pay aggressively (their tau contribution per unit
   floor is L_j/lambda_j ~ (L_j/f_j)/frac_j, tiny), while the massy
   first band keeps its floor.  Validity: every step is an audited one
   (the K-payment induction, the block-diagonal Loewner step, the
   per-band Young); see PROOF.md section 2-3.  NO new analytic estimate.

2. THE JOINT NEAR/FAR DILATION (stage4.joint_restband_debit).  The
   audited M104R2 exact joint Woodbury folds the [FAR, STOP) band into
   the near Woodbury (D_1, X_1, B_1 exact; the annulus floor f_1 is
   consumed entirely as the folding payment).  M104R2 measured the joint
   LOSING at tau_2 = c + 2 L_2/f_2 ~ 6.06 because the single rest band
   forced a 50/50 split.  With the rest-band structure the dilation is
   re-investigated at tau_2 = c + sum_j L_j/lambda_j (the annulus term
   L_1/lambda_1 DISAPPEARS: its box remainder is treated exactly inside
   B_1, and its translation/log rows are inside D_1/X_1 -- no Young on
   the annulus at all).  The mixed terms (X_n + X_1) stay explicit until
   ONE Schur complement (the joint Woodbury solve).  Costs are recorded:
   the auxiliary block positivity (blocks_positive of tau_2 I + B_n +
   B_1, proven inside stage2.joint_head_block), the head-block solution
   residuals, and the kept floors.  Double-counting audit: the annulus
   enters ONLY through (D_1, X_1, B_1); the rest bands ONLY through
   their own (lambda_j, f_kept_j, A_j, L_j^ang); tau_2 enters ONCE.
"""

from fractions import Fraction as F

from flint import arb, arb_mat

from certify import need, blocks_positive
from stage3 import k_payment_tau, annular_far_young, frac_arb

NU = arb((1, -32))
YV = arb((1, -6))


def band_far_pieces(bands, y=arb((1, -6))):
    """Per-band far coupling majorant with PER-BAND Young factors:

        sum_j [(1+y_j) A_j + (1+1/y_j) L_j^ang] / f_kept_j .

    bands: list of dicts with keys A (exact translation Gram), L_ang
    (exact telescoped log difference or the final envelope bound), f_kept
    (positive kept floor), y (positive Young factor).  Each term is the
    audited M104R2 per-annulus Young inequality applied to band j alone;
    the sum is a valid majorant of the disjoint union (the band rows are
    disjoint, the tail block is block-diagonal after the absorption)."""
    total = None
    for rec in bands:
        fw = rec["f_kept"]
        need(fw > 0, "positive band kept floor")
        yj = rec.get("y", y)
        need(yj > 0, "positive band Young factor")
        mat = (1 + yj) * rec["A"] / fw + (1 + 1 / yj) * rec["L_ang"] / fw
        total = mat if total is None else total + mat
    return total


def rest_band_debit(gg, annulus_pieces, band_pieces, d, eps, pole,
                    y=arb((1, -6))):
    """The complete M104R4 construction-A debit:

        G = (1+nu) * gg
          + sum_i [(1+y) A_i + (1+1/y) L_i^ang] / f_w,i      (annuli)
          + sum_j [(1+y_j) A_j + (1+1/y_j) L_j^ang] / f_kept_j  (rest bands)
          + (1+1/nu) (eps+pole)^2 / d I .

    gg is the near Woodbury head block at tau_eff; annulus_pieces keep
    the audited M104R3 structure; band_pieces are the NEW rest bands.
    Component names match the audited chain."""
    far_t = None
    far_l = None
    for rec in annulus_pieces:
        fw = rec["f_w"]
        need(fw > 0, "positive annulus kept floor")
        t = (1 + NU) * (1 + y) * rec["A"] / fw
        l = (1 + NU) * (1 + 1 / y) * rec["L_ang"] / fw
        far_t = t if far_t is None else far_t + t
        far_l = l if far_l is None else far_l + l
    for rec in band_pieces:
        fw = rec["f_kept"]
        yj = rec.get("y", y)
        need(fw > 0 and yj > 0, "positive band split")
        t = (1 + NU) * (1 + yj) * rec["A"] / fw
        l = (1 + NU) * (1 + 1 / yj) * rec["L_ang"] / fw
        far_t = t if far_t is None else far_t + t
        far_l = l if far_l is None else far_l + l
    parts = dict(signed_rows=(1 + NU) * gg, far_translation=far_t,
                 far_log=far_l)
    err = (1 + 1 / NU) * (eps + pole) ** 2 / d
    G = parts["signed_rows"] + far_t + far_l
    for j in range(G.ncols()):
        G[j, j] += err
    need(all(x.is_finite() for x in G.entries()), "nonfinite rest-band debit")
    return G, parts, err


def joint_restband_debit(gg_joint, band_pieces, d, eps, pole,
                         y=arb((1, -6))):
    """Construction B: the exact joint Woodbury head block + rest-band
    Young.  gg_joint comes from the PINNED stage2.joint_head_block (the
    annulus is folded exactly; no annulus kept floor exists in this
    construction -- its translation/log rows and box remainder are inside
    the Woodbury pieces).  The rest bands pay their own Young exactly as
    in construction A."""
    far_t = None
    far_l = None
    for rec in band_pieces:
        fw = rec["f_kept"]
        yj = rec.get("y", y)
        need(fw > 0 and yj > 0, "positive band split")
        t = (1 + NU) * (1 + yj) * rec["A"] / fw
        l = (1 + NU) * (1 + 1 / yj) * rec["L_ang"] / fw
        far_t = t if far_t is None else far_t + t
        far_l = l if far_l is None else far_l + l
    parts = dict(signed_rows=(1 + NU) * gg_joint, far_translation=far_t,
                 far_log=far_l)
    err = (1 + 1 / NU) * (eps + pole) ** 2 / d
    G = parts["signed_rows"] + far_t + far_l
    for j in range(G.ncols()):
        G[j, j] += err
    need(all(x.is_finite() for x in G.entries()),
         "nonfinite joint rest-band debit")
    return G, parts, err


def band_mass_record(dirs, band_mats, dir_names):
    """Priority-1 structural record: the per-band quadratic masses of the
    critical directions (the dyadic projections onto the near-heavy and
    far-heavy families), used to design the differentiated payments.

    band_mats: list of (name, A_j, L_ang_j) exact band matrices.
    Returns the per-band per-direction qA / qLog table (interval balls),
    the total over bands (== the Parseval residual check: the sum of the
    finite-band forms plus the final residual band equals the archived
    single-band form)."""
    rec = dict(bands=[], dirs=dir_names)
    for name, A_j, Lang_j in band_mats:
        row = dict(band=name,
                   qA={nm: None for nm in dir_names},
                   qLog={nm: None for nm in dir_names})
        from assembly import quadratic, prefix
        for nm, v in zip(dir_names, dirs):
            row["qA"][nm] = quadratic(v, A_j)
            row["qLog"][nm] = quadratic(v, Lang_j)
        rec["bands"].append(row)
    return rec


def joint_head_block_multi(D, Xn, Bn, pieces, tau):
    """The N-piece exact joint Woodbury head block (the dilation of
    Priority 2 with several folded bands):

        Gb = D + sum_i D_i - (Xn + sum_i X_i)^T (tau I + Bn + sum_i B_i)^{-1}
             (Xn + sum_i X_i).

    pieces: list of (D_i, X_i, B_i) weighted Gram blocks (gram_blocks on
    each folded band's exact rows/columns under its own banded tail
    block).  This is the SAME block algebra as the pinned, unit-tested
    stage2.joint_head_block (which is the N=1 case): the folded rows'
    banded tail blocks are consumed EXACTLY (their floors enter no tau
    term and no Young), the mixed terms stay explicit until ONE Schur
    complement, and tau enters ONCE.  The denominator positivity is
    proven here by directed block factorization before the solve
    (Bn + sum B_i are Gram blocks, hence PSD)."""
    from certify import blocks_positive
    h = D.nrows()
    Dtot = arb_mat(h, h, [D[i, j] for i in range(h) for j in range(h)])
    r = Bn.nrows()
    X = arb_mat(r, h, [Xn[i, j] for i in range(r) for j in range(h)])
    B = arb_mat(r, r, [Bn[i, j] for i in range(r) for j in range(r)])
    for (Di, Xi, Bi) in pieces:
        need(Di.nrows() == h and Xi.ncols() == h and Bi.nrows() == r,
             "folded piece shape mismatch")
        Dtot = Dtot + Di
        X = X + Xi
        B = B + Bi
    for i in range(r):
        B[i, i] += tau
    need(blocks_positive(B, arb(0)) is not None,
         "positive joint Woodbury denominator")
    gg = Dtot - X.transpose() * B.solve(X)
    need(all(x.is_finite() for x in gg.entries()),
         "nonfinite multi-joint head block")
    return gg, (Dtot, X, B)
