# V186-R — metric bound and corrected transfer
Independent continuation from V186-P (1ae2d92117035e3359a6f44c0285f1fb2c095d6e). The original V186-Q patch 360ce6e was unavailable; this is not its application. All global gates remain false.

For D=M_cert-M_rec the sufficient signed condition is D <= epsilon I, NOT D >= -epsilon I. If M_cert >= h G_old, G_old >= alpha G_new, and G_new >= g I with h, alpha, g > 0, then M_rec >= (alpha h-epsilon/g) G_new, in common coordinates. Domination alone preserves the old floor, not a strict improvement. A norm upper bound on R does not imply a lower bound on R*R.

For nonsingular upper triangular R, solve Rx=y with ||y||_infty <= 1. Back substitution gives |x_i| <= b_i, where b_i=(1+sum_{j>i}|R_ij| b_j)/|R_ii|, rounded upward. The same forward recurrence on R^T gives c_i. Thus ||R^-1||_infty <= max b=B and ||R^-1||_1 <= max c=C. Since ||R^-1||_2^2 <= BC, R*R >= (BC)^-1 I. The verifier uses exact fractions and upward rounding to the 2^-256 lattice; no inverse matrix is formed. For diag(R*R,G), use min(1/(BC), certified lower bound of G). A stronger alternative is to verify D <= delta G_new directly after exact coordinate transport, avoiding the scalar g loss.

Run:
    python NUMERIA_P93V186R/verify_metric.py --selftest
    python -O NUMERIA_P93V186R/verify_metric.py --selftest
    python NUMERIA_P93V186R/verify_metric.py /path/to/v108-reusable-congruence.json.gz

Seven synthetic checks passed locally in both modes; production input has not been received. The pinned V108 artifact is 41993306 bytes and SHA256 b41e9bb20100581d139b8205abb033bb32545bc7cd29e5ac6df976aee6ff10ed. Schema/shape checked. The original factor must still be bound to the full V182 and omission assembly. See NUMERIA_P93V183/external.json and NUMERIA_P93V186F/omission-sum.json for pins. No L2/L3 certification or head release is claimed.
