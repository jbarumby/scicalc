# V.54 — low rank residual gate

Base V53, direct N=3150, T=4500, localization 600, c=1.387, GL120 and Arb 512 bits. Let H denote the head after all debits except the explicit rank update w C C^T. The target is H-w C C^T >0. For H>0, the block matrix [[H,C],[C^T,I/w]] gives the equivalent small condition I-w C^T H^-1 C >0.

Propose an exact nonsingular triangular R and prove G=R^T H R >= alpha I>0 by directed Gershgorin. F=R^T C. For any exact dyadic X, E=F-GX and
F^T G^-1 F = X^T F+F^T X-X^T G X+E^T G^-1 E
<= X^T F+F^T X-X^T G X+E^T E/alpha = Q.
Therefore positivity of I-w Q (rank 16) suffices. The midpoint solve is only a proposal. An inconclusive gate or negative sufficient small matrix is not a proof of a negative Weil direction. No claim that the rank-16 head dominates trace-only V53; the explicit columns are charged in full. The residual head still needs a large factorization; the new test avoids a second large factorization after the rank downdate. At 200 the direct full downdate is also checked independently; 400/600 use only the small gate. Retained blocks refer to H, not the downdated matrix. The 16 columns are assembled once for all prefixes with inherited GL120 entrywise remainder.

Local synthetic algebra tests with exact rational matrices: 32 cases passed, 16 positive exact downdates, 7 certified by a deliberately crude trial residual; all safe gates imply actual positivity. This tests algebra only, not Arb or Weil. New Arb tests and progression are run by CI. No new spectral positivity claim until logs confirm it. Full crossing remains open.

Replay: python -m unittest NUMERIA_P93V54_RANK.test_rank_gate; python -O -m NUMERIA_P93V54_RANK.progress --target 600 --rank 16 --out results.
