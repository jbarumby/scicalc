# NUMERIA P93–V141 — Extended localized omission

Conditional evidence only. Verified 60/60 V139 and 55/55 V140 manifest entries. Executed authenticated V140 localized_batch.py on panels 104–109: 36 groups of 24 nodes, 864 GL nodes, both parities, 768 fractional bits. All nodes checked; no extrapolation of sampled norms. Repeated panel108 group60 under python -O with identical JSON. Exact rational replay of all six panels and coverage identical under normal/-O; 12 tests passed each mode.

For fixed old H, the preconditioned cross and diagonal debit is bounded by sum_i |w_i(s_i-beta_j)| (||R^T a_i|| ||v_i|| + ||v_i||^2). Signed cancellation in R^T a_i occurs before norm bounding. Integer lattice caps a,z,c give cross and diagonal upper bounds sum c*a*z/S^3 and sum c*z*z/S^3, S=2^768. Original full historical GL error unchanged; only discrete GL regular/directional contributions to new B,D may be omitted.

Panel | interval | even joint bound (approx) | odd joint bound (approx)
---|---|---|---
104 | 640–656 | 9.930904795e-31 | 5.576485132e-31
105 | 656–672 | 9.307852345e-25 | 5.474965417e-25
106 | 672–688 | 5.959570103e-19 | 3.686540416e-19
107 | 688–704 | 8.459340913e-14 | 5.519055302e-14
108 | 704–720 | 3.470911076e-9 | 2.407456070e-9
109 | 720–736 | 1.761357083e-5 | 1.304808073e-5

Conservative policy accepts panels 104–108 only, preserving previous debit <2e-29+1e-37 exactly once. Total joint omission upper bounds approximately 3.470995670266564e-9 even, 2.407511261296954e-9 odd, both strictly <1e-8 by exact rational comparisons. Reserve 1e-8 and separate applicable beta debit 1e-214 against V132 conditional slack 1/16384; remaining conditional budget >0.000061 before all other errors. Optional inclusion of 109 would give combined bounds <2e-5 and leave >4.1e-5 slack, but is NOT adopted. No assertion that remaining errors fit. No assembled matrix removed or changed.

Coverage: 95 analytic omissions, six localized omissions (103–108), ten assembled panels, 238 pending (34272 nodes). Panel109 evaluated but not omitted or assembled. Exact disjoint coverage checked. Prior V140 sum SHA256 bdb1445f786564d5de835b042184c037969b2d9c91632fb1cecaf1dadb31b8c0 unchanged. Next pending panel109, prefer direct preconditioned cross assembly to avoid post hoc inflation by R. No new CI, no full integrand replay, no final edge/pole/reserve/scalar or Schur gate, no main changes. head650_release=false; candidate_quadrature_replayed=false; crossing_certified=false; RH_certified=false.

Local package NUMERIA_P93V141_OMISSAO_LOCALIZADA.zip SHA256 daaf0d5df9ef7508a24f5fa5932545b4056cd9b0d2ea31c451eaa5aa7687e5b2, 83 members, 82 manifest entries, integrity checked. Key hashes: verify.py 0ed7374e7975ffbbdc07c18678b600216977b48281daabae001b9580b8212017; final/result.json 57fe173b62d1ffc2e3662da9b191510d00690f34e094cbae5c168d402a92e140; final/ledger.json fa28420d7c082116f829569b8a31607125a9d8fb63a0c984543a131b9ac8fff9; group-manifest.json 6b350de7e6c3a5c9b05c0c9089e22e46a2d1d1e300337729652cdb2e76872d1c. Full ZIP, code and group outputs remain local; historical V123–V140 inputs needed. Group hashes bind local output bytes, not independent integrand correctness. No background work.
