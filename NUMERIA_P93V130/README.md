# NUMERIA P93–V130 — Additional audit (conditional evidence, not a release)

## Archived original files
- ../NUMERIA_P93V129/evidence/beta-mpfr-crosscheck.json: SHA256 6b3d0923571b9fd66031ce918b121e1adbf7fa426d139fd3f5fad145f2cf3adf
- v130-rational-results.json: SHA256 91eb607cf8d6f3b7e89369086c4728092f78fff2f744791e354b7fc67ba1a532
- verify_v130_rational.py: SHA256 3b20d1fd11fa9f822b41a6962a88c6d14061d914a24a36135a89e3bffdf5f0f8
All three remote Git blob IDs match the uploaded originals. Both submitted ZIP manifests passed locally (23+8 entries), and the normal and optimized V130 rational replays were byte-identical to the original result. This does not constitute an independent python-flint recovery execution.

Replay: python verify_v130_rational.py --beta-json ../NUMERIA_P93V129/evidence/beta-mpfr-crosscheck.json --output replay.json
Repeat with python -O and compare bytes.

## Historical coefficient checks
Pinned V97 commit f0be347e9bf33ce37e1e094308253d61df189557. The V129 archived joint.py and moment_budget.json have Git blob IDs e21cdc4ac3721cded777ec05b5c90e4266b62700 and a86f2e1e8613f74523c0665dbe8780ff3a0a9e45, matching the actual historical GitHub files. All seven beta fractions give the same positive mu via 441*g_j/(w_j*beta_j); Young weights plus 2/1024 sum to 1. The seven beta fractions lie in both the supplied MPFR intervals and V124 independent dyadic enclosures. Their maximum equals the exact archived maximum V124 and the beta in the local V128 panel332 summary. V128 ZIP manifest 15/15 passed; its full assembly was not rerun here.

## Global beta bridge
The original V130 bridge is for a length-6 panel. For the whole GL schedule with positive weights summing to 4500, unchanged old H, ||a0||,||v|| <=2, and only beta changed by at most delta, ||Delta B|| and ||Delta D|| <=4*4500*delta. Congruence diag(R,I) gives ||Delta H_R|| <=4*4500*delta*(10^57+1), not a mandatory R^2 multiplier on D. Exact rational comparison using the supplied binary endpoints gives <2^-700 (approximately 1.65e-213). This is conditional on identical responses, weights, and all other inputs; it does not certify the full head. Any positive perturbation budget must be subtracted from an already certified floor unless there is independently certified slack.

## Omission through T=432
DLMF 10.14.5 (https://dlmf.nist.gov/10.14.E5) gives the cited large-order Bessel bound, and the original V130 verifier evaluates its conservative rational majorant. For the historical parity space L2([0,a],2dx/pi), the squared norm of the parity tail is at most the full normalized plane-wave tail times 2a/pi <1 (a<1.568, pi>3.136). Thus the normalization is compatible with the proposed bound provided the exact old projection and orthogonalized responses are used. For T=432, the joint omission budget remains <1e-22 using the stated conservative bounds; T=433 fails that particular verifier, not necessarily every possible bound. Do not retain the individual V127 B,D caps at T=432.

Recovered and hash-checked local sources: GL144 V123 SHA256 492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5; symbol V124 SHA256 e5cbe8683f567a17323869d5b0bee1242637e96c810ea2fc454b1a5adca0e453; joint floor V120 SHA256 e68ce85d5b376ccc8d03a250ab67fa8af6bbe8161a2c58ce0ba10bb2d0bab33c. The original V127 verifier passed end-to-end on these inputs. Exact panel coverage: 349 contiguous intervals from 0 to 4500; indices 0..89 end at 432; 90 panels/12960 nodes may be replaced by a rigorously charged budget; 259 panels/37296 nodes remain, including archived panel 332 [4250,4256]. If 332 is accepted after provenance gates, 258 panels/37152 nodes remain to compute. No non-GL terms may be omitted. No duplicate debit.

Additional local verifier verify_bridge.py SHA256 66445f2ed9158b2b7185b071b68b2ec5b793f4abfa7284e37cf4a75271c45798; output bridge.json SHA256 4f1320a3e1d06fe0951ea567a74f63b4d7b4c2e6333c2bcfffe3b82f0f68c01c. Normal and optimized runs identical. Historical inputs and full ZIP packages are not all included in this commit.

Status: head650_release=false; candidate_quadrature_replayed=false; crossing_certified=false; RH_certified=false. No full quadrature replay or new CI certification. This branch is evidence only; main is unchanged.
