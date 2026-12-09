# NUMERIA P93–V135 — Riccati tail refinement

Conditional evidence only. No new CI, no changes to main.

## Mathematical bound
For integer n>=1200 and 0<=x<=Z<sqrt(n(n+1)), put j_n(x)=x^n y_n(x)/(2n+1)!!. The spherical Bessel equation gives (x^2 j_n')'=(n(n+1)-x^2)j_n. Positivity and monotonicity of j_n on this region follow by the positive leading term near zero and the first-zero/first-nonpositive-derivative argument. Thus j_n(x)<=j_n(Z). Also (x^(2n+2)y_n')'=-x^(2n+2)y_n, so g=-y_n'/y_n>=0. The Riccati equation is g'+(2n+2)g/x=1+g^2, giving
g(x)=x^(-2n-2) integral_0^x t^(2n+2)(1+g(t)^2)dt.
Let c_0=1/(2n+3), c_k=sum_{i+j=k-1} c_i*c_j/(2n+2k+3). Induction with positive coefficients gives g>=sum_{k=0}^{m-1} c_k*x^(2k+1). Consequently j_n(Z)<=Z^n exp(-E_n)/(2n+1)!!, E_n=sum c_k Z^(2k+2)/(2k+2). Each c_k decreases in n. Use exact dyadic bound exp(-2E)<=2^(-floor(20E/7)), since log(2)<7/10 (four Taylor terms suffice).

Z=(196/125)T, m=8. Majorize squared historical normalized parity response by full tail from N=1200 with t_n=4(2n+1)(Z^n/(2n+1)!!)^2; ratio Z^2/((2n+1)(2n+3)) decreases. Sum 32 groups of 8 degrees using starting geometric ratio and exponent at end degree; bound remainder n>=1456 by unrefined Poisson geometric majorant. Under the V131 operator premises (fixed old H, v=V^*k_t with V=(I-Pi_loc)F contraction supported on Q600, ||A0^*k_t||<=2, |s-beta|<=22, positive GL weights summing to omitted length L, ||R||F<1e57), squared tail r2 gives cross debit <=44 L 1e57 sqrt(r2), diagonal <=22 L r2. Only regular/directional GL terms.

## Exact replay and migration
V134 manifest 18/18, five archived matrix hashes and seven source inputs verified. Normal/-O rational comparisons and migrated sums/ledgers identical. Six tests each passed.

Keep panels 93,94,95,150,332. Replace the old prefix 0..92 debit through T=480 by cross <1e-76 and diagonal <1e-271. Conservative: omit 96,97 additionally (L=32, T=544), cross <1.5e-29 and diagonal <1e-175. Combined omission <2e-29. 95 omitted conditionally, five computed, 249 pending (35856 nodes). Optional: omit 96..99 additionally (L=64, T=576), cross <8e-9, diagonal <1e-133; combined <1e-8. 97 omitted conditionally, five computed, 247 pending (35568 nodes). Both use V132 conditional slack 1/16384 above 23/8192; shifted floor 47/16384 rechecked with V120/V122, and the applicable V133 beta bridge <1e-214 charged separately. All other errors remain to be verified. T=592 fails this particular optional budget. No omitted panel is also counted as computed. The migrated matrix intervals are exactly the V134 sum.

Panel100 direct attempt reached 144 nodes and parity0, then timed out before parity1 and final JSON. No complete panel100 or receipt; not counted. No work running. V135 one-panel runner migration exercised, new computation path not yet exercised to completion. Use V135 plan rather than feeding it into pinned V134 runner.

Local ZIP NUMERIA_P93V135_CAuda_RICCATI.zip SHA256 10878451e89cc2fc0592d3e4485692166d16b41d7a1b2087399e162ffc20d4ef, 14/14 manifest entries and ZIP integrity passed. Key hashes: refine.py 57fa93b1f3b74a90f4933d8813ccb9c6afd052b25bf664082761eaa1a34d1d4b; certify.py 70ea46e7e534c98462224fd724f6ec62a7832d035cdb9f1fb51f8ad2bb44368b; result.json 41092093183a1fccc7a9fbe75171723ccc8c1f3162cfa37044b5ecd4c35f7610; migrate.py af0ab22cab764d93408f0f0ce1e9f15f24646a7d29c3e88ae6b80e90bccfd134; final/ledger.json 181a3da3e7e5cf042db1308439f5f190166116e668b410d1ac326af72a8ca1a4. ZIP and full code/matrices local, not uploaded by this commit.

Next conservative panel 98. head650_release=false; candidate_quadrature_replayed=false; crossing_certified=false; RH_certified=false.
