# NUMERIA P93–V131 — Poisson integral tail refinement

Evidence only. The submitted V129 report and ponte_beta_v129.json are older than the real V130 beta bridge: the latter JSON is explicitly modo=exemplo, hist=1/8,...,7/8 and ponte_beta_certificada=false. All five supplied files matched their manifest entries (remaining 14 entries not supplied in this turn). Do not substitute this example for V129/V130 historical beta fractions. The suggested 3100-entry assembly in Theorem 6.2 does not bound the missing 600x50 cross block.

## Analytic refinement
For real x, Rodrigues and n integrations by parts give
j_n(x) = x^n/(2^(n+1) n!) * integral_{-1}^1 exp(ixu)(1-u^2)^n du.
Taking absolute values and integrating the nonnegative polynomial yields
|j_n(x)| <= |x|^n/(2n+1)!!.
This removes the positive exponential factor in V129 B1. In the historical Fourier–Legendre normalization the squared response is (2a/pi)(2n+1)j_n(at)^2. With N=1200, Z=(196/125)T, bounding both parities by the full tail and using 2a/pi<4, the norm of Q600 k_t squared is at most
r² = 4(2N+1)(Z^N/(2N+1)!!)^2 / (1-Z²/((2N+1)(2N+3))),
since the ratio of successive majorant terms is Z²/((2n+1)(2n+3)), decreasing in n. This holds uniformly for 0<=t<=T and ratio<1. The new directions V=(I-Pi_loc)F lie in Q600 and have operator norm <=1. Under |s-beta|<=22, ||A0*k_t||<=2, positive GL weights of sum T, fixed old H and ||R||F<10^57, the regular/directional omissions obey ||R^*Delta B|| < 44 T 10^57 r and ||Delta D|| <=22 T r² (use non-strict <= for the analytic bounds; strict numerical thresholds follow by exact comparison).

## Exact replay
Four authenticated local inputs: V123/gl144.json SHA256 492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5; V120/joint-floor.json e68ce85d5b376ccc8d03a250ab67fa8af6bbe8161a2c58ce0ba10bb2d0bab33c; V122/head-replay.json 952a09ab8f349cdf3eabb712b2551c6fbd20d92f52dfa18e101052d92123ece3; V130audit/bridge.json 4f1320a3e1d06fe0951ea567a74f63b4d7b4c2e6333c2bcfffe3b82f0f68c01c. Normal and optimized rational replay produced identical JSON. Full local verifier and JSON are not embedded in this report.

T=480: 93 complete panels (indices 0..92), 256 remain (36864 nodes); cross after R <5e-24, diagonal <1e-165, combined <1e-23. Conservative recommendation: use this budget in place of the V130 cutoff 432.

Optional T=496: 94 panels (0..93), 255 remain (36720 nodes); cross after R <1e-6, diagonal <1e-130. To justify against the conditional candidate floor, increase shift from tau=23/8192 to tau'=185/65536, using V120 Schur bound s, D cap d, original gamma0 and V122 replay gamma1. For each parity exact rational check of s-tau'-(gamma0/(gamma1-tau')-1)(d-s)>7/10000 passed. This proves additional conditional slack 1/65536 before omissions. Omission and global beta bridge consume less than that slack; all remaining perturbations must fit the remaining budget. Do not use 496 as unconditional release. The floor is relative to the historical candidate and its unclosed provenance assumptions.

Neither cutoff omits border, poles, reserve or scalar losses. No new full quadrature replay, no release, no RH or crossing claim. head650_release=false; candidate_quadrature_replayed=false; crossing_certified=false; RH_certified=false.
