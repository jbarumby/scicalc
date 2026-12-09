# V129 — archival research material, not a certificate

17/19 original manifest entries were received and matched. The missing results/cotas_bd_piso_v129.json was independently regenerated and matched SHA256 7e588af3b2626025384b05870e12cf168bb72b48a0350ba684786e76ac06b206. Only the original README.md (SHA256 65d15ae2ddf65ce0b86a5450119efcae56995fe4ebf6f863d83ccaea5124b034) remains absent. All seven Python files and three JSONs in this archive were checked against their original Git blob identifiers. The remaining documents and large JSONs are in the local ZIP NUMERIA_P93V129_ZAI_AUDITADO.zip (SHA256 b5df0011446a428b52906f306f31caee22e99bfdc38e59d2b3166c274ae6f7e4).

Normal and optimized compilation passed. The example beta bridge and the rational B,D floor script reproduced original JSON bytes in both modes. Exact counterexamples CE1, CE2, CE5 ran in both modes. CE3/CE4 are numerical probes, not rerun. The full extension scan timed out; the alternatives script was not fully rerun.

## Important defects (do not promote these scripts to production gates)
- exp_racional_upper uses q/(K+2) for the geometric tail starting at q^K/K!. The first ratio is q/(K+1). Exact counterexample verified: q=1,K=40, returned value is less than sum_{k=0}^{42} 1/k!, hence not an upper bound for e. Use K+1 and require q<K+1.
- bessel_cota_B2 divides by an upper bound on sqrt, hence returns a lower bound. Exact counterexample n=0,x=0: result <1=j_0(0). Divide by a lower bound instead.
- U_cap is a maximum per component over 180 sampled abscissas, not a uniform Euclidean norm bound on u(t). Use the historical isometry/contraction operator bounds instead.
- ponte_beta_certificada currently depends only on modo==real, not on successful containment and authentication. The received bridge is synthetic; use the historical beta evidence V130 instead.
- Do not omit the 600x50 cross block just because the old head has a positive floor. Reuse source Bessel sequences and share the regular symbol between parities, but retain the 612x50 cross block.

The independently derived Poisson bound V131 does not rely on the flawed exponential or reciprocal square root code. Conservative cutoff T=480 remains the recommended conditional route; T=496 requires the remaining error budget to fit certified slack. Keep head650_release=false, candidate_quadrature_replayed=false, crossing_certified=false, RH_certified=false. No changes to main, no complete GL replay, no new CI certification.