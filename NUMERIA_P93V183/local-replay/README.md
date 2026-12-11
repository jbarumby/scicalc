# V183 — local authenticated lower Schur replay

All requested original inputs recovered locally, including V182 principal and two checkpoint volumes, V181 sum/ledger, V118 candidate, exact dyadic R, V122 head replay and original V97 final/prepared ZIPs. Their SHA-256 hashes match the published inventory/historical pins. 31 pinned inputs, 195 listed ZIP members and 13/13 V143 source hashes checked. V182 consolidation rerun from V181 and all 15 final groups; the three output files matched the published SHA-256 byte for byte. No new independent integrand replay of all 248 panels.

Using actual C,D in diag(R,I), add (2-c_p-loss_p)G to D once, with G=I-JJ^T. Use authenticated archived V122 bound A=R^T H R >= gamma I with gamma=999999/1000000. For h and coordinate debit e, the shifted Schur is bounded below by D-(h+e)I-C^TC/(gamma-h-e). Integer lattice intervals at 768 fractional bits, GMP exact center products, fixed invertible dyadic Z and exact Gershgorin establish positive lower bounds. NumPy only proposes Z; no floating-point result is a proof. Independently recomputed C^TC by exact signed interval endpoints and repeated the lower Schur checks. This is a lower Schur certificate on actual input blocks, not evaluation of the full dense inverse.

| Test | Even lower bound rounded down | Odd lower bound rounded down |
|---|---:|---:|
| V118 candidate, h=47/16384 | 0.00970721 | 0.00971329 |
| Reconstructed reference, h=47/16384, no extra debit | 0.00970721 | 0.00971329 |
| Reconstructed reference, h=23/8192, extra debit | 0.00971760 | 0.00972368 |
| Reconstructed reference, h=47/16384, extra debit | 0.00970720 | 0.00971329 |

Actual candidate/reference joint operator difference <2.475e-9 even and <1.721e-9 odd. Candidate comparison is diagnostic, not charged again in direct reconstructed-reference route. Actual R Frobenius norm <1e57 both parities. Recomputed metric G floors >0.9669 and >0.9618. Extracted exact scalar losses from original authenticated prepared ZIP; both match candidate. Historical scalar/GL144 and head GL24 charges retained without double deduction. Fixed-Pi ordinary/exceptional and truncated old pole have zero new blocks under historical geometry.

V141 group sums and omission policy replayed from original ZIP; combined cap 1e-8 includes all 101 omissions, including V135 analytical set. Actual beta bridge recomputed <1e-214 (9.1648355e-215). Edge cap <1e-11 (9.624e-12 using V183 historical coefficient cap and actual R norm); historical coefficient derivation inherited, not freshly run locally. Extra debit 1e-8+1e-11+1e-214. Reserve 1/16384 admitted only after intermediate floor 47/16384 passed on the same reconstructed reference, leaving >6.10251e-5 conditional slack. Direct tests also pass without reliance on transfer of that reserve.

Normal/-O exact JSON results byte-identical for both real Schur and debit audit. python-flint unavailable in local environment; integer/rational GMP method used instead. No new CI, no fresh dense V122 head congruence replay, no full independent integrand replay. Analytic/source premises and earlier cumulative provenance still require independent review. Identity shift in preconditioned coordinates is not the physical metric shift diag(R^TR,G). All release flags remain false: head650_release, candidate_quadrature_replayed, crossing_certified, RH_certified. Scope is the finite 662x662 compression in each parity, not global RH.

Local package: NUMERIA_P93V183_REPLAY_LOCAL_SCHUR.zip, 24548405 bytes, 14 manifest entries, CRC and all member hashes verified. SHA256 128ef2d7a20ca7350a84566434cd26ae5e5a03d04600fbc65dc580361369167c.
- real-schur.json SHA256 372a48a37e506b7aedf5257af91136dc9fb7b6a738de77cbe1d3041006aa1163
- debit-audit.json SHA256 229968619e67b3c5bceba2c6760d5f7563d39eddac543c327610aa62c1c81635
- real_schur.py SHA256 6277a6629a364d2864f4b96e30fde9892635d0fda4688f443440b42193873bf0
- verify_debits.py SHA256 10ef614436785894bc4c20119d15dd661021f0fbeb45d9e079a52c09de3ad2c9

Full numerical files and recovered binary evidence remain local; this commit records the report only. No main changes. Next: independent admission of historical analytical assumptions and cumulative integrand provenance, review one-time debit ledger, then consider finite-release gate separately. Do not promote any flag on the basis of this report alone.
