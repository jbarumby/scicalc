# NUMERIA P93–V173 — Band 2 panels 160–164

All 15 groups (720 GL144 nodes, both parities) over [1520,1600] assembled with unchanged V143 direct kernel at 768 fractional bits. V172 manifest 31/31 and V143 sources 13/13 verified. First batch timed out after eight completed groups; retry completed remaining seven. Exact lattice addition in diag(R,I) coordinates C=R^T B. Three output files byte-identical in normal and -O; eight tests passed each mode.

New max widths C even/odd 1.9180282475475907e-122 / 1.2629706241803181e-124; D 2.3831538062884813e-134 / 2.3866849839887197e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 2.965267194517816e-133 / 2.96783063233259e-133. Widths are not total certification errors.

199 assembled, 95 analytic and 6 localized conditional omissions, 49 pending (7056 nodes), 300/349 treated. Band 2 pending 127–159 except 150 (32); band 1 pending 110–126 (17). Bands 3–6 complete. Next panel 159. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false; crossing_certified=false. No new CI or main changes.

Prior ledger 1391474640824b88893b958dcc2dbe35bca8afada2f12106839fbe308e03f924; prior sum 46b2febc339f5a5d8028e5834eecfd0a40dd79848398a06536ca647744c401ff. New ledger 9303ca2706c5f0645b9d65fb4613c149004c5bc2d154335e8cc306ed93770d7a; sum ed7ace34f7d8840875ed00f4efc039971c37061049770af2caed8786bc991483; incremental contribution af939f5cf0be67ea52feb500d0fc1471cb962d0573445601832c5bc86c24c35c.

Principal ZIP NUMERIA_P93V173_BANDA2_PARCIAL.zip SHA256 ddb8b38ee29750e1d699c19db30db93510104396e275cb691b3b33d0addd545b, 23988487 bytes, 30 manifest entries. Checkpoints 160–162 SHA256 ad2e381d882d38781278df29dc34e5a1411fb3d298d5ae4e2581e4ae3f46a2b1; 163–164 SHA256 b4542aecdf34d3c91977f183705357e7d935365028a657b5cddfc7abd76cf94f. All three ZIP CRC and member SHA256 checks passed.

Extract both checkpoint volumes under V173; verify individual manifests separately and preserve principal manifest. Historical V143 and earlier inputs plus V172 sum/ledger required. Run python consolidate173.py --out final and python -O consolidate173.py --out final-O; compare three files and run test_v173.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; only report published. No background execution.
