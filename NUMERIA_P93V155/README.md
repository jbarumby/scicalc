# NUMERIA P93–V155 — Band4 completed

Executed all nine panels 253..261 over [3000,3136], 1296 GL144 nodes, both parities, 27 groups of 48, 768 fractional bits. V154 manifest 30/30 and V143 sources 13/13 verified. Same V143 direct assembler and transform. Three timed-out batches resumed using digest-checked checkpoints. Exact interval addition in coordinates diag(R,I), C=R^T B. All three normal/-O output files byte identical; eight tests passed each mode. No new independent integrand replay.

New max widths C even/odd 2.082152681697047e-122 / 1.4855861731941087e-124; D 9.234272195932362e-135 / 9.244570734707331e-135. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 7.694931122664208e-134 / 7.701938139752435e-134. Widths are not total certification errors.

106 assembled, 95 analytic and 6 localized conditional omissions, 142 pending (20448 nodes), 207/349 treated. Bands4,5,6 fully assembled, panels 253..348, [3000,4500], 96 panels. Pending by band 0..6: 0,17,62,63,0,0,0. Omission debit <1e-8 unchanged, beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison or Schur gate. head650_release=false. No new CI, no main changes. Next panel252 in band3; a new wrapper and consolidator must permit band3 and preserve all prior coverage.

Prior ledger 5f4be36896181586ce6b58d83b2ede14e0832aaf1de0fa65f93d688bfec3f169; prior sum d5108b0d4b5d1cae6bdc1a538eaffa073c9fc7cc56ef0b671d015256a435891e. New ledger 4025327c4a425ef0230816e0e33bbc200e78f88b285486395d2674aa1077ce17; sum 52f65e53e074842cbed02c049fe3da3957a6a646a1f38270bc64eade2e65d6a6; new contribution e5fa344b327493313a5c3b0ecb76e437714597e49e63bfd601afdc943dc8c479.

Principal local ZIP NUMERIA_P93V155_BANDA4_COMPLETA.zip SHA256 717750c1fb5d0711f7d05530e1fa9e3d174e10ed2b76401ca21cc0ed1e509087, 42 manifest entries verified, 23993896 bytes. Three checkpoint volumes, nine groups each, ZIP CRC and all group hashes checked:
- 253–255: 2d2c03e307927fb3743199063eb0a411115dd491f907a530bcd28ef9dd3d152f
- 256–258: 72d6963f00878cb94c9540f95b13597f2427e5412ab7d239e5befb1dae25dd6c
- 259–261: 4db7b347ca1280be9cbbea2e26ee3756573a19ecdbd6c06b11201e0dd43a9ea0

Extract group files from all three checkpoint volumes under V155; preserve principal manifest. Historical V143 and earlier sources plus V154 sum/ledger required. Run python consolidate155.py --out final, repeat -O and compare three files. Local hashes bind bytes, not independent correctness proof. Only report published, full evidence local. No background execution.
