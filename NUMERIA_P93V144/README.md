# NUMERIA P93–V144 — Penultimate band

Conditional discrete GL evidence. V143 manifest 64/64 and source manifest 13/13 verified. Reused exact V143 direct.py and transform executable; wrapper restricted to panels 316..331 and band=5. Executed 16 panels over [4000,4250], 2304 GL144 nodes, both parities, 768 fractional bits, same fixed localization 600 and individual historical beta. 48 groups of 48 nodes each. Parallel execution up to four processes; interrupted batch resumed only missing groups. Optimized execution of panel316 group0 byte identical (SHA256 d0a893b076d303e7e55cac5ded6ac34cb0394fe17e24bddd228600a9c6c3f883). Not a full optimized integrand replay.

Exact lattice sum adds all 48 authenticated group outputs to the prior V143 sum, preserving all 27 old assembled panels and all 101 conditional omissions. Group hashes checked against logs; identity, shape, ordered canonical endpoints, D symmetry, widths and disjoint coverage checked. Normal/-O consolidation byte identical for band5, full sum, and ledger. Eight tests passed each mode. These are local execution records, not independent integrand certification. No new CI.

New band5 max widths C even 4.153825039680299e-122 / odd 3.122010619452281e-124; D even 9.278776414656131e-135 / odd 9.28610569152158e-135. Total C widths 6.775700770887966e-79 / 4.701659613659123e-81; total D widths 2.406083125935741e-134 / 2.4088441336313033e-134.

Coverage: 43 assembled, 95 analytic conditional omissions, 6 localized conditional omissions, 205 pending (29520 nodes). Both last bands [4000,4500] fully assembled (33 panels); pending by zero-based band: 1:17, 2:62, 3:63, 4:63. Band0 conditionally covered. Omission budget <1e-8 unchanged; beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison or Schur gate. Main unchanged, no background work. head650_release=false; candidate_quadrature_replayed=false; crossing_certified=false; RH_certified=false.

Key hashes: prior V143 ledger 06e22bbeeb957c43a4cc48df4310bdd9a5859cdf8d55b8cc8ff98a04e5dcdf7a; prior sum cd8ed27034517c5fe9ba9fe407ad42513be919a97f9dad4c5626afd7e8097a7a; new ledger 1ae32036c889533006671a936b37349804436676de2480658021aed256d03fc5; new sum c994e26ffd1568248fb529ce806d1b2a1fb3787fbf2e5c31810949d7aa09e381; band5 01c758fab45fd05c7cd08fcfe214f133efbc4bb8c32b80dad879bd0d9d15fd2e.

Principal local ZIP NUMERIA_P93V144_PENULTIMA_BANDA.zip SHA256 2d910fef978611810386b40c820fd7d691ce849d813c7d62ef6df345655c7df2, 66 manifest entries verified, 23970709 bytes.
Four local checkpoint archives, 12 group files each, all ZIP integrity and SHA256 checks passed:
- 316–319: 6ffa4793be3f4a663ed0f9b3f2d5e11773a0d6dbf38dabfc31e20206a67bd9b2
- 320–323: 5b3193db4fbc3cc606173838ff9eba1b76c4e5fe57e3eda686595e412cf24ab2
- 324–327: 11a4346e2d123b5bc2b1b7749daff2ff046e18d0b8eba7ef7fa838a4c00fb035
- 328–331: edd34e72ccf1e1bd12ddb6925f68111f5bf3e8908096a565cb3d7f41b11adb19

Replay requires historical V143 and earlier inputs plus four group archives. Extract groups under V144, run python consolidate144.py --out final, repeat -O, compare three files. Only this report published; full evidence local. Next: band4 panels 253..315.
