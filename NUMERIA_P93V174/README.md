# NUMERIA P93–V174 — Band 2 panels 155–159

All 15 groups (720 GL144 nodes, both parities) over [1440,1520] assembled with unchanged V143 direct kernel at 768 fractional bits. V173 manifest 30/30 and V143 sources 13/13 verified. First batch timed out after eight completed groups; retry completed seven, but its combined consolidation command timed out. Separate consolidation succeeded. Exact lattice addition in diag(R,I) coordinates C=R^T B. Three output files byte-identical in normal and -O; eight tests passed each mode.

New max widths C even/odd 2.0215764782281213e-122 / 1.336124109108422e-124; D 2.71291094973174e-134 / 2.7159420517296526e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 3.23655828949099e-133 / 3.2394248375055553e-133. Widths are not total certification errors.

204 assembled, 95 analytic and 6 localized conditional omissions, 44 pending (6336 nodes), 305/349 treated. Band 2 pending 127–154 except 150 (27); band 1 pending 110–126 (17). Bands 3–6 complete. Next panel 154. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false; crossing_certified=false. No new CI or main changes.

Prior ledger 9303ca2706c5f0645b9d65fb4613c149004c5bc2d154335e8cc306ed93770d7a; prior sum ed7ace34f7d8840875ed00f4efc039971c37061049770af2caed8786bc991483. New ledger a53d00d5126e2b025dc51ec831f77f194c0eb8b138ffed59feb462677067c095; sum af70ca18c9e49b8b6cdb4fb0ecce537738923fefbe32888e8d5040cf535fb633; incremental contribution f9935c865c776ec024bad8811c10e5939cc7f3f6e723f356a5933a60c4143f52.

Principal ZIP NUMERIA_P93V174_BANDA2_PARCIAL.zip SHA256 f0ffaa3ceb601176637a19bccba9a6ea139f8af89d079d4e96f1d9aabac29acf, 23991924 bytes, 30 manifest entries. Checkpoints 155–157 SHA256 e599a0ec02cdb0bbe8ae0af76ea5029791d863416280408f29f7c4e1cc455362; 158–159 SHA256 6b4a6ed3c5bd996a1025d1ed93a8c7d9117de83047d60570059d6addee3ac5e3. All three ZIP CRC and member SHA256 checks passed.

Extract both checkpoint volumes under V174; verify individual manifests separately and preserve principal manifest. Historical V143 and earlier inputs plus V173 sum/ledger required. Run python consolidate174.py --out final and python -O consolidate174.py --out final-O; compare three files and run test_v174.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; only report published. No background execution.
