# NUMERIA P93–V175 — Band 2 panels 149, 151–154

All 15 groups (720 GL144 nodes, both parities) assembled with unchanged V143 direct kernel at 768 fractional bits. Panel 150 was already present and deliberately excluded. V174 manifest 30/30 and V143 sources 13/13 verified. Initial batch call interrupted by its tool timeout; subsequent batch returned successfully. Exact lattice addition in diag(R,I) coordinates C=R^T B. Three output files byte-identical in normal and -O; eight tests passed each mode.

New maximum widths C even/odd 2.183770821986791e-122 / 1.4264024203262544e-124; D 3.121491778062265e-134 / 3.1247764404350665e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 3.548707467297217e-133 / 3.5519024815490615e-133. Widths are not total certification errors.

209 assembled, 95 analytic and 6 localized conditional omissions, 39 pending (5616 nodes), 310/349 treated. Band 2 pending 127–148 (22); band 1 pending 110–126 (17). Bands 3–6 complete. Next panel 148. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false; crossing_certified=false. No new CI or main changes.

Prior ledger a53d00d5126e2b025dc51ec831f77f194c0eb8b138ffed59feb462677067c095; prior sum af70ca18c9e49b8b6cdb4fb0ecce537738923fefbe32888e8d5040cf535fb633. New ledger a8cb9672a846a808ad048dd245a3f1bdc763bad6b3af5d50e72b2da3a27d0a3c; sum 3cf113c5fc22e4346dd1e64b80181aae35daa8ea167d6a4cfe3e6f7e062ad659; incremental contribution 6fcc46004817c6533a32056d124b9109181090c368c1dcd69509375223c0e5ba.

Principal ZIP NUMERIA_P93V175_BANDA2_PARCIAL.zip SHA256 fa00c7337bc06d3c8f6f966272f2521c8e35d1ccc827d90671062afa69607d93, 23995915 bytes, 30 manifest entries. Checkpoints 149,151,152 SHA256 c7ecbc8dd45d25a87b277bf2d75fe305761a0b36bf8071831aeb1d61e3ba9637; 153–154 SHA256 4bc2581343fb6538d7d00f229ca3002dd0a42a6c82e0b6ac527d7f94a56c1700. All three ZIP CRC and member SHA256 checks passed.

Extract both checkpoint volumes under V175; verify individual manifests separately and preserve principal manifest. Historical V143 and earlier inputs plus V174 sum/ledger required. Run python consolidate175.py --out final and python -O consolidate175.py --out final-O; compare three files and run test_v175.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; only report published. No background execution.
