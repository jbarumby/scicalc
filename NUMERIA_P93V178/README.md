# NUMERIA P93–V178 — Band 2 panels 134–138

All 15 groups (720 GL144 nodes, both parities) over [1104,1184] assembled with unchanged V143 direct kernel at 768 fractional bits. V177 manifest 30/30 and V143 sources 13/13 verified. First batch timed out after eight completed groups; retry completed seven. Exact lattice addition in diag(R,I) coordinates C=R^T B. Three output files byte-identical in normal and -O; eight tests passed each mode.

New max widths C even/odd 2.769205016866171e-122 / 1.7426790187875696e-124; D 5.295837108242635e-134 / 5.30491943800553e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 4.896703255683403e-133 / 4.901886229745141e-133. Widths are not total certification errors.

224 assembled, 95 analytic and 6 localized conditional omissions, 24 pending (3456 nodes), 325/349 treated. Band 2 pending 127–133 (7); band 1 pending 110–126 (17). Bands 3–6 complete. Next panel 133. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false; crossing_certified=false. No new CI or main changes.

Prior ledger d68ccd6c8d119d9de22b0d33b2fb1046e4959793adc84156b449faa3d29f85d7; prior sum b512a85bc33d3a2729f7523389b284f5666e5e57b5a737b881eded4ecf70c0e2. New ledger 9f626ee41210b21a0fcea67243a825ee586be3826c6a7b4a2f91465bd852f279; sum 53aab270d9bf47dc2f5e9ca4f73728df7ea41738802dddab4656d8d68565e758; incremental contribution 0919bb145952aedb4e63a11dfd388ddd5c83bf67b11388550e7b97b5d60fe6a3.

Principal ZIP NUMERIA_P93V178_BANDA2_PARCIAL.zip SHA256 f08c3a83610beb27062c730512ed460817480d3d68e61e7857d290d2a6e40795, 24002257 bytes, 30 manifest entries. Checkpoints 134–136 SHA256 076c7df15613d3e8fb53ef1b5315fc0f8e4e76f20bb3aa4282a134b23fbefd17; 137–138 SHA256 48a5fc2efa485a36a4b6720bd70376ce7aa114aa5f505599813966884c864c27. All three ZIP CRC and member SHA256 checks passed.

Extract both checkpoint volumes under V178; verify individual manifests separately and preserve principal manifest. Historical V143 and earlier inputs plus V177 sum/ledger required. Run python consolidate178.py --out final and python -O consolidate178.py --out final-O; compare three files and run test_v178.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; report only published. No background execution.
