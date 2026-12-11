# NUMERIA P93–V179 — Band 2 complete

All 21 groups (1008 GL144 nodes, both parities) over [1000,1104] assembled with unchanged V143 direct kernel at 768 fractional bits. V178 manifest 30/30 and V143 sources 13/13 verified. Two batch calls timed out after eight and sixteen completed groups; third completed remaining five. Exact lattice addition in diag(R,I) coordinates C=R^T B. Three output files byte-identical in normal and -O; eight tests passed each mode.

New max widths C even/odd 4.2906459282896987e-122 / 2.6988907302854526e-124; D 9.375187441068297e-134 / 9.394506000754794e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 5.834221999790233e-133 / 5.841336829820621e-133. Widths are not total certification errors.

231 assembled, 95 analytic and 6 localized conditional omissions, 17 pending (2448 nodes), 332/349 treated. Bands 2–6 complete: 222 consecutive panels 127–348 over [1000,4500]. Band 1 pending 110–126. Next panel 126. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false; crossing_certified=false. No new CI or main changes.

Prior ledger 9f626ee41210b21a0fcea67243a825ee586be3826c6a7b4a2f91465bd852f279; prior sum 53aab270d9bf47dc2f5e9ca4f73728df7ea41738802dddab4656d8d68565e758. New ledger 572988c71916d017006edb6db89c2895d6bdd39f944c9337b6062cdfd7798c06; sum e97147a16ab9a1e66d7786423fabbf0c36593ebf0059884418bfd05c6631938e; incremental contribution e7f0b49eb552c1e9c29a2b8c9750d9a465635c4d2762925a8ad0fc7c2be8ad6f.

Principal ZIP NUMERIA_P93V179_BANDA2_COMPLETA.zip SHA256 5fdce364f8d3011d33e5ea700ac86a923021e3b045b56c3a3cdb5e3e11e38eb5, 24039021 bytes, 36 manifest entries. Checkpoints 127–129 SHA256 695f55832a9f07b0757fe9ffa0c5d1db59d5889f64d7bf9136ce163f24ffff60; 130–132 SHA256 64d332eb4f2a450d8d6fa9136d0f1650bcd77d8a0c5e12cd14086169b538463b; 133 SHA256 d087bfa9a4a9d2acd812fad9d03618ad64fc0ea47aadcaf0ab518d7e20310fd7. All four ZIP CRC and member SHA256 checks passed.

Extract three checkpoint volumes under V179; verify individual manifests separately and preserve principal manifest. Historical V143 and earlier inputs plus V178 sum/ledger required. Run python consolidate179.py --out final and python -O consolidate179.py --out final-O; compare three files and run test_v179.py in both modes. band2_partial-CD.json.gz contains only incremental contribution, not the entire band. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; report only published.
