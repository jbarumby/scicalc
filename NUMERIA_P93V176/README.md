# NUMERIA P93–V176 — Band 2 panels 144–148

All 15 groups (720 GL144 nodes, both parities) over [1264,1344] assembled with unchanged V143 direct kernel at 768 fractional bits. V175 manifest 30/30 and V143 sources 13/13 verified. First batch timed out after eight completed groups; retry completed seven. Exact lattice addition in diag(R,I) coordinates C=R^T B. Three output files byte-identical in normal and -O; eight tests passed each mode.

New max widths C even/odd 2.160028041496615e-122 / 1.4563439299403469e-124; D 3.743483425483737e-134 / 3.7482631705666084e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 3.92305580984559e-133 / 3.9267287986057225e-133. Widths are not total certification errors.

214 assembled, 95 analytic and 6 localized conditional omissions, 34 pending (4896 nodes), 315/349 treated. Band 2 pending 127–143 (17); band 1 pending 110–126 (17). Bands 3–6 complete. Next panel 143. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false; crossing_certified=false. No new CI or main changes.

Prior ledger a8cb9672a846a808ad048dd245a3f1bdc763bad6b3af5d50e72b2da3a27d0a3c; prior sum 3cf113c5fc22e4346dd1e64b80181aae35daa8ea167d6a4cfe3e6f7e062ad659. New ledger b9ecc419a818f674dd635db06be5906772de4dc8c4bf68e70f07926886405b6f; sum 00f883c6309fa4bebe9af007aaeb3f087d108570845eb6f9ab8fd7b7fbba498c; incremental contribution 7d3c9adf31057be7c2c33e054408df86bfe677bcc6e9697d4bfcb4b70a7e1282.

Principal ZIP NUMERIA_P93V176_BANDA2_PARCIAL.zip SHA256 592295dae3c5f2dc362588f8f996c8354825061c59e4f753b2b967005c736484, 23993713 bytes, 30 manifest entries. Checkpoints 144–146 SHA256 b2d61b782fef9c33527d9b4259531a8f70022de6424b563dbbef55e407567535; 147–148 SHA256 adbf76728bd4b85a8953d0c5886dbc658b36ba5810ad469890d3b60aca687572. All three ZIP CRC and member SHA256 checks passed.

Extract both checkpoint volumes under V176; verify individual manifests separately and preserve principal manifest. Historical V143 and earlier inputs plus V175 sum/ledger required. Run python consolidate176.py --out final and python -O consolidate176.py --out final-O; compare three files and run test_v176.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; report only published. No background execution.
