# NUMERIA P93–V168 — Band 2 panels 185–189

All 15 groups (720 GL144 nodes, both parities) assembled using unchanged V143 direct kernel at 768 fractional bits. V167 manifest 39/39 and V143 sources 13/13 checked. Three batch calls timed out; completed groups were preserved and final batch succeeded. Wrapper adapted to band 2; exact lattice sum in diag(R,I) coordinates C=R^T B. Three output files byte-identical under normal Python and -O; eight tests passed each mode.

New maximum widths C even/odd 1.5204275142985212e-122 / 1.0496515052976317e-124; D 1.4172256236723622e-134 / 1.4183801739542932e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 2.0032382346458046e-133 / 2.004923687102664e-133. Widths are not total certification errors.

174 assembled, 95 analytic and 6 localized conditional omissions, 74 pending (10656 nodes), 275/349 treated. Band 2 pending 127–184 except 150 (57); band 1 pending 110–126 (17). Bands 3–6 remain complete. Next panel 184. Omission debit <1e-8 unchanged; beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison, independent integrand replay or Schur gate. head650_release=false; RH_certified=false. No new CI or main changes.

Prior ledger 3fcadfeb68032e1c43c72605a6b705a9776274d986e4564c8cd4309cf0d4a78a; prior sum 5ed3a258b159c7813b7f1faf0c87b3638951baa560dee28ecdaacddbef17e097. New ledger 57c5742d34b84383905f40a6bb22067045161ce9c50e5f19991eb17a6a5a5020; sum 9a8989315599de6d47f91ef02ffc0a2467b38efb650f46a56004043d6dd571f2; new contribution 8f57ef3c3b538317445c50589d00b649eb6a6eb5bfb53841e3a0540e1a06a27c.

Principal ZIP NUMERIA_P93V168_BANDA2_PARCIAL.zip SHA256 8a2cc176b7a044ae84647b78a36d66ce392a8860dde5975fff90dfe747a77efb, 23977974 bytes, 30 manifest entries. Checkpoints 185–187 SHA256 8eb8ff83c2d59d2d2a2298d600d4c8ac3e1cef695986d75ac62e37651b735c7f; 188–189 SHA256 dd0a8e7f2ebb2c478d26de55ec4d5105aa73828069d5b8bfca486a609506c86a. All three ZIP CRC and SHA256 member checks passed.

Extract both checkpoint volumes under V168; preserve and verify their individual manifests and principal manifest. Historical V143 and earlier inputs plus V167 sum/ledger required. Run python consolidate168.py --out final and python -O consolidate168.py --out final-O; compare all three files and run test_v168.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Only report published, full evidence local. No background execution.
