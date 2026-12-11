# NUMERIA P93–V177 — Band 2 panels 139–143

All 15 groups (720 GL144 nodes, both parities) over [1184,1264] assembled with unchanged V143 direct kernel at 768 fractional bits. V176 manifest 30/30 and V143 sources 13/13 verified. First batch timed out after eight completed groups; retry completed seven. Exact lattice addition in diag(R,I) coordinates C=R^T B. Three output files byte-identical in normal and -O; eight tests passed each mode.

New max widths C even/odd 2.5510533712415986e-122 / 1.6063773528099607e-124; D 4.440637350135495e-134 / 4.446654873388652e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 4.3671195448591394e-133 / 4.371394285944588e-133. Widths are not total certification errors.

219 assembled, 95 analytic and 6 localized conditional omissions, 29 pending (4176 nodes), 320/349 treated. Band 2 pending 127–138 (12); band 1 pending 110–126 (17). Bands 3–6 complete. Next panel 138. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false; crossing_certified=false. No new CI or main changes.

Prior ledger b9ecc419a818f674dd635db06be5906772de4dc8c4bf68e70f07926886405b6f; prior sum 00f883c6309fa4bebe9af007aaeb3f087d108570845eb6f9ab8fd7b7fbba498c. New ledger d68ccd6c8d119d9de22b0d33b2fb1046e4959793adc84156b449faa3d29f85d7; sum b512a85bc33d3a2729f7523389b284f5666e5e57b5a737b881eded4ecf70c0e2; incremental contribution d79834f35371018baeab7d052149f58a8dc0d0011387a9383db691aaa8cb7dd9.

Principal ZIP NUMERIA_P93V177_BANDA2_PARCIAL.zip SHA256 eedf3e5402d6a5c8cfa563e4037012310f61303d5f784e6b4d09c74caa980be5, 23997291 bytes, 30 manifest entries. Checkpoints 139–141 SHA256 90ddf11fa70b9493abc0bc631b82eea44d1681a6fdcacbf8c25fb01237349a6c; 142–143 SHA256 7e1522e76986f9aeb0eea0b2aabe7e964c90aff2018e7cf76cbd3795435a7934. All three ZIP CRC and member SHA256 checks passed. An auxiliary metadata lookup after checkpoint packaging used a wrong relative path; corrected via the existing load function. Numerical outputs unchanged.

Extract both checkpoint volumes under V177; verify individual manifests separately and preserve principal manifest. Historical V143 and earlier inputs plus V176 sum/ledger required. Run python consolidate177.py --out final and python -O consolidate177.py --out final-O; compare three files and run test_v177.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; report only published. No background execution.
