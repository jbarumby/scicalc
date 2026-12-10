# NUMERIA P93–V169 — Band 2 panels 180–184

All 15 groups (720 GL144 nodes, both parities) over [1840,1920] assembled using unchanged V143 direct kernel at 768 fractional bits. V168 manifest 30/30 and V143 sources 13/13 verified. Three batch calls timed out; completed groups preserved; fourth call completed. Exact lattice sum in diag(R,I) coordinates C=R^T B. Three output files byte-identical under normal Python and -O; eight tests passed each mode.

New maximum widths C even/odd 1.655398770078742e-122 / 1.0939435002683554e-124; D 1.5493202166491649e-134 / 1.5511754531111706e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 2.158170256310721e-133 / 2.160041232413781e-133. Widths are not total certification errors.

179 assembled, 95 analytic and 6 localized conditional omissions, 69 pending (9936 nodes), 280/349 treated. Band 2 pending 127–179 except 150 (52); band 1 pending 110–126 (17). Bands 3–6 remain complete. Next panel 179. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false. No new CI or main changes.

Prior ledger 57c5742d34b84383905f40a6bb22067045161ce9c50e5f19991eb17a6a5a5020; prior sum 9a8989315599de6d47f91ef02ffc0a2467b38efb650f46a56004043d6dd571f2. New ledger ff96b82b51085e571f7bb6e2b7adeb76605a818eeeb4e9852f94f86d782d00ed; sum 34351470aaae60d81f660b332a29a829e83ed1ad6572b48a0777372a94d73136; incremental contribution cf30e3a90444faf6a4d682b7ea0107c1611974bd1e48ccdf1a3d3e0cc6a4114d.

Principal ZIP NUMERIA_P93V169_BANDA2_PARCIAL.zip SHA256 c26758e072ebaea247605eb1a224a97f36abf47c9b0053227bd984389d5455f5, 23979828 bytes, 30 manifest entries. Checkpoints 180–182 SHA256 5de5c7a251801f2aaf8ae7ae16e32331446894aae82fbd5264446348f2fdd38f; 183–184 SHA256 0935b7d97aabf84c909a9a7b568e417ce106faca79c596b7a54d0fbac9934800. All three ZIP CRC and member SHA256 checks passed.

Extract both checkpoint volumes under V169; verify their individual manifests and preserve principal manifest. Historical V143 and earlier inputs plus V168 sum/ledger required. Run python consolidate169.py --out final and python -O consolidate169.py --out final-O; compare all three files and run test_v169.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; only report published. No background execution.
