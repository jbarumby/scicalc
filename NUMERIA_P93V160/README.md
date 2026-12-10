# NUMERIA P93–V160 — Band3 panels 228–232

Executed all 720 GL144 nodes, both parities, 15 groups of 48 nodes, 768 fractional bits. V159 manifest 30/30 and V143 sources 13/13 verified. Same V143 direct assembler and transform. First batch timed out after eight groups; remaining seven completed on retry. Exact interval addition in coordinates diag(R,I), C=R^T B. Normal/-O consolidation byte identical for three output files; eight tests each passed. No new independent integrand replay.

New max widths C even/odd 1.2622601541692193e-122 / 8.972249376441103e-125; D 7.309434439235075e-135 / 7.316385004906448e-135. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 1.092079793442922e-133 / 1.0929655146600908e-133. Widths are not total certification errors.

131 assembled, 95 analytic and 6 localized conditional omissions, 117 pending (16848 nodes), 232/349 treated. Band3 pending 190..227 (38). Pending by band 0..6: 0,17,62,38,0,0,0. Bands4–6 fully assembled. Omission debit <1e-8 unchanged, beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison or Schur gate. head650_release=false. No new CI, main unchanged. Next panel227.

Prior ledger f6dd3128d93c7236920a4098c89985ba8caea559805a60e88a5fa1146e5d9297; prior sum dd57cf7fad7edea72166fdf9f9598b85b850e63e120ab8a4ca93e44d1d879685. New ledger b0f227e0bf35567b2094e0e893eae34e666b1a290bc4847bdccbb6fc4c1e7e3d; sum 3833358d60b2c5ed59680bdf927d476b029d0b865f9ffc8329854ee9a25590ec; new contribution a2b9033ddc852b57bb69db38239790592f73ddbfbef2526d280753a30b86da24.

Principal local ZIP NUMERIA_P93V160_BANDA3_PARCIAL.zip SHA256 58dfa39ee87c041a4024a13f0d64ee1acb8244e04beeb0ee81a6a108b80e5b98, 30 manifest entries verified, 23940123 bytes. Checkpoint volumes 228–230 SHA256 1fe3104eed7a67fef9d507be0fa754454d631983d3d4b684b757327825dbe540; 231–232 SHA256 d543dd8293766c517349ae49c16a5c7d6e6015d6d2cfce3be240460bb6e61d2a. ZIP CRC and manifest integrity checked.

Extract group files from both checkpoint volumes under V160; preserve principal manifest. Historical V143 and earlier sources plus V159 sum/ledger required. Run python consolidate160.py --out final, repeat -O and compare three files. Local hashes bind bytes, not independent correctness proof. Only report published; full evidence local. No background execution.
