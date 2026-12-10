# NUMERIA P93–V164 — Band3 panels 208–212

Executed all 720 GL144 nodes over [2288,2368], both parities, 15 groups of 48 nodes, 768 fractional bits. V163 manifest 30/30 and V143 sources 13/13 verified. Same V143 direct assembler and transform. Two timed-out batch calls preserved eight and twelve completed groups; last three completed on retry. A third timeout occurred during optimized consolidation, which subsequently completed. Exact interval addition in coordinates diag(R,I), C=R^T B. Normal/-O consolidation byte identical for all three files; eight tests each passed. No new independent integrand replay.

New maximum widths C even/odd 1.357071772410499e-122 / 9.637047459065001e-125; D 9.744743026089935e-135 / 9.751478286587694e-135. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 1.4434605819211471e-133 / 1.444660999832427e-133. Widths are not total certification errors.

151 assembled, 95 analytic and 6 localized conditional omissions, 97 pending (13968 nodes), 252/349 treated. Band3 pending 190..207 (18). Pending by band 0..6: 0,17,62,18,0,0,0. Bands4–6 fully assembled. Omission debit <1e-8 unchanged, beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison or Schur gate. head650_release=false. No new CI, main unchanged. Next panel207.

Prior ledger fb337715e377e0f7a0e9ab0021d975de916a44db8ea42ac1949aad2b43005a20; prior sum 3d51916d69df3a4cc75e5af850899ae9766765c8f98c5d1459aa7dd369ca8aab. New ledger e97d88c96881e995ad910cfa53595f053a52e4cc13261214d80f52ee4144d43b; sum 67ce2c043ef43f7edcdf74228dc77128d1f176d10f082a93318f79819edb6cf4; new contribution a2bcca97a40e6c4f65047e2ae5d9542adbd04664a5a137c44e6ff3b94ba3c7a7.

Principal ZIP NUMERIA_P93V164_BANDA3_PARCIAL.zip SHA256 9a27b1250fbc07a3c0515852907b0dbf8bab6d88422799b590f0260095d2e28f, 30 manifest entries, 23938898 bytes. Checkpoint volumes 208–210 SHA256 b8f4d8b64f9617187c9efa4ed7d5db0c25a796f8ffcc3ec4060bec3bfd80b056; 211–212 SHA256 ea0032b9df183a75e593d3f9bef92af406ba82a41a88f79e83a1c87c5c70725e. All ZIP CRC and SHA256 checks passed.

Extract group files from both checkpoint volumes under V164; preserve principal manifest. Historical V143 and earlier sources plus V163 sum/ledger required. Run python consolidate164.py --out final, repeat -O and compare three files. Local hashes bind bytes, not independent correctness proof. Full evidence local; only report published. No background execution.
