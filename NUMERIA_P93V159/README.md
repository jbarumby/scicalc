# NUMERIA P93–V159 — Band3 panels 233–237

Executed all 720 GL144 nodes over [2688,2768], both parities, 15 groups of 48 nodes, 768 fractional bits. V158 manifest 30/30 and V143 sources 13/13 verified. Same V143 direct assembler and transform. First batch timed out after eight groups; remaining seven completed on retry. Exact interval addition in coordinates diag(R,I), C=R^T B. Normal/-O consolidation byte identical for three output files; eight tests each passed. No new independent integrand replay.

New max widths C even/odd 1.2419400909392086e-122 / 8.868536874482929e-125; D 6.929921025588494e-135 / 6.933599651626508e-135. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 1.0189854490505711e-133 / 1.0198016646110264e-133. Widths are not total certification errors.

126 assembled, 95 analytic and 6 localized conditional omissions, 122 pending (17568 nodes), 227/349 treated. Band3 pending 190..232 (43). Pending by band 0..6: 0,17,62,43,0,0,0. Bands4–6 fully assembled. Omission debit <1e-8 unchanged, beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison or Schur gate. head650_release=false. No new CI, main unchanged. Next panel232.

Prior ledger 5d06033448801f3acf25ee3f9c2b882f02c596979c7d3a7b6a971218a5ebe799; prior sum 2074fd519b5ffe1e7e530af4eda7a091e5f9587e6d664688cbf8634c7539da8d. New ledger f6dd3128d93c7236920a4098c89985ba8caea559805a60e88a5fa1146e5d9297; sum dd57cf7fad7edea72166fdf9f9598b85b850e63e120ab8a4ca93e44d1d879685; new contribution 7b55889551e5a73a9cb36c95e30f5898c87b217524408f0ca124ea0428bf7c52.

Principal local ZIP NUMERIA_P93V159_BANDA3_PARCIAL.zip SHA256 9fc76c5cda844639e0740cf6dc58e8b80097d9f3e6d8e95f75797d6f26183327, 30 manifest entries verified, 23971030 bytes. Checkpoint volumes 233–235 SHA256 0c87d5546fe8e26d6167753f498841699f1194f3c20c48e25f401303e37eeeb5; 236–237 SHA256 8726e9e55967c5ffe63d2e4f3274c4c4035aa6a16fa2a18496f5a5c15d39141e. ZIP CRC and manifest integrity checked.

Extract group files from both checkpoint volumes under V159; preserve principal manifest. Historical V143 and earlier sources plus V158 sum/ledger required. Run python consolidate159.py --out final, repeat -O and compare three files. Local hashes bind bytes, not independent correctness proof. Only report published; full evidence local. No background execution.
