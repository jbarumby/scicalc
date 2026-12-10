# NUMERIA P93–V156 — Band3 panels 248–252

Executed all 720 GL144 nodes over [2928,3000], both parities, 15 groups of 48 nodes, 768 fractional bits. V155 manifest 42/42 and V143 source list 13/13 verified. Same V143 direct assembler and transform; wrapper and consolidator adapted to band3. Two time-limited calls recovered completed checkpoints; final call reported a transient missing-log warning. All 15 final group files and logs were checked by the consolidator, which rejects duplicate or missing coverage. Exact interval addition in coordinates diag(R,I), C=R^T B. Normal/-O consolidation byte identical for all three files; eight tests passed each mode. No new independent integrand replay.

New maximum widths C even/odd 1.1061150564751777e-122 / 7.943699392671543e-125; D 5.275518766301287e-135 / 5.2783852036727366e-135. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 8.222482999294337e-134 / 8.2297766601197095e-134. Widths are not total certification errors.

111 assembled, 95 analytic and 6 localized conditional omissions, 137 pending (19728 nodes), 212/349 treated. Band3 pending 190..247 (58). Pending by band 0..6: 0,17,62,58,0,0,0. Bands4–6 fully assembled. Omission debit <1e-8 unchanged, beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison or Schur gate. head650_release=false. No new CI, no main changes. Next panel247.

Prior ledger 4025327c4a425ef0230816e0e33bbc200e78f88b285486395d2674aa1077ce17; prior sum 52f65e53e074842cbed02c049fe3da3957a6a646a1f38270bc64eade2e65d6a6. New ledger 26422750ebe0bc64a38d8eee981897c0d2f556c815dda4de0562834c5a9d9f26; sum 23cd0390dea0cb7292fbaabe03a5fb876dde7c73a9748615b2a045a365aacc0e; new contribution 8b497d315b2714ace633a7bc9df63d235c9b7da9d04d8518abf8ed4befc4cb80.

Principal local ZIP NUMERIA_P93V156_BANDA3_PARCIAL.zip SHA256 dfb10ee5d88f0da0c9bb2787a4b437dcf1d6e8e5d080f04e9162298eedec7e5f, 30 manifest entries verified, 23943009 bytes. Checkpoint volumes 248–250 SHA256 8f6cc85673d5fd3f28765541cd64b0c3094d6d3f53df6da5a44409d8e42c139b; 251–252 SHA256 222802564d0d73f50b382727c3d17410d26fbd66800206200b31b680f609f82a. All ZIP CRC and manifest integrity checks passed.

Extract group files from both checkpoint volumes under V156; preserve principal manifest. Historical V143 and earlier sources plus V155 sum/ledger required. Run python consolidate156.py --out final, repeat -O and compare three files. Local hashes bind bytes, not independent correctness proof. Only report published; full evidence local. No background execution.
