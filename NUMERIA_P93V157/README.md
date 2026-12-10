# NUMERIA P93–V157 — Band3 panels 243–247

Executed all 720 GL144 nodes over [2848,2928], both parities, 15 groups of 48 nodes, 768 fractional bits. V156 manifest 30/30 and V143 sources 13/13 verified. Same V143 direct assembler and transform. First batch exceeded tool timeout; 12 completed groups were preserved by the time the workers stopped, and remaining three completed on retry. Exact interval addition in coordinates diag(R,I), C=R^T B. Normal/-O consolidation byte identical for all three files; eight tests passed each mode. No new independent integrand replay.

New max widths C even/odd 1.2554262187420843e-122 / 8.937009985804716e-125; D 6.187520305552716e-135 / 6.189649096579065e-135. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 8.84123502984961e-134 / 8.848741569777615e-134. Widths are not total certification errors.

116 assembled, 95 analytic and 6 localized conditional omissions, 132 pending (19008 nodes), 217/349 treated. Band3 pending 190..242 (53). Pending by band 0..6: 0,17,62,53,0,0,0. Bands4–6 fully assembled. Omission debit <1e-8 unchanged, beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison or Schur gate. head650_release=false. No new CI, main unchanged. Next panel242.

Prior ledger 26422750ebe0bc64a38d8eee981897c0d2f556c815dda4de0562834c5a9d9f26; prior sum 23cd0390dea0cb7292fbaabe03a5fb876dde7c73a9748615b2a045a365aacc0e. New ledger d53c419a284134d51154dbd5a6fc0a6338aa933d7797ec1494c452c7e8c40947; sum bc455f922807acdb4cfc6f070115da1a27b5690235dc226a4e9dd5dacb8f9b5c; new contribution 3f1ef9979c42aebca500ddc023a1b3e8dea5b2077b7e539de6fdce2ee6b5ca07.

Principal local ZIP NUMERIA_P93V157_BANDA3_PARCIAL.zip SHA256 b832fad260b4d19aadd8c583768c8395c6c76c1aa67dea7b9c264ff95ee4fe09, 30 manifest entries verified, 23972917 bytes. Checkpoint volumes 243–245 SHA256 f377946273e77be56b96e56bf93fe508610d49f2972bfbbfa442c38eaca97b9d; 246–247 SHA256 fb535641463a21588cf17f2f11cf0d5c9b3f4278df20ead8507eb653bd6e12cc. ZIP CRC and manifest integrity checked.

Extract group files from both checkpoint volumes under V157; preserve principal manifest. Historical V143 and earlier sources plus V156 sum/ledger required. Run python consolidate157.py --out final, repeat -O and compare three files. Local hashes bind bytes, not independent correctness proof. Only report published; full evidence local. No background execution.
