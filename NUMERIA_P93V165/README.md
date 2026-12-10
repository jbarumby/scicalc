# NUMERIA P93–V165 — Band3 panels 203–207

Executed all 720 GL144 nodes over [2208,2288], both parities, 15 groups of 48 nodes, 768 fractional bits. V164 manifest 30/30 and V143 sources 13/13 verified. Same V143 direct assembler and transform. First batch timed out after eight completed groups; remaining seven completed on retry. Exact interval addition in coordinates diag(R,I), C=R^T B. Normal/-O consolidation byte identical for all three files; eight tests passed each mode. No new independent integrand replay.

New maximum widths C even/odd 1.3317196267961768e-122 / 9.520066691946375e-125; D 1.048580672635101e-134 / 1.0492481310588721e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 1.5483186491846572e-133 / 1.5495858129383142e-133. Widths are not total certification errors.

156 assembled, 95 analytic and 6 localized conditional omissions, 92 pending (13248 nodes), 257/349 treated. Band3 pending 190..202 (13). Pending by band 0..6: 0,17,62,13,0,0,0. Bands4–6 fully assembled. Omission debit <1e-8 unchanged, beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison or Schur gate. head650_release=false. No new CI, main unchanged. Next panel202.

Prior ledger e97d88c96881e995ad910cfa53595f053a52e4cc13261214d80f52ee4144d43b; prior sum 67ce2c043ef43f7edcdf74228dc77128d1f176d10f082a93318f79819edb6cf4. New ledger 4646e0220b3f09cd34e569942dbfd9a9ee20cfa4653a29315f1753ff545e8c83; sum 9ce5b63d4d945b845c5b77180b0721fc9f0e39f9503f3be122e69691dd461e0d; new contribution 0faffa31eb658a4d6c20ac50ad85dd607301e75838ef5c5ee1e0a77ca7ffdc20.

Principal ZIP NUMERIA_P93V165_BANDA3_PARCIAL.zip SHA256 90f2f39c01984eb6c5eabe24e3fb21c6f91ae6c8acd6554f517526a2b3baba2c, 23970155 bytes, 30 manifest entries verified. Checkpoint volumes 203–205 SHA256 f644f4dbaf881df393955e771475b47017bdad35c7e904b02bfdfb0dbcb95e46; 206–207 SHA256 b086337bc3b7fc163e83a010dbd05ebae446471148e98bde5f211aac752df9c9. ZIP CRC and manifest integrity verified.

Extract group files from both checkpoint volumes under V165; preserve principal manifest. Historical V143 and earlier sources plus V164 sum/ledger required. Run python consolidate165.py --out final, repeat -O and compare three files. Local hashes bind bytes, not independent correctness proof. Full evidence local; only report published. No background execution.
