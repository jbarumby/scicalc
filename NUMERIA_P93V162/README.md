# NUMERIA P93–V162 — Band3 panels 218–222

Executed all 720 GL144 nodes, both parities, 15 groups of 48 nodes, 768 fractional bits. V161 manifest 30/30 and V143 sources 13/13 verified. Same V143 direct assembler and transform. First batch timed out after eight groups; remaining seven completed on retry. Exact interval addition in coordinates diag(R,I), C=R^T B. Normal/-O consolidation byte identical for three output files; eight tests each passed. No new independent integrand replay.

New max widths C even/odd 1.330332185729388e-122 / 9.492509350050933e-125; D 8.462227970291446e-135 / 8.469857938612133e-135. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 1.2553834056596186e-133 / 1.2564362155561607e-133. Widths are not total certification errors.

141 assembled, 95 analytic and 6 localized conditional omissions, 107 pending (15408 nodes), 242/349 treated. Band3 pending 190..217 (28). Pending by band 0..6: 0,17,62,28,0,0,0. Bands4–6 fully assembled. Omission debit <1e-8 unchanged, beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison or Schur gate. head650_release=false. No new CI, main unchanged. Next panel217.

Prior ledger c19109caee7e41074858dd7b8ed9e019761b2ce38dec9f676240cc2d5bfb5cd4; prior sum b4b0fd30f337f1cc03951e240328b7065060d49d546f1ffa370b168279a0088a. New ledger 171d1e70ad09c91d93eead5ea5f94f4d7210c03b1c8b82d6f79ccf6c02f7765b; sum 4905b8bd7cc7aa64bb96af25171dc7d067a601ae9e9c0b58337b1480bf0be54b; new contribution 43112f10708c0e24433d9a0a0404e786227adc4a05c02c73a4eddc8cd331d75c.

Principal ZIP NUMERIA_P93V162_BANDA3_PARCIAL.zip SHA256 654501c720a8ceb77cad82fd154eddf6cff347a427551956f267a3b7d894da75, 30 manifest entries, 23935801 bytes. Checkpoint volumes 218–220 SHA256 cd1ff7fbc875c72f9aa56fedfa1945b3d63bd03f938f825f7ba6249829378eff; 221–222 SHA256 4d7381c368e1aa43fb253755f1aa912709972f81126bfe82533c4ef73da41f3e. ZIP CRC and manifest integrity verified.

Extract group files from both checkpoint volumes under V162; preserve principal manifest. Historical V143 and earlier sources plus V161 sum/ledger required. Run python consolidate162.py --out final, repeat -O and compare three files. Local hashes bind bytes, not independent correctness proof. Full evidence local; report published separately. No background execution.
