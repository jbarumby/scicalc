# NUMERIA P93–V145 — Partial band 4

Executed panels 307..315, frequencies [3856,4000], 1296 GL144 abscissas, both parities, 768 fractional bits, 27 groups of 48 nodes. Used unchanged V143 direct.py (SHA256 b43aa1b4dd11b2fec39a72c54858ca4457b1261b22778463d305799965aa5a47) and transform, wrapper restricts band4 (253..315). V144 manifest 66/66 passed. Exact consolidation of new groups with authenticated V144 sum and ledger; checked group logs/hashes, dimensions, interval encoding, symmetry, widths and disjoint coverage. Normal/-O consolidation identical; eight tests passed each mode. No new independent optimized integrand replay. No new CI.

New widths C even/odd 2.2888043025439434e-122 / 1.7084122379274224e-124; D 5.921332611239753e-135 / 5.924924444872795e-135. Accumulated C widths 6.775700770887966e-79 / 4.701659613659123e-81; D 2.9982163870597164e-134 / 3.001336578118583e-134.

52 assembled, 95 analytic conditional omissions, six localized conditional omissions, 196 pending (28224 nodes), 153/349 treated. Pending by zero-based band: 1:17, 2:62, 3:63, 4:54 (253..306). Bands 5 and 6 fully assembled. Omission budget <1e-8 unchanged, beta bridge separate. No final edge/pole/reserve/scalar, candidate comparison, or Schur gate. head650_release=false; no RH or crossing claim. No main changes. Next panel306.

Prior ledger SHA256 1ae32036c889533006671a936b37349804436676de2480658021aed256d03fc5; prior sum c994e26ffd1568248fb529ce806d1b2a1fb3787fbf2e5c31810949d7aa09e381. New ledger 3ab1fd0726642a6a22f75de37b136d3d85eff76743e3cba58b2a3adb8509ef5f; sum 9833b59e292e3400b6e97d3eba9d0bdcd944c9f6bf2c1b1b0993a17d12f0376a; partial band4 9609ffea387d21c84982603517e127aad28d3a5d8e83113bc6c699ed768e47f3.

Local principal ZIP NUMERIA_P93V145_BANDA4_PARCIAL.zip SHA256 67f029ccb95c21565eb0cd0e5831edbb06e3a008c7f7b937964ad3c153744b02, 41 manifest entries verified, 23956418 bytes. Three checkpoint archives, 9 group files each, integrity and SHA256 checks passed:
- 307–309: efd6a723e50a408a2330b57b015326ff4913d214c744704d6dc41bdc2e4c123c
- 310–312: abf10eb80c3147da4beb4ba5839da43f16ee5f7a553b336335717995e022fd42
- 313–315: 58cafe7630de58f63f4f83c6a4efc87832577c8d798909bb01109194a93bf312

Replay requires historical dependencies plus three checkpoint archives; extract group files under V145 and run consolidate145.py --out final. Group hashes are local execution evidence, not independent integrand proof. Only report published; matrices and full code local. No background work.
