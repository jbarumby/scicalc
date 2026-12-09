# NUMERIA P93–V143 — Last GL144 band

Executed panels 333–348 [4256,4500], all 2304 GL144 nodes, both parities, 768-bit lattice, fixed 600 localization, individual historical beta. Panel332 [4250,4256] previously present in V142; band6 now has 17/17 discrete panel coverage. Generalized V142 direct preconditioned assembler to groups of 24 positive GL nodes and their symmetric partners. 48 groups completed with up to four parallel processes. Panel348 group0 repeated under python -O, byte identical. V142 manifest 25/25 verified, original sum and ledger authenticated, exact interval endpoint addition retains previous 11 assembled panels and 101 conditional omissions. Checks: hashes from execution logs, source R, panel/group/parity identity, shapes, ordered canonical endpoints, D symmetry, declared widths, no overlap or missing coverage. Normal/-O consolidation byte identical, 8 tests each passed. Not a full independent optimized integrand replay.

Last16 sum max widths C even 4.473013706855794e-122, odd 3.412271557323672e-124; D even 7.988870994109005e-135, odd 7.993879799286136e-135. Accumulated max widths C even 6.775700770887966e-79, odd 4.701659613659123e-81; D even 1.478205484470128e-134, odd 1.4802335644791456e-134.

Coverage 27 assembled, 95 analytic conditional omissions, 6 localized conditional omissions, 221 pending (31824 nodes). Pending by zero-based band: 1:17, 2:62, 3:63, 4:63, 5:16. Band0 conditionally covered; band6 computed. Omission debit <1e-8 unchanged, beta bridge separate. No edge/pole/reserve/scalar or final Schur gate. No new CI, main unchanged, no background execution. head650_release=false; candidate_quadrature_replayed=false; crossing_certified=false; RH_certified=false.

Principal local ZIP NUMERIA_P93V143_PAINEIS_FINAIS.zip SHA256 a693b5601f2bf46116b94a1866c6f3e8874a4e47093003e6a7ae34b7799c8f08, 64 manifest entries and ZIP integrity verified. ledger.json 06e22bbeeb957c43a4cc48df4310bdd9a5859cdf8d55b8cc8ff98a04e5dcdf7a; sum-CD.json.gz cd8ed27034517c5fe9ba9fe407ad42513be919a97f9dad4c5626afd7e8097a7a; last16-CD.json.gz f98b64131c7187b43df3cd7a7224b67fd6852f5eeb84c63e453b959abc08a208. direct.py b43aa1b4dd11b2fec39a72c54858ca4457b1261b22778463d305799965aa5a47; consolidate143.py 414a7a5e9b7984125f4bbf56a2f1b7297a36d9dc467795063eed1f714ffe6154.

Four separate local checkpoint archives, 12 group files each with verified SHA256SUMS and ZIP integrity:
- 333–336: bffb2186fd68e367136a733fdc82b4351dacc4d1de8fbfd4ee84ac288f0e0207
- 337–340: 305292de6fb28822ebf2977c2c43efba7ac75465aee50c458e61f89ba70d030f
- 341–344: a52a08fbd2f77a1a0e6ce9ffc1367ff7cfd900e1d9556c8ceb87e30588b34aee
- 345–348: 4dd3531de8bef730f4ca3c75bca20474a41a33fd976b46a6a34174aab3d231b6

Principal ZIP includes code, logs, ledger and sums; group archives separately required for full consolidation replay along with historical dependencies. Only this report published in GitHub; complete evidence local. Group hashes bind output bytes, not independent execution proof.
