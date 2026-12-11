# NUMERIA P93–V181 — Band 1 panels 115–121

All 21 groups (1008 GL144 nodes, both parities) over [816,928] assembled with unchanged V143 direct kernel at 768 fractional bits. V180 manifest 30/30 and V143 sources 13/13 verified. Two batch calls timed out, preserving nine then sixteen completed groups; third call completed remaining five. Exact lattice addition in diag(R,I) coordinates C=R^T B. Three output files byte-identical in normal and -O; eight tests passed each mode.

New max widths C even/odd 8.697384755024469e-122 / 5.362866080385433e-124; D 3.7028968588564974e-133 / 3.737191952333756e-133. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 1.0453993642207178e-132 / 1.0498291776114909e-132. Widths are not total certification errors.

243 assembled, 95 analytic and 6 localized conditional omissions, 5 pending (720 nodes), 344/349 treated. Bands 2–6 complete. Band 1 pending 110–114. Next panel 114. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false; crossing_certified=false. No new CI or main changes.

Prior ledger eb131ec13c315ad396d0cc5941dc0825369e4cd234eb71e68607dd453cf73501; prior sum 768493de5f8493f6d785077df0b49c7e12a28c53e21e82586af6c39fd0fe8cce. New ledger 9cb8bd31dd887b1b2ebc10cf6051b93dd449d63bfb05510f33cd26d1e026b756; sum c7366c8b9c6faab710cdf55b26ff974e02e4b71b8a40778d07a08d6e15418a71; incremental contribution e336ff087ea03aaa4ca05a7c257e620d84b7b36c2e1e7004630b1f36ff580a3f.

Principal ZIP NUMERIA_P93V181_BANDA1_PARCIAL.zip SHA256 f668861ed876abd3c18b17da689dd920a86f5907a684b3873f41f6fb71a466fd, 24064743 bytes, 36 manifest entries. Checkpoints 115–117 SHA256 e5b2a02fa9c3e31f969ffb19a6191209780e7f230f189eb464b645d2e502cdef; 118–120 SHA256 a7ae72cc54093a4a3346e7960ad16391261cbacebfd733e828d18ad663585825; 121 SHA256 e5893c78fc11ef0f8905f2202c130f2dd4bea893cfdbfbadd30e39b4d050f88d. All four ZIP CRC and member SHA256 checks passed.

Extract all three checkpoint volumes under V181; verify individual manifests separately and preserve principal manifest. Historical V143 and earlier inputs plus V180 sum/ledger required. Run python consolidate181.py --out final and python -O consolidate181.py --out final-O; compare three files and run test_v181.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; report only published.
