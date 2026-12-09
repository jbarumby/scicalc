# NUMERIA P93–V134 — Batch assembly and exact interval checkpoints

Two additional real panels computed with V133: 93 [480,496], 94 [496,500], band 0, both parities, 144 GL144 nodes per panel, 768-bit directed intervals, B 612x50, D 50x50. Panel 93 completed using the new batch runner b0-00 with eight pinned V133 code files; a second invocation reused the validated checkpoint without recomputation. Panel 94 was run directly with the original V133 assembler. No optimized matrix replay of the two new panels was performed.

Consolidated exactly the five regular/directional panel interval matrices 93,94,95,150,332. Normal and optimized consolidation outputs byte-identical. Approx maximum accumulated widths: B even 6.40188059293317e-135, D even 6.793183829219572e-135, B odd 6.412406579330336e-135, D odd 6.808455833645791e-135. 12 tests passed in each mode, including rejection of duplicate panels, tampered hashes, incorrect beta or source identity, invalid flags, reversed intervals, duplicate JSON keys, asymmetric D, unexpected batches, missing panel for receipt, incomplete coverage.

Immutable execution plan partitions 252 panels after 94 into 33 batches of at most 8 panels, each wholly in one band. First batch b0-00 completed. Remaining 32 batches, 251 panels / 36144 nodes. Counts by band: 0,31,62,63,63,16,16. 93-panel omission prefix V131 through 480 is conditional on charging its rigorous debit; first band is covered under this premise. No edge, reserve, pole or scalar terms included.

Local artifact NUMERIA_P93V134_LOTES_CHECKPOINTS.zip (19 members, 18/18 SHA256 manifest verified, ZIP integrity passed) SHA256 6f7342bb4b4104f51f96e4d27eeee763cc9d1ac0faf1b36c228656d6e3400117.
Key local hashes:
- panel93.json 5f7f3af39ac19cb3e3aed351403668a32a51a34aea1e9783158a10b80e79ab99
- panel94.json df73707956dad16c79f1fa30c4637b39bc138cbba63ec0f2903ac3df396aa7b0
- consolidate.py 597b4905958634c006102f91b5ffaaa4ee83cbd3fc92989cc5711dd1fcbe3622
- collect.py 0c30b86a0bf155e06ab98740932618d4af00090049541a54b75d4cd888fe3f32
- run_batch.py eebc6a7b1a33e8ceda000717a6fcecc14fbbe9092bf2faaa923bcfc8bae62853
- execution-plan.json ce5e09d697ce33f15bf60364c174bfa2bfd200390444b46aa92e7141b2b6b215
- final/ledger.json 3631f7375496279ad7713fcfc7f48d23eca2c99f5f5574da52778f7837036ce3
- final/sum.json.gz 0da7f0875ea43d7ee186c9005ef303962991e4e66f3fadca34bccc91d3824713

The ZIP, source scripts and matrices are local, not uploaded by this commit. V133 and authenticated historical inputs are external dependencies. Batch receipts bind outputs to local execution records, not independently authenticated third-party calculations. Absolute receipt paths require controlled reexecution if relocated. Coverage gate is not a certificate of integrand correctness or final Schur stability. No new CI or work running in background. Main unchanged. head650_release=false; candidate_quadrature_replayed=false; crossing_certified=false; RH_certified=false.
