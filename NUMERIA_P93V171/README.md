# NUMERIA P93–V171 — Band 2 panels 170–174

All 15 groups (720 GL144 nodes, both parities) over [1680,1760] assembled with unchanged V143 direct kernel at 768 fractional bits. V170 manifest 30/30 and V143 source list 13/13 verified after restoring archived dependencies. Initial attempt failed because V132/inputs/V121/audit.json was absent; restored V132 from archived ZIP, all 16 manifest entries verified, then reran. First time-limited batch preserved eight groups; retry completed seven. Exact lattice addition in diag(R,I) coordinates C=R^T B. Three output files byte-identical in normal and -O; eight tests passed each mode.

New max widths C even/odd 1.7352312428909392e-122 / 1.1714260580392271e-124; D 1.896590636301128e-134 / 1.8977029610811606e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 2.519367861739151e-133 / 2.5214040776341707e-133. Widths are not total certification errors.

189 assembled, 95 analytic and 6 localized conditional omissions, 59 pending (8496 nodes), 290/349 treated. Band 2 pending 127–169 except 150 (42); band 1 pending 110–126 (17). Bands 3–6 complete. Next panel 169. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false. No new CI or main changes.

Prior ledger 1b884e4f5b4999b525cb0ac2f8b1f901f41ae0126b8bd02b75f253d3fa6d9ac6; prior sum d1d04a0aca7ebfb3bfcb172cd65681091f7a07ef60c861b4100922cb95bcb7a5. New ledger 0081aec9ac2177e48e31038ffc6650311e6288d9691ba87d5e5cce204023bcf0; sum b99b4087bb05acef35368e9d577f9a49d43bc8d58d4ca72a75d812d7e972bbce; incremental contribution 093a1b19c7b0ee72520e7f1938f0d80bfefb530815190098380300fe7443e923.

Principal ZIP NUMERIA_P93V171_BANDA2_PARCIAL.zip SHA256 1ab4f40fdc535ae7e44073b90e632cd574967454f0cbbbd36c0363d9a0fea332, 23991022 bytes, 31 manifest entries. Checkpoints 170–172 SHA256 8d0c7c89ed136b994d6b5e247f26b7ce4780c174a8045c6cdd96527e871851cd; 173–174 SHA256 e48cebd79bd47ad9b53f7403df3c81779e20cfa0406213e5b170f86947f8f880. All three ZIP CRC and member SHA256 checks passed.

Extract both checkpoint volumes under V171; verify individual manifests and preserve principal manifest. Historical V143 and earlier inputs plus V170 sum/ledger required. Run python consolidate171.py --out final and python -O consolidate171.py --out final-O; compare three files and run test_v171.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; report only published. No background execution.
