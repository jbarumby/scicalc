# NUMERIA P93–V170 — Band 2 panels 175–179

All 15 groups (720 GL144 nodes, both parities) over [1760,1840] assembled using unchanged V143 direct kernel at 768 fractional bits. V169 manifest 30/30 and V143 sources 13/13 verified. Three batch calls timed out; completed groups preserved; fourth call completed. Exact lattice sum in diag(R,I) coordinates C=R^T B. Three output files byte-identical under normal Python and -O; eight tests passed each mode.

New maximum widths C even/odd 1.5755613310913525e-122 / 1.0948349913889825e-124; D 1.7153854179831713e-134 / 1.7159254911227367e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 2.3297087981090382e-133 / 2.331633781526055e-133. Widths are not total certification errors.

184 assembled, 95 analytic and 6 localized conditional omissions, 64 pending (9216 nodes), 285/349 treated. Band 2 pending 127–174 except 150 (47); band 1 pending 110–126 (17). Bands 3–6 remain complete. Next panel 174. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false. No new CI or main changes.

Prior ledger ff96b82b51085e571f7bb6e2b7adeb76605a818eeeb4e9852f94f86d782d00ed; prior sum 34351470aaae60d81f660b332a29a829e83ed1ad6572b48a0777372a94d73136. New ledger 1b884e4f5b4999b525cb0ac2f8b1f901f41ae0126b8bd02b75f253d3fa6d9ac6; sum d1d04a0aca7ebfb3bfcb172cd65681091f7a07ef60c861b4100922cb95bcb7a5; incremental contribution e36bce786c5a46a9e352e240f89d2424b91fd3cf88ddb35a11ce1451a963a33b.

Principal ZIP NUMERIA_P93V170_BANDA2_PARCIAL.zip SHA256 27926518e7d77ce88adb706d196ecc51495592d4b519cb676264463d3860400d, 23981451 bytes, 30 manifest entries. Checkpoints 175–177 SHA256 7d37e3ddf3cf4396a752f51c27feb563fea15959e1bfa3e0d82edf7c961e0d0f; 178–179 SHA256 f9084838c4aba0647da5b96b593811fb28c5d7f165a8a45552ae5329d1266483. All three ZIP CRC and member SHA256 checks passed.

Extract both checkpoint volumes under V170; verify their individual manifests and preserve principal manifest. Historical V143 and earlier inputs plus V169 sum/ledger required. Run python consolidate170.py --out final and python -O consolidate170.py --out final-O; compare all three files and run test_v170.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; only report published. No background execution.
