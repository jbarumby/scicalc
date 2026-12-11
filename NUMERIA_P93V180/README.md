# NUMERIA P93–V180 — Band 1 panels 122–126

All 15 groups (720 GL144 nodes, both parities) over [928,1000] assembled with unchanged V143 direct kernel at 768 fractional bits. V179 manifest 36/36 and V143 sources 13/13 verified. Initial batch interrupted after nine completed groups; retry completed remaining six, but combined consolidation was interrupted. Separate consolidation succeeded. Exact lattice addition in diag(R,I) coordinates C=R^T B. Three outputs byte-identical under normal Python and -O; eight tests passed each mode.

New max widths C even/odd 3.3854316215711344e-122 / 2.111610625576871e-124; D 9.168747835604472e-134 / 9.197629939605327e-134. Total C 6.775700770887966e-79 / 4.701659613659123e-81; D 6.75109678335068e-133 / 6.761099823781153e-133. Widths are not total certification errors.

236 assembled, 95 analytic and 6 localized conditional omissions, 12 pending (1728 nodes), 337/349 treated. Bands 2–6 complete. Band 1 pending 110–121. Next panel 121. Omission debit <1e-8 unchanged; beta bridge separate. Final edge/pole/reserve/scalar, candidate comparison, independent integrand replay and Schur gate pending. head650_release=false; RH_certified=false; crossing_certified=false. No new CI or main changes.

Prior ledger 572988c71916d017006edb6db89c2895d6bdd39f944c9337b6062cdfd7798c06; prior sum e97147a16ab9a1e66d7786423fabbf0c36593ebf0059884418bfd05c6631938e. New ledger eb131ec13c315ad396d0cc5941dc0825369e4cd234eb71e68607dd453cf73501; sum 768493de5f8493f6d785077df0b49c7e12a28c53e21e82586af6c39fd0fe8cce; incremental contribution 7cdbfc96d1667f89e5261083f77c5a60ae5a8c101f11bbe20530a931bb650269.

Principal ZIP NUMERIA_P93V180_BANDA1_PARCIAL.zip SHA256 cc80d12059c4e296539d3110c53bf3e38e4f3116c44cf247e656fdc61d0169d0, 24021108 bytes, 30 manifest entries. Checkpoints 122–124 SHA256 5bd3e84333f3ffbb1075878ce5adf970a1b2059e4c56e369a77a6d09bafc8bf9; 125–126 SHA256 075771c9e07c8804f09b2e74a52dd506387f2b52a7c9ad17fe6a96b1bd72185e. All three ZIP CRC and member SHA256 checks passed.

Extract both checkpoint volumes under V180; verify individual manifests separately and preserve principal manifest. Historical V143 and earlier inputs plus V179 sum/ledger required. Run python consolidate180.py --out final and python -O consolidate180.py --out final-O; compare three files and run test_v180.py in both modes. Hashes authenticate bytes, not independent mathematical correctness. Full evidence local; report only published.
