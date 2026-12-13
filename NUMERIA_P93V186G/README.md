# NUMERIA V186-G — Original R direct inclusion

Based on V186-F bc6e91ec01f50b61ee6ca99cbce8bbaa93e9ec50. Original R, V116 geometry, V122 head report, V97 source and V182 accumulated blocks authenticated. V186-C/E package SHA-256 and 61 manifest entries verified. Reused (not regenerated) exact dense head from V186-C, checked its pinned digest. Added C_o and D_o for panels 103–108 from V186-E at directed lattice 2^-768; all transpose pairs of D_o overlap, unequal endpoints in 1210/1225 even and 1215/1225 odd, conservative symmetric hull. Initial literal symmetry gate failed and was corrected. Retained exact budget e=2/10^29+1/10^11+1/10^214, without the localized omission debit.

At h exactly 100000101/100000000 times the V186-C h, the full-head residual certificate passed both parities:

| Parity | h conditional | Schur sufficient lower bound |
|---|---:|---:|
| even | 7.714310973973023e-113 | 0.00013653172830576632 |
| odd | 2.3601800791251717e-108 | 0.000011776652262211353 |

The old even witness passed. The old odd witness was inconclusive; a new numerical proposal passed and both witnesses were independently revalidated in Python -O using integer arithmetic without NumPy. This is not an optimal search or controlled A/B/C comparison. Sum of squares of original R's 187578 triangular coefficients per parity reproduced nu=||R||_F^2 exactly (approximately 1.287704116855747e112 and 4.2096406489343905e107); both <1e114. This verifies the original-R norm premise of V186-F's analytic omissions estimate, not the entire analytic identity.

Local ZIP NUMERIA_P93V186G_INCLUSAO_R_ORIGINAL.zip, SHA-256 357245319e78d3e60e371c94c256f320b7443c3f7acb7e9526e304ec626afa5f, 13/13 manifest entries. Contains verifier, old/new witnesses and exact rational results. Large historical archives and dense regenerated head are prerequisites, not included. No new panel comparisons; 56/248 and 285/711 remain, 20 panels 167–186 await historical cotejo. All global and release flags remain false. Main and V186-F branches unchanged.
