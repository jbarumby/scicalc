# NUMERIA P93–V128 — Panel 332, independent regular/directional assembly

Panel [4250,4256], band 6, 144 GL nodes, 768-bit fixed-point directed intervals with MPFR. B=612x50, D=50x50, both parities. Used authenticated V123 GL144, V124 raw symbol, V125 source Bessels, V126 rational weights and Hilbert errors, V97 historical Gram and V116 J. Bessel responses on the 144 panel nodes and Q600 moment responses recomputed; V118 candidate blocks not used as input. 

B = sum W(s-beta) a0 v^T, D = sum W(s-beta) vv^T, a0=[Legendre600,u], v=f-Ju. Products accumulated with exact integer midpoint products and outward radius bound |mx|ry+|my|rx+rxry per node, then rounded outward on 2^-768 grid. D symmetrized by intersection.

Widths B,D strictly below 3e-136 for every exported entry. Frobenius bounds ||B||_F<57/1000 and ||D||_F<24/1000, both parities. Approximate maximum widths: even B=1.999989288964915e-136, D=2.0854727580790526e-136; odd B=2.001391656092406e-136, D=2.0870939763457976e-136. Normal and -O replays identical, 3/3 tests in each mode, 15/15 manifest verified.

Local artifacts (not uploaded in this commit):
- panel332.json SHA256 1a5fe668505c14624fd85b204a70f73e6885983ff37faa6d293cd7c23612d9b6
- assemble_panel.py SHA256 ee387693e7424bc4e7a2466469dfd68ef1ca3a19e5115c746ade4c42cdf25205
- NUMERIA_P93V128_PAINEL332.zip includes full panel, source, dependencies, manifest and logs.

Important limitation: beta is the exact historical global maximum (directional_operator_error_exact / regular_operator_error_exact), used only in band 6. V124 identifies band 6 as analytic maximum; the individual historical Arb endpoint has not been independently authenticated. Do not substitute the maximum across other bands while holding the archived old block fixed: the difference is not generally PSD. Need historical individual beta or rigorous perturbation bridge. No edge, reserve, pole or scalar final terms included here. V127 omission budget for 78 panels still conditional on historical operator assumptions; one of remaining 271 panels evaluated, 270 remain. This is evidence of the assembly path, not full quadrature replay.

head650_release=false; candidate_quadrature_replayed=false; crossing_certified=false; RH_certified=false.
