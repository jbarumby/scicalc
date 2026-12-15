# V186-R4A — corrected exact core

Base V186-R3, 8e326bb9dc37d57e4eb18b35e3aa4292f8893b9a. Do not use the Z.ai R4 pivot-to-eigenvalue inequality. LDL positive pivots certify definiteness, not an eigenvalue floor.

For unit lower triangular L, backward/forward absolute triangular recurrences with rational outward rounding bound ||L^-1||_1 <= C and ||L^-1||_inf <= B. Hence LL^T >= (BC)^-1 I. This replaces the unsafe spectral step.

Alternative: enclose W=L^-1 P L^-T by two triangular substitutions; choose d_i=W_ii.lower-sum_{j!=i}abs_upper(W_ij), u_i=W_ii.upper+sum_{j!=i}abs_upper(W_ij). If all d_i>0, then L diag(d) L^T <= P <= L diag(u) L^T. R3 verifies the lower residual independently. A negative diagonal upper bound of Q-C^T Du^-1 C refutes the target transfer inequality, not global RH.

Run python NUMERIA_P93V186R4A/certified_majorant.py input.json (R1/R2 format). Exact rational reference path, not an Arb dense production implementation. Local tests: 256 exact point comparisons (112 certified, 144 refuted), 128 3x3 spectral controls and 8 interval corners; original counterexample rejected. Two distinct deterministic R4 benchmark inputs (40+10, well seed 5675 and tight seed 2741) newly certified with exact rational witnesses. No original R4 witnesses saved in compact JSON. No Arb re-run: python-flint unavailable in the local audit environment. This branch publishes only the tested exact core, not the full corrected local Arb source. L2/L3, historical assembly, head650_release, crossing_certified and RH_certified remain open/false. SHA256 of tested core: d670fde148918da6878b9882780907ffff4c3b371bc508496edf61bfc21798ce.
