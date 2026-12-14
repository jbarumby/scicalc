# V186-R2 — Residual Schur transfer

For common invertible T=diag(R,I), E=T^(-*) (M_cert-M_rec) T^(-1), physical metric T*diag(I,G)T. Let P=delta I-A, Q=delta G-B, E=[[A,C],[C*,B]]. Certify G>0, P>=pI with p>0. For any exact rational proposal X, Z=C-PX, the identity Q-C*P^-1 C=Q-X*C-Z*X-Z*P^-1 Z gives the lower bound K=Q-X*C-Z*X-Z*Z/p. If K>=0, E<=delta diag(I,G), and M_rec >= (h-delta) G_phys conditional on the prior certified h and authenticated operator difference. No inverse calculated. The implementation is real symmetric only; rational endpoints, interval LDL and Gershgorin. A pivot diagnostic is not an eigenvalue bound.

Run:
    python NUMERIA_P93V186R2/verify_schur_transfer.py --selftest
    python -O NUMERIA_P93V186R2/verify_schur_transfer.py --selftest
    python NUMERIA_P93V186R2/audit_examples.py

16/16 synthetic regression checks, 256 deterministic point cases (65 accepted, independently PSD by all principal minors), and 16 interval corners checked. Normal and optimized output identical locally. No performance benchmark at n=612,m=50; Fraction implementation may be expensive. Production V108/V182/V116/V122/V97 and six checkpoints and original V186-Q patch still unavailable. No global gate promotion. Tested script SHA256: 52c97b22bb91003b2f2189aaea92c05a6f65abfed4e821f1f899e028bbf795d0.
