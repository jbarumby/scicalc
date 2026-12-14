# V186-R1 — Transfer in the physical metric

For common invertible T=diag(R,I), D=M_cert-M_rec=T* E T, and G_phys=T*diag(I,G)T, the condition D<=delta G_phys is equivalent to E<=delta diag(I,G). Different factors require exact coordinate transport. Identity of assembly cannot be inferred from interval overlap.

For E=[[A,C],[C*,B]], set P=delta I-A and Q=delta G-B. If P>=pI, Q>=tI, p,t>=0 and ||C||²<=k<=pt, then the residual is positive semidefinite by the scalar quadratic-form bound. The verifier uses directed Gershgorin bounds for P,Q,G and min(norm1(C)*normInf(C), normF(C)^2) for k. The transferred floor is h-delta conditional on certified historical assembly and a common metric. Real symmetric interval inputs only; exact rational endpoints. Sufficient, not necessary.

Run python verify_physical_transfer.py --selftest (also -O), or python verify_physical_transfer.py example.json. 12 synthetic checks passed locally in both modes. The production V108/V182/V116/V122/V97 and six panel checkpoints are still missing locally; the original V186-Q patch has not been applied. No L2/L3 or global gate promotion. SHA256 of tested script: 684a28aba3207e639bfefa42f888d3229b8da20652bd089b55575e064bed1cd3.
