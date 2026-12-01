# V76 — conditional local width stability

Keep the V71 rational width a, 1.416606<a<1.416607, log(17)<2a<log(19). Let b=ra, 1<=r<=1.01. Rational checks show 2b<log(19). No new prime power is activated. No numerical checkpoint transfer between widths is asserted.

## Retained high-frequency slack

Use Ff(t)=integral f(x)exp(itx)dx and dω=dt/(2π). Set R=10^20 and E_R(f)=integral over |t|>R of |Ff(t)|² dω. Reopen the V75 minorant proof, rather than deduce a high-frequency bound from M>=mI alone. On |t|>Omega=10^7, the original edge split charges kappa*(1+1/eta) to absorb the high-frequency part of the 17 displacement. Deficits end before Omega. Retain the remaining s10(t)-kappa*(1+1/eta) above R, where Binet bounds it below by log(R/(2*pi))-2/R²-1/(3R)-mass10-2-kappa*(1+1/eta)>26. Thus W_a(f)>=<M_a f,f>+26 E_R(f). Exact rational check yields displayed lower bound 29.94750887696949.

## Dilation and perturbation

The unitary U_r f(x)=r^(-1/2) f(x/r) preserves parity and transforms Ff to sqrt(r)Ff(rt). With change of variable, the exact archimedean and all eleven prime symbols are evaluated at t/r. Test/form domains are preserved. For x=1/4 and y=|t|/2>0, differentiating the digamma series gives the derivative in log y of Re psi(x+iy) as sum g_y(n+x), g_y(u)=2uy²/(u²+y²)². This is positive, unimodal, has integral 1 on (0,infinity), and is at most 1/(2u)<=2 for u>=1/4. The integral over each adjacent sampling interval bounds the smaller endpoint; sum of these minima is the sum of all sampled values minus their largest. Thus the derivative is <=3. Loss <=3 log r<=3(r-1), also at t=0 by continuity.

The full prime amplitude sum is <13, log17<3. The cosine difference is bounded by min(2,|t| log(q)(1-1/r)), so prime loss <=39R(r-1) below R and <=26 above R. The retained high surplus absorbs the latter.

In parity p the pole transported to a is 2(-1)^p w_r w_r*, w_r(x)=sqrt(r) exp(rx/2). Norm squared=2sinh(ra)<exp(3/2)<5, and ||w'_r||<5/4 ||w_r|| because 1/(2r)+a/2<5/4. Operator derivative norm <25. Both parities therefore lose at most 25(r-1).

## Conclusion

W_b(U_r f)>=<M_a f,f>-K(r-1)||f||², K=39*10^20+28. If BOTH complete V71 heads have certified common alpha>0 and V75 bridge holds, m=(256000000/256032001)*min(alpha,.569999999999) is a lower floor of M_a. Put h=min(.01,m/(2K)) and b=a(1+h). Then W_b>=m/2 I. This is conditional: no partial prefix can supply alpha, the scalar script does not authenticate alpha, and the functional proof is not formalized by these tests. For hypothetical alpha=1e-80 the width increment is only about 1.816e-102; no crossing of 19 and no RH claim.

Local constants replay and five tests passed in normal and optimized Python. The V71 hashed sources are unchanged. CI independently checks the scalar code only.
