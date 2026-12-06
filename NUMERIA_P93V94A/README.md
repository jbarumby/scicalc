# V94A — dimension-free, sharp analytical Gauss remainder

This independent analytical branch starts from V94 eccc9c95da3a77c282e2509731c80972930b688b. V94's 64+12 calculation is not modified or repeated. V93B certified 24+12 in both parities; authenticate its ZIP and independently replay both historical interval matrices. This branch computes no new head, no pilot, no crossing.

## Ordinary positive cell integral

Work in the real parity Hilbert space on [-a,a], exact orthonormal finite basis (including U600). For any unit f let F(t)=<f,k_t> with cosine or sine kernel divided by sqrt(pi). Differentiation of the Fourier integral and Cauchy-Schwarz yield |F^(k)(t)| <= sqrt(2a/pi) a^k. Thus |(F(t)^2)^(2n)| <= (2a/pi)(2a)^(2n) by Leibniz. This holds for *every unit vector in the full space*, not just each basis function.

For a uniform cell [l,l+h], exact GL_n with positive weights normalized to mass 1, interpolate the scalar F² by the degree <=2n-1 Hermite polynomial at the n nodes with its first derivative. The remainder is bounded by sup |(F²)^(2n)|/(2n)! times the square of the monic nodal polynomial. Integrating, GL is exact for the Hermite interpolant and its remainder vanishes at all nodes. The square integral of the monic shifted Legendre polynomial, divided by cell length, equals h^(2n)/[(2n+1) binom(2n,n)^2]. Consequently, for total positive ordinary mass M and common h=1/16,

  |<f,(O-O_GL)f>| <= M (2a/pi) (2a h)^(2n) / [(2n)! (2n+1) binom(2n,n)^2] = E_n.

The operator is self-adjoint; taking the supremum over unit f proves -E_n I <= O-O_GL <= E_n I. No dimension multiplier. The old Taylor estimate per entry was 2M(2a/pi)(a h)^(2n)/(2n)!; the ratio E_n/old_entry = 4^n/[2(2n+1)binom(2n,n)^2]. The exact norm factor is independently tested by polynomial integration over [0,1]. All reported bounds use rational a_upper=1.568 and pi_lower=3.14, verified against width and Arb pi. At GL24 the upper bound is < 1e-120 for the authenticated ordinary mass. This analytical improvement is independent of matrix size; do not multiply it by dimension. It does not enclose finite-precision sampling errors: keep all interval radii and independent Hilbert interpolation debts.

## Low frequency and outer directional bands

The V85 E_4 analytic integrand envelopes are also uniform for the scalar quadratic form of any unit real parity f: the holomorphic transform satisfies |F(z)| <= sqrt(2a/pi) exp(a |Im z|). The analytic continuation of the real quadratic integrand is s(z) F(z)^2, not the nonholomorphic |F(z)|^2. The V85 verified envelope and Chebyshev-tail GL bound therefore control the operator norm directly, without a factor m+12. For the unweighted band Gram, check the corresponding envelope without s; use the same two conservative constants. Splitting at band boundaries preserves containment of ellipses and sums of lengths. Weighting by nonnegative beta_j gives an analytic operator error no larger than max(beta_j) times the V85 whole-interval bound. Keep the original V93B exterior Schur proof, edge, pole and exceptional norm debts. Do not use this change to delete interval radii or pay quadrature twice.

## Next gate

Use these smaller analytic scalar budgets in the next joint assembly only after the V94 result has been reviewed. A smaller error bound is not positive definiteness, and no 200/400 pilots are started here. Existing V89/V92/V94 files remain unchanged. The workflow only checks exact arithmetic, historical evidence, table mass and analytic envelopes.
