# YM-N36b. Directed positive reciprocal tensor contraction

The N36 CUDA exact feature Gram passed on both RTX devices against the
independent N35D cubature. The next computational target is the full
finite normalized prediction pencil of N35C (6)–(7), using its complete
degree-one SU(2) feature basis of dimension eight. This is a proposed
implementation packet, not acquired data.

## Use relative positive Gram errors

At a fixed early pin, recall \(G>0\), \(B_1,B_2\ge0\), and
\(B=(1+q_0)B_1-B_2\) with \(0<q_0<1\). The exact condition for
the zero-defect polynomial-ring comparison is \(B\le q_0G^{-1}\).
If a polynomial reciprocal \(p(g)\) satisfies
\[
            |1-gp(g)|\le\delta<1,\qquad g>0,
\]
then \(p(g)>0\), and integrating an arbitrary vector's squared
feature value against a positive numerator gives a **relative
matrix form enclosure**. Thus exact polynomial contraction
produces positive matrices \(\widehat G,\widehat B_j\) satisfying
\[
 (1-\delta_G)G\le\widehat G\le(1+\delta_G)G,\qquad
 (1-\delta_j)B_j\le\widehat B_j\le(1+\delta_j)B_j .
\]
The latter follows by congruence from the corresponding
\(J_j\) estimate, since \(B_j=Z_b A_j J_j A_j\).
The Chebyshev residual polynomial of N35C (8) has precisely
this relative residual bound, \(1/\mathcal T_n((a+b)/(b-a))\)
on a certified range \([a,b]\) for the denominator.

In particular, define
\[
 \overline B=\frac{1+q_0}{1-\delta_1}\widehat B_1
                      -\frac{1}{1+\delta_2}\widehat B_2 .
\]
Then \(B\le\overline B\). Also \(G^{-1}\ge
(1-\delta_G)\widehat G^{-1}\) by inverse order.
A sufficient finite PSD test for the actual conditional
polynomial-law comparison with defect \(\eta\ge0\) is
\[
 (q_0+\eta)(1-\delta_G)\widehat G
             -\widehat G\,\overline B\,\widehat G\succeq0.          \tag{1}
\]
Indeed (1) implies
\(B\le\overline B\le(q_0+\eta)(1-\delta_G)\widehat G^{-1}
 \le(q_0+\eta)G^{-1}\).
This keeps the reciprocal integration error as relative
positive Gram order until the last small pencil.
The exact constant direction may require a positive prescribed
defect \(\eta\); record the entire cost. It is unnecessary
to infer sign from small negative floating eigenvalues.

## Concrete CUDA/CPU task

The N35D transfer features are \(v_S=h f_S\). Obtain exact
rational \(S\) from the frozen Gram and compute \(A_l\) by
the small exact matrix product. Stage \(b\) initially at the
identity chord triple, then all center-sign pins and one
generic quaternion triple; no claim about all pins yet.
Use \(P=9,18\), stride one, \(t=P/3\), beta initially 0, 1/10
and 1/2. Before acquisition register the actual reciprocal
orders, certified denominator ranges, and decision error budget.

1. Construct \(F,R,a_j,h_j\) directly from the finite transfer
   coefficients. Use normalized scalars consistently, not
   a different return period. At beta zero every prediction
   matrix has only the constant mode. Exact positivity of
   the underlying polynomial kernel gives a finite lower
   floor for each denominator; improve the range using
   certified polynomial coefficient bounds.
2. Evaluate the Chebyshev residual polynomial on each
   denominator and construct the three positive Gram integrands
   in N35C (6). For a pointwise relative error use (1) above.
   For a degree-\(D\) integrand, build a positive SU(2) cubature
   integrating that degree, or contract exact polynomial
   coefficients with rational Haar moments directly.
   The N36 24-point rule is exact through degree four only;
   it is a calibration fixture, not a valid reciprocal quadrature
   at arbitrary degree. Increase the local integration order
   with the full polynomial degree.
3. On CUDA, process chord configurations in tiles. The only
   reduced output is the three symmetric 8x8 Gram matrices per
   pin, not a dense matrix on chord configurations. Use exact
   modular coefficients/CRT where feasible; otherwise use
   a positive feature factor and directed summation/error
   enclosures. N36 supplies tested quaternion feature evaluation,
   modular product and reduction, and certified CRT range logic.
   An independent CPU reader should integrate polynomials by
   Haar moments or a different exact cubature. Validate full
   Gram entries and the positive residual and constant mode
   against the Haar fixture before any nonzero coupling.
4. Use exact rational or directed spectral/Schur arithmetic
   for (1). Retain unresolved cases. Cover the entire pin space
   with directed bounds and actual pin weights before invoking
   an all-pin or averaged defect. Finally pay N35C's original
   whole-ring Hellinger charge to transfer a polynomial result
   to ordinary Wilson. A finite favorable pencil alone gives
   neither a physical-scale uniform angle nor a continuum gap.

After the degree-one test, enumerate physical trivalent
intertwiners at temporal degree two on the same corner, and
raise the feature rank only after exact size/count checks.
The costly step on larger systems is the contraction of
positive normalized conditional Gram operators with certified
omitted-state errors. The above form enclosure is intended
to make that error a traceable part of the computation.
