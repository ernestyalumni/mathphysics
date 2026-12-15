# YM-R444. A marked omitted-state correction for compressed trace purity

## Result

Let \(T\) be positive trace class, \(P\) an orthogonal projection, \(Q=1-P\), and \(S=PTP\) on the retained range. In the factorization used in YM-R434 put \(B=T^{1/2}PT^{1/2}\), \(C=T^{1/2}QT^{1/2}\), and \(Z_n=\operatorname{Tr}T^n\). Let \(b_n\) bound the once-rejected original thermal mass \(d_n=\operatorname{Tr}(Q T^n)/Z_n\). Then, for \(n\ge1\),
\[
 \frac{Z_{2n}}{Z_n^2}\ \ge\
 (1-b_n)^{2n}\,
 \frac{\operatorname{Tr}(S^{2n})+
       2n\operatorname{Tr}(S^{2n-2}P T Q T P)}
 {[\operatorname{Tr}(S^n)]^2}.                               \tag{1}
\]
Assume the denominator is positive and \(0\le b_n<1\). The extra input is a single omitted-state insertion in a retained trace. With an exact rejection probability, (1) agrees to first order with the full purity under any perturbation \(T=B+\varepsilon C_*\) holding both positive parts fixed. The expression does not require deciding the vacuum eigenvector.

## Labels

**Conjectured** under the program's review convention until independently checked. The first marked term uses elementary trace convexity. An optional positive polynomial tail refinement invokes the established Bessis–Moussa–Villani theorem.

## Evidence

### 1. Marked numerator and cancellation

For \(m\ge2\), \(F_m(z)=\operatorname{Tr}(B+zC)^m\) is convex on \(z\ge0\), either by convexity of the Schatten \(m\)-norm to power m or by its explicit second derivative. Consequently \(F_{2n}(1)\ge F_{2n}(0)+2n\operatorname{Tr}(B^{2n-1}C)\). The nonzero spectra of B and S coincide. Cyclic permutation gives the marked trace
\[
      \operatorname{Tr}(B^{2n-1}C)
                    =\operatorname{Tr}(S^{2n-2}P T Q T P).
\]
In the expression with \(n=1\), the zeroth power in the trace is the identity on the retained range. The right side is nonnegative, being the trace product of two positive operators. The R434 Hölder estimate \(Z_n(1-d_n)\le Z_n^{(n-1)/n} F_n(0)^{1/n}\) supplies the denominator of (1).

For \(T=B+\varepsilon C_*\), the corresponding rejection parameter for the splitting is \(\operatorname{Tr}(T^{n-1}\varepsilon C_*)/\operatorname{Tr}T^n\). This can also be interpreted as an effect \(0\le Q(\varepsilon)\le1\) after conjugating by \(T^{-1/2}\) on the support; a fixed projection through the perturbation is unnecessary. Expanding the trace shows
\[
   d_n(\varepsilon)=\varepsilon\,\frac{\operatorname{Tr}(B^{n-1}C_*)}
                                          {\operatorname{Tr}B^n}
                                          +O(\varepsilon^2).
\]
The denominator bound is then exact to first order, and so is the tangent numerator. For a rank-one transfer the first-order effects of a common multiplicative damping on both moments cancel explicitly. This addresses repeated-compression error, not the volume-dependence of \(b_n\) itself.

For an ordered product V of local projections as in R434, put \(B=A^*V^*VA\) and \(C=A^*(1-V^*V)A\). If \(V_j=P_j V_{j-1}\), \(V_0=I\), then \(C=\sum_j A^* V_{j-1}^*(1-P_j) V_{j-1} A\). Apply the same tangent formula and sum the individual nonnegative marked terms. No commutation of local projectors is needed.

### 2. Optional positive polynomial tail

The coefficients \(z_{m,j}\) of \(F_m(z)\) are nonnegative for positive B,C and integer m by the polynomial form of the Bessis–Moussa–Villani theorem. See Lieb–Seiringer, *Equivalent forms of the Bessis–Moussa–Villani conjecture*, arXiv:math-ph/0210027, and Stahl, *Proof of the BMV conjecture*, Acta Math. 211 (2013), DOI 10.1007/s11511-013-0104-z. The theorem extends from matrices to trace-class B,C by finite-rank diagonal compression, trace-norm convergence of the finitely many trace words and passage of the scalar coefficients. It concerns each coefficient after summing all words, not positivity of each individual word.

The exact identity \(\sum_j jz_{n,j}=n d_n Z_n\) gives, whenever \(m+1>n b_n\),
\[
       Z_n\le\frac{\sum_{j=0}^m(m+1-j)z_{n,j}}
                              {m+1-n b_n}.
\]
For \(0\le m\le n\), this follows by moving the j-weight to the other side and dropping terms with negative sign. One may take the minimum of this and the original Hölder upper bound. In the numerator any partial sum \(\sum_{j=0}^\ell z_{2n,j}\) is a lower bound. These refinements trade additional marked traces for precision. Equation (1) does not depend on the polynomial theorem.

### 3. Concrete \(2^3\) gauge calibration

For the exact Z2 fixture of R437b at \(n=2\), let \(R=P T^2 P\). The new input \(\Lambda=\operatorname{Tr}(S^2 R)\) gives
\[
       \operatorname{Tr}(S^4)+4\operatorname{Tr}(S^2 P T Q T P)
                   =4\Lambda-3\operatorname{Tr}(S^4).
\]
Both \(\operatorname{Tr}(S^4)\) and the one-time thermal rejection are already independently verified. The plain and fitted projections do not commute with T: \(\operatorname{Tr}(B C)>0\) follows from the strict difference between the once-retained and repeated second traces in R437. It follows that \(\operatorname{Tr}(B^3 C)>0\) for both projectors, so the new lower bound is strictly higher even before knowing its value.

## Not done / not checked

GAP: A marked input is still a transfer contraction. Its manageable computation and a rejection bound are needed on a physical Wilson trajectory. The trace formula neither proves small \(b_n\) nor evaluates the actual Wilson seed.
