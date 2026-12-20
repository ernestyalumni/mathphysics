# YM-N37. All-pin degree-one corner inequality and normalized prediction calculation

## Result

The temporal degree-one SU(2) polynomial transfer on the N35D corner satisfies the N35 conditional comparison at q=1/15 at every pin, every nonnegative temporal coupling, every strictly positive continuous gauge-invariant spatial half-weight, and every period with positive arcs. This follows directly from its eight-dimensional electric kernel, without integration of a reciprocal. The constant direction attains equality in the comparison. The same estimate holds with an arbitrary positive integral stride. The finite directed normalized Gram calculation is preregistered at 6fe628093 and its implementation frozen at 9c022e66e.

## Labels

The conditional polynomial-kernel comparison is a paper derivation from the N35D kernel (conditional on that earlier derivation). The computational packet has a preregistration and frozen source. It has yet to produce accepted arithmetic evidence.

## Evidence

Let μ be chord Haar measure. Write T(x,y)=h(x)h(y)k(x,y), using the exact polynomial transfer of N35D with the common scalar removed. Its kernel is
\[
 k(x,y)=1+\sum_{i=1}^{7}a^{l_i}f_i(x)f_i(y),
 \qquad a=\frac{\beta_t}{4(1+\beta_t)}.
\]
All seven nonconstant characters have |f_i|≤2, and there are three length-four and four length-six loops. Thus 1−ε≤k≤1+ε, where
\[
 \epsilon=4(3a^4+4a^6)\le 13/256.
\]
This proves strict positivity, independent of the spatial multiplier. All integrals below are finite by compactness and continuity, and denominators positive. For any integer l≥1, write T_l=T^l as an integral kernel. Its final elementary edge gives
\[
 \frac{T_l(x,y)}{h(y)}=\int T_{l-1}(x,z)h(z)k(z,y)\,d\mu(z).
\]
For l=1 the expression on the right is interpreted as h(x)k(x,y). For all l≥1, the supremum over y of the left divided by its infimum is at most R=(1+ε)/(1−ε)≤269/243. The factors before the final edge have no y-dependence and are positive. This does not accumulate a factor with the arc length.

Fix any original period P, target t, early pin b, and delay j with t−j≥1 and P−t≥1, all measured in elementary units. As in N35C (6), F(y)=T_t(b,y), R_b(y)=T_(P−t)(y,b), Z_b=T_P(b,b), and h_j(x)=T_(P−t+j)(x,b). (Here R_b is a return kernel, distinct from the scalar R above.) The terminal probability density is F R_b/Z_b with respect to μ. Conditional prediction from the earlier slice x uses the kernel relative to this probability,
\[
 \ell_j(x,y)=\frac{Z_b T_j(x,y)}{F(y)h_j(x)} .
\]
Its target integral equals 1 by convolution. For each fixed x its supremum over y divided by its infimum is at most R², by cancelling the common h(y) in both numerator and denominator and applying the final-edge bound twice. The probability normalization therefore gives R^(−2)≤ℓ_j≤R². In particular |ℓ_j−1|≤R²−1≤13312/59049<1/4.

For terminal f centered in that fixed-pin probability, L_j f(x)=int (ℓ_j(x,y)−1)f(y) dν_b(y). Cauchy–Schwarz and integration against the earlier slice probability show ||L_j f||²≤||f||²/16. Constants are preserved by conditional expectation, and so L_j*L_j fixes the terminal constant by both conditional identities. Hence K_j=L_j*L_j preserves the centered complement. For the centered complement,
\[
 (1+q)K_1-K_2\ \le\ (1+q)I/16=q I
 \quad(q=1/15),
\]
and for the constant it equals q I. The argument applies to distinct positive delay lengths j_1, j_2, with the indicated positive earlier and return arcs, since each conditional norm bound is separate. In particular it applies to stride h0≥1 by substituting j=h0,2h0. Every pin has the same bound. Integration over the exact Z_b pin density is therefore valid without a numerical cover.

The arithmetic packet is in `ledger/evidence/YM-N37/` under the Yang–Mills plan. The exact reciprocal reduction uses h² ff^T multiplied by ratios of chord character polynomials after cancelling h, then uses positive geometric reciprocal approximations and N36b's relative matrix enclosure. The degree-seven positive cubature and rational moment reconstruction are specified in the registration. The source is frozen before any computation. The separate estimates allow a cross-check of all fixed-pin Gram arithmetic and a computational backend for extensions where the uniform kernel-ratio argument may be weaker.

## Not done / not checked

The all-pin theorem uses the temporal degree-one *polynomial* electric kernel. It is at a fixed finite spatial corner only. No assertion about the all-spin ordinary Wilson transfer follows until an explicit approximation charge or another independent ordinary-law comparison is established. The original-period degree-one Hellinger charge is part of the registered finite arithmetic packet. No physical-volume uniform estimate or Yang–Mills continuum mass-gap claim follows.
