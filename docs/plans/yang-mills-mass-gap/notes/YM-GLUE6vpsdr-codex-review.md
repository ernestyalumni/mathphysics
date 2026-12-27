# Independent paper review of YM-GLUE6v finite PSD certificate

**Verdict: ACCEPT** §§1–6 of YM-GLUE6v-finite-psd at e242f12c7, as an exact finite-alphabet sign certificate and conditional continuous-space comparison. This is an independent same-model-family mathematical audit. No code execution, measurements, or new Wilson sign evidence.

## 1. Normalization, covariance and pair reduction

The finite masses in §1 retain the source factor in both the row and exterior partition normalizer, and the normalized shell prior includes the factor \(Z_j\). They agree with GLUE6v (1). The direct-input mass checks ensure positive source conditional laws, including when allowed exterior priors have zero masses in some shell cells. The full indicator space minus the final source indicator represents every finite source observable modulo constants.

For a given feature test the within-conditional and explained variances are respectively \(f^TW_\lambda f\) and \(f^TB_\lambda f\). Total covariance of the conditional means contributes the stated within-exterior \(B_a\) and between-exterior mean term. Strict positivity of all source conditional masses makes every nonconstant observable's residual variance positive, including mixtures with zero shell prior masses. With dependent features the null directions are exactly those representing constant functions, so the zero-over-zero convention is appropriate.

With \(s_a=f^TA_af\) and \(c_a=f^Tm_a\), the pair condition amounts to
\[
        (c_a-c_b)^2\le \inf_{0<u<1}
                 \left[\frac{s_a}{u}+\frac{s_b}{1-u}\right]
                   =(\sqrt{s_a}+\sqrt{s_b})^2 .
\]
This follows either by Cauchy or by taking the ratio of the square roots as the optimal mixing weights. Zero endpoints are covered by limits. The interval intersection proof is valid for scalar tests individually. Its center may depend on \(f\) and need not represent a common vector in feature space. This is exactly the GLUE6v two-exterior argument in finite dimensions.

## 2. Singular endpoints and determinant polynomial

Positive-diagonal rational elimination is a congruence onto a scalar positive pivot and its Schur complement. A negative diagonal, or a nonzero off-diagonal in a remaining symmetric block with all diagonal entries zero, gives a rational negative vector (in the second case use two coordinates of equal or opposite sign). Reversing the congruences reconstructs the witness in the original coordinates.

If the endpoints are positive semidefinite then the kernel of each strictly positive convex combination is their common kernel \(K\). A nonzero inner product of the mean difference with a common-kernel vector gives precisely the negative midpoint witness in §3. Since \(K\) is rational, testing a rational basis suffices. Otherwise every term of the pair matrix annihilates \(K\), so any rational complementary basis \(R\) suffices, without orthogonality. Its compressed \(L(u)\) has positive quadratic form on every nonzero vector for \(0<u<1\). The case of a zero-dimensional complement is correctly separated.

Cauchy in the \(L(u)\) inner product proves the equivalence of positive semidefiniteness with \(1-u(1-u)g^TL(u)^{-1}g\ge0\). The determinant of \(L(u)\) is positive on the interior. The adjugate identity in (A) follows by multilinearity of the determinant (two columns from the same rank-one update give zero). Consequently it holds at singular matrices as a polynomial identity. Since the affine determinant has degree at most \(r\), and its adjugate cofactors have degree at most \(r-1\), the correction has degree at most \(r+1\). For \(r=1\), the adjugate is the scalar 1 and the degree bound is two. Exactly \(r+2\) distinct rational evaluations identify the polynomial even when the corrected matrix at some evaluation is singular. The evaluation matrix for interpolation is the nonsingular Vandermonde, not the corrected pair matrix.

For a rational point where (A) is negative, \(s=g^TL^{-1}g>0\), so \(RL^{-1}g\) is a nonzero rational test and the pair form is exactly \(s[1-u(1-u)s]<0\). The endpoint tests remain necessary and continuity handles their signs independently of an interior division by the determinant. The identically zero polynomial is a valid pass after the common-kernel and endpoint tests: the rank-one subtraction is then at its positive semidefinite boundary on the entire open interval.

## 3. Complete sign test, including tangencies

The power-to-Bernstein coefficient formula and degree-two matrix controls in §4 are correct. For a polynomial strictly positive on the compact interval, write it in powers of the local coordinate of a cell of width \(\delta\). All Bernstein controls differ from its value at the left endpoint by at most
\[
     \sum_{j=1}^N \frac{\|D^{(j)}\|_\infty}{j!}\delta^j,
\]
uniformly on the partition. This proves eventual completion by a sufficiently fine dyadic partition under strict positivity.

A nonzero scalar polynomial with a zero strictly inside a Bernstein cell cannot have all nonnegative control coefficients there because every basis function is strictly positive at that zero. In particular \((3u-1)^2\) is nonnegative but has no finite all-positive-or-zero Bernstein certificate on dyadic cells: its root at \(1/3\) is never a cell endpoint. This independent exact control illustrates the need for the proposed complete sign method.

Removing endpoint factors \(u^s(1-u)^t\) preserves sign on the open interval. The remaining polynomial has no endpoint root. If its value at zero is negative then a nonempty negative interval occurs immediately to the right. Starting positive, the sign can become negative only by crossing a real root of odd multiplicity. Conversely, crossing the first such interior root creates a negative interval. Square-free rational factorization followed by Sturm counts of the factors belonging to odd multiplicities therefore gives the advertised necessary and sufficient test, with all even-multiplicity tangencies permitted. The identically-zero case is handled before factoring. Every genuine negative interval contains a rational test point. These statements prove the exact sign protocol, but a particular computational certificate format or implementation still needs its own validation.

## 4. Independent arithmetic checks of the predicted controls

For the binary channel with probabilities \(1/4,3/4\), the shell probability \(a\) gives within variance \(3/16\) and explained variance \(a(1-a)/4\). At \(a=1/4,3/4\) the explained variance is \(3/64\), the difference of means is \(-1/4\), and the maximum on the mixture interval is \(1/16\) at its midpoint. Hence:

- The one-exterior odds are \(1/4\) and the uniform mixture odds \(1/3\).
- For \(Q=3/10\), the endpoint slack \(3/320\) loses \(1/64\) at the midpoint, giving \(-1/160\).
- For \(Q=1/3\), the scalar slack is \((2u-1)^2/64\). Its middle Bernstein coefficient is \(-1/64\); one midpoint subdivision gives nonnegative coefficients on both children.
- For \(Q=1/4\), both endpoints have zero slack; the midpoint test is \(-1/64\) and the common-kernel test detects it.

For the rare inputs \(a=1/1000,1/200\), the increasing odds on this interval attain \(199/30000<1/79\) at its upper endpoint. At \(Q=99/15000=198/30000\) the endpoint slack is exactly \(-1/160000\). Thus the predicted pass and fail decisions hold.

For the two-feature independent conditional-coordinate controls, the within variance is \((3/16)I\) and each explained diagonal is \(a_i(1-a_i)/4\). The first singular pair has common kernel the first coordinate, zero mean difference there, and the scalar tangent slack on the remaining direction. For the second pair \(L=\operatorname{diag}(u,1-u)/64\), the mean difference is \((1/8,-1/8)^T\), and its adjugate quadratic form is exactly \(1/4096\). Therefore its corrected determinant is identically zero, as claimed. Both results use the declared two features.

An additional exact caution about features: take \(X=(X_1,X_2)\) and \(Y\), all sign-valued, with a fair shell and positive source channel
\[
          p(x_1,x_2\mid y)=(1+yx_1x_2/2)/4 .
\]
For features \((X_1,X_2)\), both conditional means vanish, so the restricted explained covariance is zero and its odds are zero. On the full source quotient the test \(f=X_1X_2\) has conditional mean \(y/2\), explained variance \(1/4\), and within variance \(3/4\). Thus the full odds are at least \(1/3\) (in fact exactly \(1/3\), since the other two centered Fourier modes carry no prediction). This verifies that the proper-feature qualification in the source is substantive even for positive conditional rows.

## 5. Continuous block-constant comparison

For each joint reference mixture the conditional source distribution inside a given source cell is restricted probability Haar, independent of the shell value. Write \(f\)'s cell mean and within-cell variance as \(\bar f_i,w_i\). The conditional source mean depends on the shell only through its cell index and on \(f\) only through \(\bar f_i\). Thus the explained variance is exactly that of the finite cell-mean test. The reference residual variance equals the residual variance of the finite test plus \(\sum_i\pi_i w_i\) with \(\pi_i\) the source marginal cell masses. The extra term is nonnegative. Conversely all finite tests are attained by cell-constant measurable functions. This proves equality of the full *square-integrable* reference odds and finite full-quotient odds, not only a lower bound from testing features. The word continuous here refers to the reference variable spaces; the attaining functions need not be continuous functions.

The measurable selection of a reference mixture in (B) preserves the pair of density inequalities after mixing, since the exterior weights are the same. Under these bounds constant-center and shell-predictor infima are comparable by \([\kappa^{-1},\kappa]\). Dividing total variance by residual variance consequently incurs the factor \(\kappa^2\) in (C) on one plus the odds. This works for all tests and correctly accounts for both variance factors. An unnormalized pointwise exponent error \(\eta\) costs a normalized likelihood ratio of at most \(e^{2\eta}\), so the stated \(e^{4\eta}\) charge follows. If some reference shell cells have zero mass, (B) requires the actual law to have matching null sets; the bridge is conditional on exactly this density comparison. No finite cell approximation of the actual Wilson source/shell law has been assumed here.

The finite normalized odds certificate and the block-constant bridge are therefore mathematically sound. Actual benchmark Wilson tables, a certified joint approximation, and the fifteen-cell path moment of GLUE6v remain open.
