# YM-R429. A two-moment enclosure for the local four-time form

## Result

A tensor contraction can enclose the local four-time form of YM-R91 using the Gram matrix and the first two compressed transfer moments. The width of an inverse-free enclosure equals the squared residual of a trial action of the transfer on the retained vectors. It is an interval for the cubic form itself. For spectral decisions from these same exact moments the simpler three-time form of YM-R105 is at least as decisive. A fixed dictionary gives a restricted result. A physical mass conclusion requires the tests on a dense family with the ordered Wilson return.

## Labels

**Conjectured** under the program's review convention. The operator statements and finite controls are paper calculations. The next-moment completion is standard matrix moment theory. The application concerns a possible tensor implementation of an existing spectral test. No Wilson contraction or numerical measurement enters the result.

## Evidence

### 1. Interval for exact local inputs

Let \(0\preceq X\preceq I\) on a Hilbert space and let \(V\) map a finite complex coefficient space into it. Its columns may be dependent. Use \(X\) at the delay of the four-time stencil, for example \(X=(T/\lambda_0)^n\) at one fixed spatial lattice or \(X=e^{-\tau H}\) in a specified vacuum representation. Include an initial delay \(d\) by using columns of \(e^{-dH/2}V\).

Put \(M_j=V^*X^jV\), \(p_q(x)=(q-x)(1-x)^2\), and \(F_q=V^*p_q(X)V\), with \(0<q<1\). For any coefficient matrix \(Y\), put \(W=XV-VY\). Positivity of \(X\) and \(I-X\) gives
\[
 L_Y=F_q-W^*(I-X)W\preceq F_q
 \preceq F_q+W^*XW=U_Y .
 \tag{1}
\]
The third moment cancels in both endpoints:
\[
\begin{aligned}
 L_Y={}&qM_0-(2q+1)M_1+(q+1)M_2\\
 &+Y^*(M_1-M_2)+(M_1-M_2)Y-Y^*(M_0-M_1)Y,\\
 U_Y={}&qM_0-(2q+1)M_1+(q+2)M_2
       -Y^*M_2-M_2Y+Y^*M_1Y,\\
 U_Y-L_Y={}&W^*W=M_2-M_1Y-Y^*M_1+Y^*M_0Y .
\end{aligned}
\tag{2}
\]
One may choose separate \(Y\) for the two endpoints. A shared \(Y\) gives the stated width. The width is minimized in the quadratic form order by \(Y=M_0^\dagger M_1\): this gives \(VY\) equal to the orthogonal projection of \(XV\) onto \(\operatorname{ran}V\). Here \(\dagger\) is the Moore–Penrose inverse. When the columns are dependent the minimizer need not be unique. Equation (2) holds for any rounded trial matrix. For orthonormal columns the projection gives \(Y=M_1\) and width \(M_2-M_1^2\), the off-diagonal mass matrix of YM-R411, Section 1.

A lower enclosure \(\underline L_Y\succeq0\) verifies the sign on the tested span. A direction \(a^*\overline U_Ya<0\) certifies a failure on that span. Both decisions concern complex linear combinations. Near the fixed space even a small absolute width can be uninformative. The filter Gram \(D=M_0-2M_1+M_2=V^*(I-X)^2V\) gives a relative scale. Since \(F_{q+\eta}=F_q+\eta D\), a bound \(L_Y\succeq-\eta D\) verifies the sign on that span at \(q+\eta<1\). A residual bound \(W^*W\preceq\eta D\) puts the width on this same scale.

### 2. Optimal bounds from these moments alone

Completing the squares in (1) separately gives
\[
 \begin{split}
 M_2(M_1)^\dagger M_2 &\preceq M_3,\\
 M_3&\preceq M_2-(M_1-M_2)(M_0-M_1)^\dagger(M_1-M_2).
 \end{split}
 \tag{3}
\]
For the first line use \(Y=(M_1)^\dagger M_2\); for the second use \(Y=(M_0-M_1)^\dagger(M_1-M_2)\). The range conditions follow from the \(X\)-weighted and \((I-X)\)-weighted Gram matrices of \((V,XV)\), respectively. For instance \(\ker(M_0-M_1)\subseteq\ker(M_1-M_2)\) because \(Vb\in\ker(I-X)\) for \(b\in\ker(M_0-M_1)\).

For sharpness factor out the null directions of \(M_0\) and take orthonormal coordinates in \(P\mathcal H=\operatorname{ran}V\). Write \(B=PXP\), \(J=(I-P)XP\), and \(C=(I-P)X(I-P)\) on the complementary space. The moments fix \(B\) and \(J^*J\). Keep \(J\) from a feasible realization. The block Schur tests for \(0\preceq X\preceq I\) require
\[
 JB^\dagger J^*\preceq C
 \preceq I_{P^\perp}-J(I_P-B)^\dagger J^*.
\]
The two range conditions are inherited from the feasible realization. Both endpoints are valid completions. The third moment is \(B^3+BJ^*J+J^*JB+J^*CJ\), so the two completions attain the two extrema in (3). To see this directly in (1), at the lower completion the vector \(XV-VB\) can be corrected by a retained vector so its \(X\)-weighted residual vanishes. Indeed the \(X\)-weighted square at \(Y=B+B^\dagger J^*J\) is \(J^*(C-JB^\dagger J^*)J\). At the upper completion the \((I-X)\)-weighted square at \(Y=B-(I_P-B)^\dagger J^*J\) is \(J^*(I_{P^\perp}-C-J(I_P-B)^\dagger J^*)J\). Both vanish at the indicated endpoint. The second trial can differ from the Moore–Penrose weighted fit by a component in the fixed subspace of X, which the weighted residual ignores. If \(P^\perp\) is infinite, one can restrict to the finite span of \(\operatorname{ran}P\) and \(\operatorname{ran}J\) for the endpoint witnesses.

This is the degree-three case of the usual next-moment interval for matrix Hausdorff moments. See Fritzsche, Kirstein, and Mädler, *On the structure of Hausdorff moment sequences of complex matrices*, arXiv:1701.04246, Theorem 11.2(a). The completion above uses only the abstract contraction assumptions. A Wilson-specific assumption could narrow the interval.

### 3. Enclosures with a frozen trial action

Bounds (2) are affine in the moments for fixed \(Y\). Suppose approximate Hermitian moments satisfy \(\|\widehat M_j-M_j\|\le\epsilon_j\) in the same coefficient norm. For \(y\ge\|Y\|\), the endpoint errors are bounded by
\[
\begin{aligned}
 e_L&=(q+y^2)\epsilon_0+(2q+1+2y+y^2)\epsilon_1
                +(q+1+2y)\epsilon_2,\\
 e_U&=q\epsilon_0+(2q+1+y^2)\epsilon_1
                +(q+2+2y)\epsilon_2 .
\end{aligned}
\tag{4}
\]
The triangle inequality on the three coefficients of each moment gives these constants. Thus \(\widehat L_Y-e_L I\preceq F_q\preceq\widehat U_Y+e_U I\), with arithmetic in the final affine expressions also enclosed. An ill-conditioned inverse can be avoided by choosing a bounded \(Y\), at the cost of a potentially wider interval.

If only \(0<\lambda_-\le\lambda_0^n\le\lambda_+\) is certified, contract \(A=T^n/\lambda_+\) so \(A=\alpha X\), \(\alpha\in[\lambda_-/\lambda_+,1]\). Apply (1) to \(A\), then add the form error
\[
 -(1+2q)(1-\lambda_-/\lambda_+)M_0
 \preceq V^*(p_q(X)-p_q(A))V
 \preceq (1+2q)(1-\lambda_-/\lambda_+)M_0.
\tag{5}
\]
Indeed \(A\) and \(X\) commute and \(\sup_{x\in[0,1]}|p_q'(x)|=1+2q\). In \(u=1-x\) the derivative is \(2(1-q)u-3u^2\), which ranges from \(-(1+2q)\) to \((1-q)^2/3\). The interval for \(\lambda_0^n\) is an additional input. An uncontrolled Ritz estimate cannot normalize the operator to a certified contraction.

### 4. Exact hand control and relation to the physical test

Take \(V=e_1\) and \(X=\left(\begin{smallmatrix}1/2&1/4\\1/4&c\end{smallmatrix}\right)\) with \(c=3/16\) or \(13/16\). Both \(X\) and \(I-X\) are strictly positive. Their determinants are \(1/32\) and \(11/32\) in opposite order. Both give \((M_0,M_1,M_2)=(1,1/2,5/16)\), and their third moments are \(51/256\) and \(61/256\). At \(q=1/4\) the forms are \(1/256\) and \(-9/256\). With \(Y=1/2\), (2) gives the common interval \([-12/256,4/256]\), of width \(1/16\). The feasible endpoints \(c=1/8,7/8\) yield the narrower interval \([-10/256,2/256]\) of (3). Appending a unit vacuum in a separate orthogonal line preserves the observations.

For a fully vacuum-normalized transfer, the three-time difference of YM-R105 gives an exact support test from \(M_0,M_1,M_2\) by using \((q-x)(1-x)\). The enclosure above concerns the four-time form itself. YM-R91, Section 2, gives a different argument for ordinary finite-period traces, whose reverse transitions can have ratios greater than one. These thermal readings are not contraction moments in (1). Also, the form on a finite dictionary cannot certify the complete thermal trace in YM-R411.

For the four-time support criterion in a returned theory, (1) must yield the sign after cutoff and volume return for every finite complex combination in a common dense family, with the same physical delay and common \(q<1\). YM-R91 and YM-R151 give the operator and matching interfaces. A negative direction from a single lattice test belongs to that lattice. The physical band inference requires the same sign after the matched limits.

### 5. Independent audit and choice of decision statistic

An independent Claude Opus 5.5 paper audit of the initial note reproduced (1)–(5) and the singular block completions. It also showed that for exact contraction moments the three-time test already makes every support decision available from these four-time enclosures. Define
\[
 G=M_0-M_1,\quad J=M_1-M_2,\quad
 F_3=qG-J,\quad D=G-J .
\]
On \(\operatorname{ran}G\), put \(Z=G^{-1/2}JG^{-1/2}\). Positive contraction moments give \(0\preceq Z\prec I\) on that finite-dimensional space: \(Da=0\) implies \((I-X)Va=0\), and then \(Ga=0\). Both sides vanish on \(\ker G\). The best lower endpoint \(L_*\) in (3) is congruent to \((qI-Z)(I-Z)\), while \(F_3\) is congruent to \(qI-Z\). They have the same inertia. In particular a lower enclosure for the four-time form cannot certify a pass from these exact moments if the three-time form fails.

Also \(p_q(x)-(1-q)(q-x)(1-x)=(q-x)^2(1-x)\ge0\) on \([0,1]\). Consequently a direction where an upper enclosure for the four-time form is strictly negative is already a negative direction of \(F_3\). When \(F_3\succeq0\), \(F_3-L_*\succeq0\) by the same congruence. The independent absolute error bound for \(F_3\) from these moments is \(q\epsilon_0+(q+1)\epsilon_1+\epsilon_2\), coefficientwise at most \(e_L\). Therefore use the exact three-time form for spectral decisions with these vacuum-normalized inputs. Use (2) and (3) when a certified interval for the cubic reading itself is needed, for example to cross-check a separately contracted third moment. In the hand control above, \(F_3=-1/16\) for both operators, even though one four-time value is positive on the observed vector.

A positive absolute error budget cannot certify the lower sign by subtracting that budget times the identity on a span containing an actual nonzero fixed vector. The exact form vanishes in that direction. Nonzero overlap of a word with the vacuum alone does not imply the span contains the vacuum. One can instead use a separately identified complement or error control relative to a filter Gram. Moreover, a known scalar reading \(A v=a v\), \(q<a<1\), on the observed line can correspond either to a true vacuum (the full norm of \(A\) is \(a\)) or an excited state (there is an unobserved unit eigenvalue). An interval for the true normalizer that allows both cannot settle that observed sign. The bound in (5) holds also with \(M_1\) on both sides, since the pointwise difference has the additional factor \(x\). Exact lower Rayleigh bounds may be used as \(\lambda_-\); they do not provide \(\lambda_+\).

## Not done / not checked

GAP: No tensor implementation supplies \(M_1,M_2\) with certified interacting errors on the physical Wilson mesh–volume family. There is no relative residual estimate in (2) on that family. Matching a continuum dictionary and identifying distinct returns are additional obligations.

## Resume here

Compare (2), (3), the exact three-time comparator and directly computed \(F_q\) on a small positive gauge transfer using independent tensor and exact-orbit implementations. Omit one neutral slow direction and one charged winding sector as controls. Report the restricted and full tests separately. Before execution, register the geometry, couplings, dictionary, \(q\), rounding rule, and blind reducer. Use the comparison to identify whether the residual, normalization, or contraction error limits the enclosure before growing the volume.
