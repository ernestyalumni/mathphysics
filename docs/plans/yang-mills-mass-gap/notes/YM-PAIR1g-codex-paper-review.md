# YM-PAIR1g. Independent exterior-square interpolation review

Reviewed d081ff1b865cdcbad08752b79ac0bb0535268a4d on December 23, 2026. **ACCEPT** the normalized operator argument (1)–(5), the inherited analytic large-field reduction (6), the interpolation margin (7), and the directed error and adaptive test in Section 5. This is a paper review within the Codex family. The full cover geometry is assigned separately for independent checking. The strict-half conclusion remains conditional on certified vertex upper bounds.

## 1. Actual marginal spaces and exterior operator

With probability Haar on each sphere, put \(P=\int e^{\beta x\cdot y+b\cdot x+d\cdot y}\,dx\,dy\). The two marginal densities are \(P^{-1}e^{b\cdot x+\Phi(d+\beta x)}\) and \(P^{-1}e^{d\cdot y+\Phi(b+\beta y)}\). Their square roots in the denominator of the joint density cancel precisely \(P^{-1}\). This gives (2), including the factor one half on each field and the two conditional normalizers.

Multiplication by each marginal square root maps its marginal \(L^2\) space unitarily to probability Haar \(L^2\). Conditional expectation is a contraction, and equality of its norm follows on constants. Thus the top singular pair of \(S_p\) is the pair of marginal square roots, and the two orthogonal complements map to one another under the operator and its adjoint. The supremum over those complements is exactly the second singular value, including the case of a repeated top singular value. The smooth compact-sphere kernel is Hilbert-Schmidt. Its rank exceeds one when \(\beta>0\): at \(x,y\in\{e_1,-e_1\}\), the central \(2\times2\) kernel matrix has determinant \(e^{2\beta}-e^{-2\beta}>0\). Smoothness and full Haar support make this inconsistent with an almost-everywhere rank-one factorization. Positive invertible marginal multipliers preserve rank. Thus its second singular value is strictly positive.

The real conditional operator extends to the complex spaces with the same singular values. For a compact operator \(S\), the antisymmetric two-copy domain decomposes into the normalized wedges of distinct right singular vectors (including null-space vectors), with corresponding left wedges and singular values \(s_i s_j\), \(i<j\). This proves \(\|\wedge^2 S_p\|=s_1s_2=\rho\). The tensor multiplier on \(x,x'\) is exactly \(e^{L_p(x)+L_p(x')}\), symmetric under exchanging the copies, and so preserves the antisymmetric space. The same applies on \(y,y'\). No extra volume or \(2!\) normalization enters the operator norm on the normalized wedge subspace.

## 2. Interpolation constant

PAIR1 (3) gives \(0\preceq\nabla^2\Phi\preceq I/4\) for every real field, including zero. For \(p_t=(1-t)p_0+tp_1\), consider \(t\mapsto \Phi(d_t+\beta x)\). Its second derivative lies between zero and \(|\Delta d|^2/4\). Subtracting the quadratic with constant second derivative \(|\Delta d|^2/4\) yields the chord defect
\[
 0\le(1-t)\Phi(d_0+\beta x)+t\Phi(d_1+\beta x)-\Phi(d_t+\beta x)
 \le \tfrac18 t(1-t)|\Delta d|^2.
\]
The affine \(b_t\cdot x\) cancels in the defect of \(L\), so its coefficient is \(1/16\). Adding the two copies doubles this to \(1/8\) in (3). The right side separately has coefficient \(1/8\) for \(|\Delta b|^2\).

Define the strip family on the fixed antisymmetric complex Haar spaces by replacing the two exterior log multipliers by their affine interpolants in the complex coordinate \(z\). Both real log multipliers are bounded on the compact domains. Exponentiation is operator-norm analytic, and all strip norms are bounded because the imaginary-coordinate factors have modulus one. At an endpoint line \(z=j+is\), the strip operator is \(\wedge^2 S_{p_j}\) multiplied on each side by symmetric unit-modulus functions, which are unitaries on the antisymmetric spaces. Therefore the norm on that whole line equals \(\rho(p_j)\). For each pair of fixed unit vectors, the scalar matrix element obeys three-lines with these uniform endpoint bounds. Taking the supremum gives the geometric mean bound at the real interpolated point. Restoring the actual multipliers by left and right positive multiplication operators costs the exponential of the sum of their log upper defects. The central determinant kernel may be signed throughout this reasoning.

Consequently (4) follows with the coefficient \(1/8\) on the sum of the two squared field differences. The identity
\[
 |p_t|^2=(1-t)|p_0|^2+t|p_1|^2-t(1-t)|p_1-p_0|^2
\]
 proves convexity (1), hence (5) for any finite convex combination, with the Euclidean variance precisely as displayed. Changing the two fields by the same proper rotation acts on \(S_p\) by Haar unitaries. Interchanging their roles acts by adjunction. These operations preserve singular values, but the variance formula must use their original chosen representatives. In particular one cannot fold individual tetrahedron vertices and then use the barycentric coefficients on the folded coordinates unless their barycenter remains the target.

## 3. Field reduction and exact margins

PAIR1 (3) supplies the monotonicity and quarter upper bound of \(a\), and its (4) supplies the indicated rational-square-root envelope. The sharper two-spin version of R133 follows directly from R136 (2). Along the chord between \(d+\beta x\) and \(d+\beta x'\), every field has length at least \((|d|-\beta)_+\), since the interpolated sphere vector belongs to the closed unit ball. Thus the forward conditional averaging shrinks a chordal Lipschitz seminorm by at most \(\beta a((|d|-\beta)_+)\), with the reverse using b. The positive squared singular value is an eigenvalue of the two-way prediction on the centered space. Its nonconstant eigenfunction has a Lipschitz representative because the conditional kernels are smooth and their denominators strictly positive at each fixed field. Comparing the finite nonzero Lipschitz seminorm before and after two steps proves (6).

At \(\beta_*=11949/5000\), a field length of at least \(6.4\) gives difference greater than four, so its \(a\) is at most \(1/6\), and the other factor is at most \(1/4\). The resulting \(\beta_*/\sqrt{24}<1231/2500=.4924\) follows by squaring positive quantities. In exact integers, \(11949^2<96\cdot1231^2\). If both lengths are at least \(4.9\), their differences exceed \(2.5\). Then \(1+\sqrt{9+2.5^2}>4.9\) since \(15.25>3.9^2\), and \(\beta_*/4.9<.4924\). Rotating both fields and swapping if needed yields \(p=(r e_1,u e_1+v e_2)\) as claimed. This linear placement is isometric to \((r,u,v)\); its same linear expression remains valid outside the folded domain when applying (5).

The four unit tetrahedron vertices in Section 4 have the same squared distance \(5/16\) to \((1/2,1/4,0)\). For any convex barycenter the weighted squared distances to it equal the squared circumradius minus its squared displacement from that center. Scaling by \(h\) and multiplying by \(1/8\) gives the exponent \(5h^2/128\). For \(h=31/50\), this is \(4805/320000\). The strict arithmetic margin follows from
\[
 2(1231/2500)=315136/320000<315195/320000=1-4805/320000.
\]
Since \(e^w\le 1/(1-w)\) for \(0\le w<1\), the claimed vertex threshold gives strictly less than one half. The rational difference in the displayed comparison is \(59/320000\). This check is independent of any field evaluation. The full lattice enumeration and covering of the folded domain receive a separate geometry review.

## 4. Directed vertex error and implementation scope

Keeping the exact denominator, a central \(\epsilon\)-relative kernel error gives \(|(S-\widetilde S)f|\le\epsilon S|f|\). Hence \(\|S-\widetilde S\|\le\epsilon\) and the ordered singular values differ by at most \(\epsilon\) by the rank-approximation characterization of singular values. The cap upper comparison remains valid even if an approximate operator has a top singular value different from one. If true Gram matrices satisfy \(G_X\preceq\kappa Q_X\), \(G_Y\preceq\kappa Q_Y\), with matching support (as ensured by both-sided Loewner factors), then factoring the Gram square roots through the quadrature roots gives left and right factors of norm at most \(\sqrt\kappa\). The singular-value ideal inequality yields
\[
 s_j(G_X^{1/2}C G_Y^{1/2})\le\kappa\,s_j(Q_X^{1/2}C Q_Y^{1/2}).
\]
This applies to the chosen global ordinal, with all frequency multiplicities preserved. In the direct-sum case the same factors can be applied blockwise with a uniform \(\kappa\). All quadrature and rational coefficient remainder charges must be included before testing .4924. In particular the total central relative error budget \(\epsilon\le10^{-4}\) in Section 5 is a condition on the final approximation, including coefficient rounding.

The previous one-field disk design 38a8e414b parameterizes a grid by rational lengths and rational cosine. A BCC vertex generally has rational Cartesian field components with one irrational radial length and cosine. The analytic interpolation does not require the one-field design's rational coordinate convention. A future directed registration must handle those inputs, for example using ordinary orthonormal disk coordinates directly. Then \(b\cdot x,d\cdot x\) are rational linear polynomials and \(|d+\beta x|^2\), \(|b+\beta x|^2\) have rational coefficients. The positive series for \(Z\), exponential truncation and polynomial reciprocal sandwich still apply. The resulting polynomial-weight disk moments can be integrated exactly by the sphere's rational even-coordinate moments, or enclosed by a separately certified positive quadrature. This is a route to exact rational comparison; it does not establish an efficient implementation or any vertex result.

Finally, (9) bounds the right-hand side of (5) after adding \(\log 2\), using \(\log(2U_j)\le2U_j-1\). It is a concave quadratic in the weights. On the relative interior of any positive-dimensional simplex face the quadratic part is strictly concave because its corresponding vertices are affinely independent. Facewise rational stationary equations and boundary recursion therefore suffice to test strict negativity, including vertices. This test is only sufficient by the logarithmic upper bound. A numerical maximum above zero does not disprove the strict-half inequality.

The analytic reduction and error accounting are sound. The directed vertex inputs, strict-half sign and separate physical Wilson pair exposure remain open. No numerical result, measurement, new external source verification or hardware use was performed for this review.
