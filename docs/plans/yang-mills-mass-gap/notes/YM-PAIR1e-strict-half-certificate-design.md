# YM-PAIR1e. Finite spectral criterion for a strict half-correlation test

The question is whether the actual two-spin law of PAIR1 satisfies \(\rho<1/2\) at \(\beta=11949/5000\), for arbitrary onsite fields b,d. This would improve the existing R133/R136 bound \(\rho\le\beta/4\) and is relevant when two conditional neighbors enter a spectral-independence row. We give exact finite reduction and certification conditions. A uniform strict-half result is open. No grid has been evaluated in this note.

## 1. Parameter range and elementary controls

At zero fields the normalized central convolution has singular eigenvalues \(\rho_j=I_{j+1}(\beta)/I_1(\beta)\) on the degree-j harmonics, by the central harmonic expansion (GLUE6o (5)). Thus \(\rho=\sup_{j\ge1}\rho_j=A(\beta)\). The first ratio dominates the later ones, for example the series gives \(I_{j+2}/I_{j+1}\le\beta/[2(j+2)]<1\) for j≥1 at the target. For \(s=\beta^2/4\in(1.427,1.428)\), the series
\[
 A(\beta)=\frac{\beta}{2}
     \frac{\sum_{n\ge0}s^n/[n!(n+2)!]}{\sum_{n\ge0}s^n/[n!(n+1)!]}
\]
has numerator \(<.785\) (sum through n=4 at 1.428 and use the geometric ratio bound on the remaining tail), denominator \(>1.9\) (first four terms at 1.427). Hence \(\rho<1.2(.785)/1.9<.496\). Comparing densities by PAIR1c (10) covers the small-field region \(|b|+|d|\le.002\): the factor \(e^{.004}<250/249\) times \(1/(1-.496^2)\) is less than \(4/3\).

If \(|d|\ge\beta+4\), the straight field segment in the conditional expectation Lipschitz estimate R136 (2) has field length at least 4, so its coefficient is at most \(\beta\,a(4)\le\beta/6\), with \(a(r)=A(r)/r\) and the PAIR1 upper ratio bound. The reverse coefficient is at most \(\beta/4\). The centered singular-mode composition argument of R133 gives \(\rho^2\le\beta^2/24<1/4\). Likewise when b is the large field. More generally use the product \(\beta^2 a((|b|-\beta)_+)a((|d|-\beta)_+)\). This leaves the compact domain of field lengths at most \(B=\beta+4<6.4\). Rotation and interchange of endpoints reduce to three parameters; choose \(b=r e_1\), \(d=u e_1+v e_2\), v≥0, \(0\le r\le B\), \(u^2+v^2\le B^2\).

The small-field control here uses a density comparison. A pointwise tangent derivative bound with field length \(|d+\beta x|\) does not give its minimum-length bound on the global chord Lipschitz seminorm, because a straight chord in the field can pass closer to zero.

## 2. Positive cap and exact finite singular test

Let \(K(x,y)=e^{\beta x\cdot y}\) and take the central cap
\[
 K_J(x,y)=Z(\beta)\sum_{j=0}^J (j+1)\rho_j U_j(x\cdot y).
\]
Uniformly at \(0<\beta\le12/5\), this is positive for J=10 and
\[
 |K-K_{10}|\le\epsilon K,\qquad \epsilon=10^{-4}.                 \tag{1}
\]
Indeed \(|U_j|\le j+1\) and the positive factorial series gives \(\rho_j\le(\beta/2)^j/(j+1)!\). Relative error is at most \(e^\beta Z(\beta)\sum_{j>10}(j+1)^2(\beta/2)^j/(j+1)!\). Here \(Z(\beta)<2\) by summing through n=3 at \(\beta^2/4\le1.44\) and bounding the tail by a geometric ratio smaller than .1. Also \(e^\beta<12\), using \(e<11/4\) and \(e^{2/5}<3/2\) from their positive series. The first tail factor is less than \(144\cdot8/12!\), and subsequent ratios are below .11. Thus the asserted error follows by rational comparison. For context the full cap rank is \(\sum_{j=0}^{10}(j+1)^2=506\).

Use normalized linear-tilt references \(A_b,A_d\) and define the finite cap row normalizers \(F_d(x)=\int K_J(x,y)dA_d(y)\), \(F_b(y)=\int K_J(x,y)dA_b(x)\). The singular kernel in the product reference spaces is \(K_J(x,y)/\sqrt{F_d(x)F_b(y)}\). Its top singular value is one, and its second singular value \(\rho_J\) is the true maximal correlation of the normalized cap pair. For its odds, (1) and PAIR1c (10) give
\[
 1+q\le\frac{1+\epsilon}{1-\epsilon}\frac1{1-\rho_J^2},
 \qquad
 1+q\ge\frac{1-\epsilon}{1+\epsilon}\frac1{1-\rho_J^2}.            \tag{2}
\]
Thus both upper and lower signs have a directed error budget.

Equivalently the exact kernel in the Haar spaces is
\[
 S_{b,d}(x,y)=\frac{e^{\beta x\cdot y+b\cdot x/2+d\cdot y/2}}
 {\sqrt{Z(|d+\beta x|)Z(|b+\beta y|)}}.
\]
Its norm is one. Keeping exact denominators and truncating only the central numerator changes the operator in norm by at most epsilon: the absolute kernel error is pointwise bounded by \(\epsilon S_{b,d}\), and positivity bounds the absolute-value integral operator. Using cap denominators instead changes the normalized singular kernel by at most \(2\epsilon/(1-\epsilon)\) in norm, by the ratio interval \([(1-\epsilon)/(1+\epsilon),(1+\epsilon)/(1-\epsilon)]\). Finally changing fields by Euclidean total delta changes the exact kernel in norm by at most \(e^\delta-1\), because \(\log Z(|v|)\) is 1-Lipschitz on the vector field. The bound on kernel ratios and norm one justify this norm comparison.

## 3. Disk blocks

Write \(x=(s,t,\sqrt w\cos\theta,\sqrt w\sin\theta)\), \(w=1-s^2-t^2\), where the disk projection of Haar is uniform and the conditional angle uniform. All marginal weights depend only on s,t. Transverse angular frequency m≥0 therefore separates the cap Gram matrices. A polynomial basis of the complex m-block with phase \(e^{im\theta}\) is \(w^{m/2}s^p t^q e^{im\theta}\), \(p,q\ge0,\ p+q\le J-m\). For m>0 one can use real sine and cosine versions normalized by square root 2, giving identical real blocks. The dimension per block is \(n_m=(J-m+1)(J-m+2)/2\), so J10 gives a largest block of 66 and 55 for m=1. Ordering this basis by total degree \(m+p+q\) and Haar orthonormalizing makes the cap coefficients diagonal, since the orthogonal complement of all lower polynomial degrees is the corresponding harmonic degree. The complete dimension is \(n_0+2\sum_{m=1}^J n_m=506\).

For a real orthonormal harmonic block H, the Gram matrices are
\[
 G_X=E_{A_b}[HH^\top/F_d],\qquad G_Y=E_{A_d}[HH^\top/F_b].
\]
The cap diagonal coefficient matrix C has entries \(Z(\beta)\rho_j\) at harmonic degree j. In any nonorthogonal polynomial block one may transform C accordingly. The cap singular values of that block equal those of \(G_X^{1/2} C G_Y^{1/2}\). To certify a strict threshold t>0, use the inertia of
\[
 B(t)=
 \begin{pmatrix}
 t G_X&G_X C G_Y\\
 G_Y C^\top G_X&t G_Y
 \end{pmatrix}.                                                   \tag{3}
\]
The Gram matrices are positive definite; congruence by their inverse square roots gives diagonal blocks tI and off-diagonal block \(G_X^{1/2} C G_Y^{1/2}\). Thus the negative index counts singular values above t, with absence of zero pivots excluding equality. Count the m=0 block once and m>0 blocks twice. At most one negative in total certifies that the second singular value lies below t. At least two certify that it is above t. Matrices for (3) have size at most 132 in J10. Exact interval LDL with verified nonzero sign pivots can perform this test without matrix square roots or an approximate subtraction of the constant mode.

All block Gram entries can be assembled from only 231 disk moments of total degree ≤20 for each weight, expanding \(w^m\). In particular the two-dimensional disk method does not require a three-sphere point cloud. The untruncated direct Fourier kernel in the same disk decomposition is \(e^{\beta(s s'+t t')}I_m(\beta\sqrt{ww'})\) times the exact marginal factors, which is an alternative independent diagnostic.

## 4. Certified positive disk quadrature

For J10, \(1/13<F_b,F_d<13\) by (1). Each F is a known polynomial on the disk, given explicitly by
\[
 F_d(x)=Z(\beta)\sum_{j\le J}(j+1)\rho_j(\beta)\rho_j(|d|)
                                       U_j(x\cdot\widehat d).
\]
At d=0 use the continuous value. To avoid a singular numerical evaluation near d=0, write each harmonic expectation using the homogeneous harmonic polynomial at d times \(\rho_j(|d|)/|d|^j\). The latter is \(2^{-j}\) times a ratio of positive factorial power series in \(|d|^2/4\). The case j=0 is constant.

There is a polynomial approximation to the Gram weight with a uniform relative error at most \(\delta=10^{-4}\). For reciprocal of any such \(F\in[1/13,13]\) put \(z=(13F-85)/84\). The Poisson/Chebyshev identity gives
\[
 1/F=1+2\sum_{j\ge1}(-6/7)^j T_j(z).
\]
Truncating at 100 costs absolute error at most \(14(6/7)^{101}\), so relative error is less than \(182(6/7)^{101}<5\cdot10^{-5}\). Approximate the exponential of the onsite field by Taylor degree 48, costing relative error at most \(e^{2B}B^{49}/49!<4\cdot10^{-11}\) for B≤6.4. For this last bound \(B^{12}/12!<40\), the subsequent 13 ratios are at most 1/2, the next 24 at most 1/4, and \(e^{2B}<2\cdot10^6\). The product approximant, divided by the exact linear-tilt normalizer, has the stated relative error. Its disk degree is at most \(100J+48=1048\).

For disk products of block polynomials the additional degree is at most 20. A positive disk quadrature exact through degree \(P=1068\) suffices. Use polar coordinates in the disk with \(u=s^2+t^2\) uniform in [0,1] and uniform angular circle. Use N=1069 equally spaced angles, exact for the Fourier frequencies of all such monomials. After angular integration surviving terms are polynomials in u of degree at most 534. Gauss-Legendre n=268 on [0,1] is exact through 535. This gives 286,492 nodes, all with positive weights. Nodes/weights, coefficients and exponentials can be enclosed by independent directed interval evaluation, root isolation and the positive series. The polynomial approximation is needed only to prove quadrature error; it need not be expanded or evaluated.

If \(G^Q\) denotes the Gram evaluation with that quadrature using the true cap weight, then the polynomial sandwich and exact polynomial integration imply
\[
 \kappa^{-1}G^Q\preceq G\preceq\kappa G^Q,\qquad
 \kappa=\frac{1+\delta}{1-\delta}.                                 \tag{4}
\]
Apply the relative sandwich to each test polynomial squared under both integral and positive quadrature, and use exactness of the product with the approximate weight. This avoids a factor depending on block size or conditioning. If both Grams obey (4), every singular value computed with true cap Grams lies between \(\kappa^{-1}\) and \(\kappa\) times the corresponding quadrature singular value. For the upper bound factor the exact block through the quadrature block with left and right factors of norms at most \(\sqrt\kappa\), using (4); reverse for the lower bound. An interval inertia test (3) with the quadrature Grams can establish the needed directed singular-value threshold without estimating a Gram inverse.

In a field box of total perturbation radius \(\delta_f\) in the two Euclidean fields from a node, use \(\eta_f=2\delta_f\) for the PAIR1c density-ratio stability. If t is a certified upper threshold for the second singular value with the quadrature Grams at that node, the box is certified when
\[
   e^{\eta_f}\frac{1+\epsilon}{1-\epsilon}\frac1{1-\kappa^2t^2}
        <\frac43.                                                 \tag{5}
\]
One can also certify it using the direct exact-kernel bound \(\kappa t+2\epsilon/(1-\epsilon)+e^{\delta_f}-1<1/2\) from §2. Conversely a verified lower threshold t on the second quadrature singular value proves a genuine pointwise counterexample if
\[
  \frac{1-\epsilon}{1+\epsilon}
        \frac1{1-(t/\kappa)^2}>\frac43 .
\]
Keep strict inequalities and verified interval pivot signs; an interval ambiguity leaves that box unresolved.

## 5. Prospective computational route

The field parameter space is three-dimensional, so a very fine uniform parameter grid can be prohibitively large. A loose floating disk quadrature and harmonic cap can screen for maximal candidates and parameter boxes with margins for adaptive splitting. It supplies neither a uniform proof nor a pointwise rigorous counterexample. For eventual certification retain the exact cap and positive high-order quadrature above, compute the common disk moments, and certify the smaller inertia blocks. Where the monomial basis is poorly conditioned, change to a numerically stable basis with an independently certified invertible transformation, e.g. orthonormalization by exact Haar polynomial inner products. The coarse diagnostic protocol is in the separate registration. There are no numerical outputs in this design.
