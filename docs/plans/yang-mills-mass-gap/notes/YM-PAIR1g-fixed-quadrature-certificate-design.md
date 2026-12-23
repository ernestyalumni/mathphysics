# YM-PAIR1g. A uniform directed quadrature and small-matrix certificate for the rational field nodes

**Status.** Prospective paper design, December 23, 2026. Depends on the actual normalized singular operator and directed one-node design at 38a8e414b, its review 6e474e90, and the exterior-square interpolation at d081ff1b8. The target is \(\rho(b,d)<.4924\) at each retained field node. The design is uniform for rational Cartesian planar fields \(|b|,|d|\le32/5\) and \(\beta=11949/5000\). No field, discrete Gram, or singular value was evaluated for this note. The rational scalar budgets below were checked by integer inequalities. Implementation, independently authored controls, registration, and directed acquisitions remain open.

## 1. A thin central cap with an explicit uniform tail

Use probability Haar on both copies of \(S^3\). Retain the actual marginal denominators in \(S=M_{\sqrt{W_X}} K M_{\sqrt{W_Y}}\), where
\[
 W_X(x)=e^{b\cdot x}/Z(|d+\beta x|),\qquad
 W_Y(y)=e^{d\cdot y}/Z(|b+\beta y|),\qquad K(x,y)=e^{\beta x\cdot y}.
\]
The normalization reviewed at 6e474e90 gives \(\|S\|=1\), and its second singular value is the actual maximal correlation. In the degree \(j\) sphere harmonics the multiplier of the central kernel is
\[
 d_j=(\beta/2)^j\sum_{k\ge0}\frac{(\beta^2/4)^k}{k!(k+j+1)!},\qquad
 K(x,y)=\sum_{j\ge0}(j+1)d_j U_j(x\cdot y).
\]
The addition theorem in probability Haar normalization has diagonal \((j+1)^2\) on degree \(j\). Keep \(J=10\), truncating the positive series for each retained \(d_j\) through \(k=12\). Denote the rational coefficients by \(\widehat d_j>0\).

For \(\beta\le12/5\) and \(j\ge11\),
\[
 d_j\le \frac{(6/5)^j}{(j+1)!}\exp\!\left[\frac{36}{25(j+2)}\right]
 \le\frac98\frac{(6/5)^j}{(j+1)!}.
\]
The first inequality uses \((k+j+1)!\ge(j+1)!(j+2)^k\). For the second use \(e^v\le1/(1-v)\) and \(v\le36/325\), giving \(325/289<9/8\). The successive ratio of \((j+1)^2(6/5)^j/(j+1)!\) is \((6/5)(j+2)/(j+1)^2\le13/120<1/9\). Also \(e^\beta<12\), for example by a positive Taylor upper bound \(e^{4/5}<9/4\) and cubing. Since \(|U_j|\le j+1\), the omitted degrees have relative kernel error at most
\[
 12(9/8)^2\,12(6/5)^{11}/11! .
\]
For a retained degree the ratio after the first omitted scalar-series term is less than \(1/2\). Thus its omitted coefficient is at most \(2(6/5)^{10}(36/25)^{13}/(13!14!)\), uniformly in \(0\le j\le10\). The sum of the degrees' squared multiplicity factors is \(\sum_{j=0}^{10}(j+1)^2=506\). Adding the coefficient charge gives the exact rational comparison
\[
 12(9/8)^2\,12(6/5)^{11}/11!
 +24\cdot506(6/5)^{10}(36/25)^{13}/(13!14!)
 <1/25000=:\epsilon_0.
\]
This tightens the sufficient relative-error budget of the earlier one-node design. The signed kernel error is pointwise dominated by \(\epsilon_0 S\) after multiplication and taking absolute values, so it has operator norm at most \(\epsilon_0\). The singular-value additive charge is paid once.

## 2. Direct approximation of the reciprocal of the true denominator

The previous design bounded a polynomial reciprocal of a truncated normalizer. Here a lower-cost uniform degree follows by analyticity of the exact normalizer. Define \(F_a(s)=Z(\sqrt{a^2+\beta^2+2a\beta s})\), in its entire power-series interpretation as a function of complex \(s\), with \(a\ge0\). Let \(w\) range over the closed annulus \(5/9\le |w|\le9/5\), and \(s=(w+w^{-1})/2\). With complex field
\[
 h_w= a e_1+\beta\left[\frac{w+w^{-1}}2e_1+
                     \frac{w-w^{-1}}{2i}e_2\right],
\]
the sphere moment series gives \(F_a(s)=\int e^{h_w\cdot x}\,dx\). Indeed the identity with the radial power series holds for real fields by rotations and extends term by term as a polynomial identity in complex field coordinates. The bilinear square \(h_w\cdot h_w=a^2+\beta^2+2a\beta s\). Writing \(w=e^{\xi+i\theta}\) gives \(|\operatorname{Im}h_w|=\beta|\sinh\xi|\), independently of \(a,\theta\). Hence
\[
 |\operatorname{Im}h_w|\le(12/5)(9/5-5/9)/2=112/75=:q.
\]
Since \(q<3/2<\pi/2\), \(\cos(\operatorname{Im}h_w\cdot x)\ge\cos q>1/16\). The strict rational lower bound is obtained from \(1-q^2/2+q^4/24-q^6/720>1/16\), the alternating Taylor lower sum. Jensen's inequality for the real field gives \(\int e^{\operatorname{Re}h_w\cdot x}\,dx\ge1\). Consequently \(\operatorname{Re}F_a(s)>1/16\) throughout the annulus image. The reciprocal is analytic there, including a neighborhood of the closed annulus after composition with \(s(w)\), and has absolute value bounded by 16. This proof also covers \(a=0\), when the reciprocal is constant.

The Laurent coefficients on \(|w|=9/5\) and its reciprocal circle are bounded by \(16(5/9)^{|k|}\). Symmetry under \(w\mapsto w^{-1}\) gives the real Chebyshev expansion of \(1/F_a\). Its degree-44 truncation \(R_{44}(s)\) has uniform absolute error at most
\[
 2\cdot16\,(5/9)^{44}/(9/5-1)=40(5/9)^{44}.
\]
No coefficients of this approximation need to be formed. For real fields of length at most \(32/5\), the actual normalizer length is at most \(44/5\), hence the series variable \(z=|d+\beta x|^2/4<20\). Its positive series yields
\[
 Z\le\sum_{k=0}^{16}\frac{20^k}{k!(k+1)!}
     +\frac{16}{15}\frac{20^{17}}{17!18!}<512.
\]
The tail ratio after term 17 is at most \(20/(18\cdot19)<1/16\). Thus the reciprocal polynomial has relative error less than \(512\cdot40(5/9)^{44}<2\cdot10^{-7}\). For the numerator keep the degree-36 Taylor polynomial of \(e^{b\cdot x}\). Its relative error is bounded by
\[
 e^{2|b|}|b|^{37}/37! \le 10^6(32/5)^{37}/37! <10^{-7}.
\]
Here \(e^{2|b|}<e^{13}<10^6\) follows from \(e<11/4\). Both approximants are strictly positive on the real disk. Their product is a real polynomial of total degree at most 80 in fixed Cartesian coordinates \(x_1,x_2\). Indeed \(s=d\cdot x/|d|\) is linear for any nonzero \(d\), irrespective of whether its coefficients are rational. At \(d=0\) the denominator is constant. The product approximates the actual weight \(W_X\) with relative error \(\delta<4\cdot10^{-7}\); the same reasoning applies to \(W_Y\). Neither weights nor nodes need to be evaluated in rotated field-axis coordinates.

## 3. One positive disk rule for all fields and all Gram entries

Write \(z=x_1^2+x_2^2\in[0,1]\), \(\theta=\arg(x_1+i x_2)\). Haar projection onto the first two coordinates has probability measure \(dz\,d\theta/(2\pi)\). Use 26 Gauss-Legendre nodes \(z_i\) and normalized positive weights \(v_i\) on \([0,1]\), and 102 equally spaced angles \(2\pi k/102\). This gives 2652 common nodes \(p_i=(\sqrt z\cos\theta,\sqrt z\sin\theta)\) with positive product weights \(\lambda_i\) summing to one (the combined index is used below). For any Cartesian polynomial of total degree at most 100, each angular Fourier frequency has absolute value at most 100. The equispaced angular rule integrates it exactly. Only the zero frequency remains, which comes from even total degrees and is polynomial in \(z\) of degree at most 50. The radial rule is exact through degree 51. Thus the full disk rule is exact through total degree 100.

In a fixed transverse angular frequency \(m\) with cap \(J=10\), a squared block test is a polynomial in the disk variables of total degree at most \(2J=20\), because its common \((1-z)^{m/2}\) factor is squared. Apply the rule to this square times the degree-80 weight approximant from Section 2. The exact resulting integral also equals the discrete sum, with both within relative factors \(1\pm\delta\) of the corresponding true positive-weight quantities. Therefore for each of the exact weighted Gram \(G\) and the same-weight discrete Gram \(Q\),
\[
 \kappa^{-1}Q\preceq G\preceq\kappa Q,\qquad
 \kappa=(1+\delta)/(1-\delta)<1+10^{-6}.
\]
This is a form comparison, with no bound on the coefficients of the test polynomial required. It includes complex tests by summing real and imaginary squares. It does not rely on numerical Gaussian quadrature convergence. The exact positive rule has already integrated a uniformly valid polynomial comparison. Evaluation of the approximate reciprocal is unnecessary.

## 4. Orthonormal block basis and shared low-degree moments

Use the separated coordinates \(x=(\sqrt z\cos\theta,\sqrt z\sin\theta,\sqrt{1-z}\cos\varphi,\sqrt{1-z}\sin\varphi)\) on \(S^3\). For nonnegative transverse frequency \(m\), plane frequency \(\ell\ge0\) and radial degree \(k\ge0\), put \(j=m+\ell+2k\le J\) and
\[
 \psi_{m,\ell,k}(z,\theta)
 =c_{m,\ell,k}(1-z)^{m/2}z^{\ell/2}
       P_k^{(m,\ell)}(2z-1)\,a_\ell(\theta),\qquad
 c_{m,\ell,k}^2=\frac{(j+1)k!(k+m+\ell)!}{(k+m)!(k+\ell)!}.
\]
Here \(a_0=1\), and at \(\ell>0\) take both \(\sqrt2\cos\ell\theta\) and \(\sqrt2\sin\ell\theta\). Jacobi orthogonality on \([0,1]\) with weight \(z^\ell(1-z)^m\) gives precisely this normalization. Multiplication by \(e^{im\varphi}\) gives orthonormal sphere harmonics of degree \(j\). This follows by substitution into the sphere Laplacian \(4\partial_z[z(1-z)\partial_z]+z^{-1}\partial_\theta^2+(1-z)^{-1}\partial_\varphi^2\) and the Jacobi equation, with eigenvalue \(-j(j+2)\). Regularity at the two endpoint circles follows from the displayed angular powers. Dimensions over the disk at fixed \(m\) are \(n_m=(J-m+1)(J-m+2)/2\). The negative transverse frequency duplicates each positive-frequency block, and the weights depend only on the disk. Thus the central matrix \(D_m\) is diagonal with entries \(\widehat d_j\), and the full finite-cap singular list is the union of the block singular lists with multiplicities one for \(m=0\), two for \(m>0\). Its dimension is \(66+2\cdot220=506\).

Replacing the raw monomial Grams with these orthonormal unweighted features avoids near-axis degeneracy. The weighted block singular matrix has the same singular values as \(G_X^{1/2}D_m G_Y^{1/2}\) by polar decomposition of the two feature maps.

Let \(\chi_\alpha\), \(\alpha=1,\ldots,231\), be the corresponding \(m=0\) unweighted disk basis through degree 20. Products of any two real \(\psi\)'s in the same block have exact polynomial expansion
\[
 \psi_a\psi_b=\sum_\alpha c_{ab\alpha}\chi_\alpha,\qquad
 c_{ab\alpha}=\int\psi_a\psi_b\chi_\alpha\,dD,
\]
where \(dD\) is uniform probability on the disk. The angular product has at most two absolute frequencies (sum and difference), each with a single cosine or sine type for the chosen pair. For each such frequency, radial degrees at most ten suffice through total degree 20. At most 22 entries per product can therefore be nonzero.

The coefficients can be constructed independently of every field. Expand
\[
 P_k^{(m,\ell)}(2z-1)=
 \sum_{i=0}^k {k+m\choose i}{k+\ell\choose k-i}(z-1)^{k-i}z^i
\]
and express \(z^{\ell/2}\cos\ell\theta\), \(z^{\ell/2}\sin\ell\theta\) as the real and imaginary parts of \((x_1+i x_2)^\ell\). The combined \((1-z)^{m/2}\) factors multiply to \((1-z)^m\). After factoring the positive square-root normalizations the polynomial has rational coefficients. Integrate its Cartesian monomials by
\[
 \mathbb E_D[x_1^{2a}x_2^{2b}]
 =\frac{(1/2)_a(1/2)_b}{(a+b+1)!},
\]
with odd moments zero. This gives exact algebraic \(c_{ab\alpha}\) with a rational factor and a square root of a positive rational. Angular and degree exclusions give exact zeros; within their potential support exact rational factors decide all further zeros. The expansion follows from orthonormal completeness for disk polynomials through degree 20. It can be checked separately by matching the original polynomial after factoring its normalizations.

At each field and for each side only the shared moments
\[
 \mu_\alpha=\sum_i\lambda_i W(p_i)\chi_\alpha(p_i)
\]
are needed. Then \(Q_{ab}=\sum_\alpha c_{ab\alpha}\mu_\alpha\) exactly. There are 6292 upper-triangle entries across the eleven distinct blocks, since \(\sum n_m^2=12298\) and \(\sum n_m=286\). This also gives a common deterministic sparse coefficient table.

Two uniform norm bounds will be useful below. Each individual disk feature corresponding to sphere degree \(j\) has absolute value at most \(j+1\), by the probability-Haar addition theorem and the unit-modulus transverse phase. Hence \(\|c_{ab,\cdot}\|_2=\|\psi_a\psi_b\|_{L^2(dD)}\le11\). For any unit coefficient vector in one block, \(f=\sum_a x_a\psi_a\) has \(L^2(dD)\) norm one and \(\|f\|_\infty\le\sqrt{506}\), by the reproducing sum over degrees through ten. In particular the coefficient vector of \(|f|^2\) in the \(\chi\) basis has norm at most \(\sqrt{506}\).

## 5. Deterministic enclosure tables and per-node weight intervals

The fixed disk rule and the two basis tables can be frozen once, with dyadic or rational interval certificates before any field evaluations. Isolate the 26 distinct roots of the ordinary \(P_{26}\) on \((-1,1)\) by disjoint rational sign-changing brackets, shrink them and use \(z=(1+t)/2\). Their normalized radial weights equal \(1/[(1-t^2)(P_{26}'(t))^2]\), with positive lower bounds verified by intervals. The degree and the 26 disjoint brackets account for all simple roots. All angle values can be enclosed by a rational Machin identity for \(\pi\) and directed sine/cosine Taylor remainders, exploiting exact symmetries, with the square roots of \(z\) and other positive rational or interval factors bounded by directed square-root bisection. Use the finite binomial formula above for basis evaluation. Interval precision in table construction can be increased before sealing until the prescribed tolerances are met, including cancellation in signed polynomials. This is one-time table work.

For each combined node seal exact enclosing intervals for its two Cartesian coordinates and positive \(\lambda_i\), narrow enough for the weight procedure below. Precompute binary64 centers \(\widehat B_{\alpha i}\) for \(B_{\alpha i}=\lambda_i\chi_\alpha(p_i)\) and require the directed verification
\[
 |\widehat B_{\alpha i}-B_{\alpha i}|\le 2^{-47}\lambda_i .
\]
For an interval for \(B_{\alpha i}\), it suffices to compare both endpoint discrepancies to \(2^{-47}\) times the certified lower bound on \(\lambda_i\). This tolerance accommodates binary64 rounding since \(|\chi_\alpha|\le21\), while the actual interval is evaluated at higher precision. For each nonzero coefficient \(c_{ab\alpha}\) seal a binary64 center with verified relative error at most \(2^{-50}\); all zeros are exact from the rational coefficient proof. A nonzero coefficient whose interval crosses zero must be resolved at higher precision. Freeze both interval and center schemas, their basis order, and hashes. The certificate should be independently reproducible from the algebraic definitions.

For each rational Cartesian field, evaluate the exact weight through positive or enclosed scalar functions at the fixed nodes. The exponent \(t=b\cdot p_i\) satisfies \(|t|\le32/5\). Evaluate the degree-18 Taylor series for \(e^{t/16}\) in intervals, using the absolute tail at \(|t/16|\le2/5\) bounded by \((50/49)(2/5)^{19}/19!\), then square four times. Require a positive lower bound before squaring. This avoids relying on uncertified library exponential behavior. For the denominator argument \(z_*=(|d|^2+\beta^2+2\beta d\cdot p_i)/4\), evaluate the rational field expression on the node interval and intersect with \([0,20]\), a proven enclosing domain. The positive series for \(Z\) through term 32 has absolute tail at most \((50/49)20^{33}/(33!34!)\), because the later term ratios are less than \(1/50\). Divide the positive numerator and denominator intervals. The resulting \(W_i\in[l_i,u_i]\) must have a binary64 center \(\widehat W_i\) satisfying the exact two comparisons
\[
 (1-2^{-48})u_i\le\widehat W_i\le(1+2^{-48})l_i.
\]
These test a relative error \(2^{-48}\) against the true weight. Use directed extended precision or arbitrary-precision dyadic arithmetic for the scalar enclosures, increasing precision or using a separately registered fallback if the comparison fails. Both numerator sides, the exact denominator choices, sign, and finite representation are essential. No Taylor or denominator truncation error is omitted from the intervals.

Choose \(U\) separately for each side as a power-of-two upper bound for all verified upper weight endpoints. Uniformly \(W\ge e^{-32/5}/512>2^{-19}\) on the disk and \(W\le e^{32/5}<1024\). The latter follows, for example, from \(e^6<(11/4)^6\) and \(e^{2/5}\le5/3\). Thus \(U\) can be bounded by 1024 (also cap the interval endpoints by this analytic bound). The use of a field-specific discrete upper bound is permitted because the continuous-to-discrete comparison has already been paid in Section 3.

## 6. Reproducible floating contractions with a directed Gram-radius proof

This step uses only explicitly ordered binary64 arithmetic, round to nearest, with unit roundoff \(u=2^{-53}\). A dot product is formed by multiplying its entries, padding the list with exact zeros to the next power of two, and using a balanced pairwise sum. No uncontrolled floating reduction or lower-precision accumulation is used. For products plus depth \(d-1\) in the addition tree, the absolute rounding error is at most \(\gamma_d\) times the sum of the absolute exact products, with \(\gamma_d=du/(1-du)\), by repeated application of the scalar relative-error rule. The moment dots have 2652 terms, so \(d=13\) and \(\gamma_d<2^{-49}\). The coefficient dots have at most 231 terms even if stored densely, so \(d\le9\) and again \(\gamma_d<2^{-49}\). With gradual underflow, each elementary underflow rounding also costs at most \(2^{-1074}\) absolutely. Across these bounded trees this contribution is below \(2^{-1000}\). All magnitudes in these particular dots are bounded by the preceding tables and \(U\le1024\), so overflow is excluded. A different reduction order requires its own directed charge.

Let \(\widehat\mu_\alpha\) be the computed dot of \(\widehat B_{\alpha i}\widehat W_i\). Discrete exactness gives \(\sum_i\lambda_i\chi_\alpha(p_i)^2=1\), hence \(\sum_i\lambda_i|\chi_\alpha(p_i)|\le1\). The input error in the dot is bounded by
\[
 U\left[2^{-47}(1+2^{-48})+2^{-48}\right],
\]
and \(\sum_i|\widehat B_{\alpha i}\widehat W_i|
 \le U(1+2^{-47})(1+2^{-48})\). Including the balanced-dot error yields the strict uniform bound
\[
 |\widehat\mu_\alpha-\mu_\alpha|\le U\,2^{-46}.
\]
The underflow budget fits with room because \(U>2^{-19}\). Also the discrete orthonormality of the \(\chi\) basis gives \(\|\mu\|_2\le(\sum_i\lambda_i W_i^2)^{1/2}\le U\), and thus \(\|\widehat\mu\|_2\le(1+2^{-40})U\).

First replace the exact moments by the computed moments but leave the product coefficients exact. For every block and unit coefficient vector, the quadratic form error is bounded by the coefficient norm of \(|f|^2\) times \(\|\widehat\mu-\mu\|_2\); this is at most \(343\,U\,2^{-46}\) since \(\sqrt{506\cdot231}<343\). Next compute each upper-triangle entry using the rounded sparse product coefficients and balanced dots, mirroring it to a symmetric dyadic \(\widehat G\). The coefficient relative errors and dot rounding cost at most \(2^{-48}\|c_{ab,\cdot}\|_2\|\widehat\mu\|_2+2^{-1000}\) per entry. For the symmetric matrix this entrywise uniform bound gives an operator-norm charge at most \(66\cdot11\,2^{-48}(1+2^{-40})U+66\cdot2^{-1000}\). Summing the two matrix charges gives
\[
 \|Q-\widehat G\|\le e_G:=U\,2^{-36},
\]
since \(343\,2^{-46}+66\cdot11\,2^{-48}(1+2^{-40})+66\cdot2^{-981}<2^{-36}\), using \(U>2^{-19}\) for the last term. In particular this bound uses Parseval and the reproducing norm for the signed moment contractions instead of amplifying every entry by the full feature dimension.

Form an upper matrix \(X\) for each source-side discrete Gram by setting \(X=\widehat G+e_G I\), with each diagonal addition rounded upward if a binary64 stored matrix is desired. Define \(Y\) similarly for the other side. Such outward additions preserve the matrix order. These symmetric matrices satisfy \(Q_X\preceq X,\ Q_Y\preceq Y\) exactly, so they are positive definite (the positive disk quadrature integrates the unweighted feature Gram exactly). No numerical Cholesky is required for that conclusion. Exact denominators and the positive quadrature proof now give \(G_X\preceq\kappa X,\ G_Y\preceq\kappa Y\). The singular-value product inequality therefore bounds each of the actual cap block singular values by \(\kappa\) times the corresponding singular value of \(X^{1/2}D_m Y^{1/2}\), including multiplicity after taking the ordered union.

## 7. Small symmetric comparisons without full rational determinants

Choose \(t_*=9847/20000=.49235\). The exact scalar end budget is
\[
 (1+10^{-6})t_*+1/25000=.49239049235<.4924 .
\]
It suffices to prove that at most one of the singular values of the upper matrices' combined blocks is greater than \(t_*\).

For a given block write \(D=D_m\), exact rational diagonal. Form a candidate binary64 Cholesky factor \(L\) of the upper Gram \(Y\), interpreted as an exact dyadic proposal. Verify an upper bound \(r_Y\) on \(\|Y-LL^T\|\) by directed products and the maximum absolute row sum of the symmetric residual. Use a directed row-sum bound \(B_X\) on \(\|D X D\|\). Since \(D X D\) is positive semidefinite, the squared singular eigenvalues of \(X^{1/2}D Y^{1/2}\) are those of \((D X D)^{1/2}Y(D X D)^{1/2}\). Replacing \(Y\) by \(LL^T\) changes these eigenvalues by at most \(B_Xr_Y\), by the symmetric eigenvalue perturbation inequality. The replaced matrix has precisely the eigenvalues of \(L^T D X D L\), including zero multiplicities. No invertibility or computed accuracy of \(L\) is assumed.

Compute a symmetric dyadic center \(A_0\) for \(L^T D X D L\) and a certified operator error \(r_A\) by the same interval product and row-sum comparisons. For example with entry interval radii \(R_A,R_B\) and binary64 centers \(A_c,B_c\), a product-center radius is bounded entrywise by
\[
 |A_c|R_B+R_A|B_c|+R_AR_B+\gamma |A_c||B_c|+\text{underflow charge},
\]
where \(\gamma\) is the proved error for the chosen center dot order, and the nonnegative auxiliary sums are performed with outward rounding. This formula encloses the exact rational coefficients of \(D\) as well. For a symmetric result use one interval triangle mirrored. All numerical proposals must be finite and the directed products must succeed.

Put \(\eta=r_A+B_X r_Y\), with all products and sums enclosed upward. A conservative prospective computation budget is \(\eta\le10^{-6}\) on squared singular values, and \(\tau=t_*^2-\eta>0\). By the preceding bounds, any eigenvalue of the true upper squared singular matrix exceeding \(t_*^2\) requires the corresponding ordered eigenvalue of \(A_0\) to exceed \(\tau\). The direction of this threshold subtraction is important.

To prove the latter count, a floating eigensolver merely proposes a dyadic matrix \(V\) (approximately orthogonal eigenvectors). Verify \(\|V^TV-I\|_\infty<1\) by symmetric directed row sums, proving invertibility. Enclose \(H=V^T(\tau I-A_0)V\) by directed products. In each row prove the strict inequality \(|H_{ii}|>\sum_{j\ne i}|H_{ij}|\), including the sign of \(H_{ii}\), using the verified interval endpoints. The homotopy scaling the off-diagonal part from zero to one remains nonsingular by strict diagonal dominance, so its inertia is the diagonal inertia. Congruence by the invertible \(V\) preserves inertia. Thus these simple directed comparisons certify the number of eigenvalues of \(A_0\) greater than \(\tau\). All \(m>0\) blocks must have no negative sign, because even one would count twice. The \(m=0\) block may have at most one negative sign. This proves the node bound with the exact scalar budget above. Strict dominance or the budget may fail; this yields an unresolved block and permits a separately registered higher-precision or exact-rational inertia fallback.

This procedure uses rigorous checks of all floating proposals. It pays the actual Gram, matrix-product, and Cholesky residuals without any full rational determinant. It does not require an accurate computed small singular value, a simple leading singular vector of the approximated cap, or a bound on the condition number of all true weighted Grams.

## 8. Prospective work and controls

The shared quadrature-basis table has \(2652\cdot231=612612\) entries. Forming all moments needs that many multiplication terms per side and field. The sparse coefficient table has at most \(6292\cdot22=138424\) entries and corresponding contraction terms. At 1551 nodes this gives at most 8,226,504 scalar weight intervals, about 1.90 billion moment-product terms and 0.43 billion sparse Gram-product terms; at 1391 nodes these counts decrease linearly. The remaining matrix products and eigensolvers involve only the eleven block sizes, largest 66, with \(\sum n_m^3\le66\cdot12298\). The fixed node/moment construction amortizes over all fields and avoids evaluating all pair feature products in all fields. These are design operation counts without measured timing, accuracy or resource claims. A fast implementation may batch operations if its stated directed reduction and interval guarantees remain valid.

Register before execution the precise Cartesian field list, cap coefficient recipe, table ordering and hashes, exact scalar errors, node and coefficient enclosure precision/retries, balanced-dot path, matrix-product interval procedure and fallback limits, final threshold and independent reader. Each field receipt should preserve every block's radii, directed inertia decisions and multiplicities, exact scalar comparison and any unresolved status. Synthetic controls should include:

* Probability-Haar constant weight and exact disk moments, plus positive rational polynomial weights with mixed Cartesian terms, checking the shared product coefficients against direct integration. Include all sparse angular-frequency products, zero support and real multiplicities. An alternate reader can use exact Cartesian integration or the denominator-axis rule in 38a8e414b.
* At synthetic couplings distinct from the target (for example \(\beta=0\) and \(\beta=1\)), the independent-pair rank-one kernel, known zero-field central singular multiplicities, collinear/noncollinear coordinates and invariance under simultaneous rational planar rotations. These test marginal normalization, correct denominator choices, and both weights. They are not evaluations of any target field node.
* Fixed node tables with deliberate corruption of an angle, radial positive weight or algebraic coefficient; signed cancellation and near-zero polynomial moments must still be enclosed by the predetermined interval and balanced-dot proof. Verify the symmetric matrix radius also on dependent or widely scaled test data.
* Manufactured small diagonal and rotated singular systems with one exceptional top mode, a positive-frequency doublet above threshold, a zero central coefficient, and a threshold equality. An unresolved near-zero pivot must not be counted as a success. Test a singular \(V\), erroneous Cholesky proposal, and omitted product-radius charge. The certified count for strict-sign fixtures should agree with independently computed exact inertia.

Successful controls, separately frozen reduction and alternate-family validation are required before relying on any directed node result. Even if all retained nodes pass the stated directed threshold, the resulting uniform pair bound would rely on the separately reviewed exterior-square interpolation and cover. The actual large-block exposure, running-coupling analysis and physical gap remain separate open steps.
