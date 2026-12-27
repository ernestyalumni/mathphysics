# YM-PAIR1. Independent audit of the uniform two-link prediction odds

Reviewed a7a30b89f3c0f78ebdc98388a13af999f2190f2c, Sections 1–4. Verdict **ACCEPT** for the actual normalized S³ pair with arbitrary four-vector external fields and \(119/50\le\beta\le12/5\). Independent same-family paper review, December 23, 2026. The proof gives the stated \(41\beta^2/240\le123/125\) odds. No numerical experiment.

## 1. Scalar tilt and Riccati comparisons

Writing \(w=1-t^2\), integration of \((w^{3/2}e^{rt})'\) gives \(r E_r(1-t^2)=3A(r)\). Differentiating the mean yields \(A'(r)=1-A^2-3A/r\). The series derivative \(Z'(r)/r\) is the original normalized positive series with each coefficient multiplied by \(1/(4+2j)\), after shifting its index by one. This verifies (3). Its derivative in the logarithm of \(r^2/4\) is the covariance of the decreasing function \(1/(4+2j)\) with the increasing index \(j\), and is nonpositive. Thus \((A/r)'\le0\), so \(A'\le A/r\le1/4\). The axial variance is strictly positive at finite tilt. Rotational invariance of the three transverse components gives their common covariance eigenvalue \(E_r(1-t^2)/3=A/r\); at zero all four eigenvalues are \(1/4\). This proves the full covariance bound uniformly in the tilt field.

For the comparison \(B=r/(c+s)\), put \(d=4-c\), \(s=\sqrt{r^2+d^2}\). Then \(B'=(c+d^2/s)/(c+s)^2\), and the numerator of the residual \(B'-(1-B^2-3B/r)\) is

\[
 4c-c^2-d^2+d^2/s-(2c-3)s.
\]

It equals \((s-3)^2/s\) when \(c=1\), and \(-5/2+25/(4s)\le0\) when \(c=3/2\). For \(e=B-A\), subtracting the Riccati equations gives the exact first-order residual equation in the source. Its positive integrating factor on \(r>0\) is \(r^3\exp(\int_0^r(A+B))\). Both \(A\) and \(B\) are \(O(r)\) at zero, so the factor times \(e\) tends to zero there. Integrating from the limiting endpoint gives the respective residual signs without a singular initial-value assumption. The lower and upper inequalities (4), including their continuous zero-field values, follow.

## 2. The linear tilt spectral comparison

The sphere disintegration has axial density proportional to \(\sqrt w e^{at}\), uniform independent angular \(S^2\) variable, and round metric energy \(w|F_t|^2+w^{-1}|\nabla_\omega F|^2\). The axial operator is \(L_a=w\partial_t^2+(-3t+aw)\partial_t\). Spherical-harmonic decomposition in the angular variable diagonalizes both variance and energy (with the constant removed from the radial mean). The rotationally invariant subspace reduces the self-adjoint elliptic generator on the compact sphere. Thus its nonconstant radial eigenfunctions of positive eigenvalue suffice for the radial gap.

Differentiating \(-L_af=\lambda f\), with \(g=f'\), gives \((-L_{1,a}+3+2at)g=\lambda g\) and \(L_{1,a}=w\partial_t^2+(-5t+aw)\partial_t\). This generator is symmetric in \(m_{1,a}\propto w^{3/2}e^{at}dt\). The positive test \(u=e^{-2at/5}\) has \(u'/u=-2a/5\), \(u''/u=4a^2/25\). Its transformed potential is \(3+6a^2w/25\). This checks the radial derivative comparison at every real \(a\).

Endpoint regularity for this derivative can be seen directly. Near either pole a smooth rotationally invariant ambient eigenfunction, restricted to the transverse-radius coordinate \(s\), is a smooth even function \(\psi(s)\). Here \(s=\sqrt{1-t^2}\) and \(f(t)=\psi(s)\). For instance \(\psi'(s)/s\) is smooth even and bounded by its integral representation using \(\psi''\). Its derivative divided by \(s\) has the same property. Consequently \(f'=-t\psi'(s)/s\) and \(f''\) are bounded to the poles. The radial derivative equation integrated against \(g\) has no boundary term because \(w m_{1,a}\) vanishes as \(w^{5/2}\). The positive-test quadratic identity follows by writing \(g=uh\), expanding, and integrating the cross term. Its only extra boundary term is proportional to \(w m_{1,a}(u'/u)g^2\), also vanishing. Thus the derivative eigenvalue is at least three. Spectral decomposition gives the radial gap.

For angular degree \(\ell\ge1\), \(u=\sqrt w e^{-at/5}\) has \(u'/u=-t/w-a/5\) and \(u''/u=-1/w^2+2at/(5w)+a^2/25\). Substitution gives \(L_a u/u=2/w-3-4a^2w/25\), hence the claimed comparison for the lowest angular potential \(2/w\). Higher degrees only add nonnegative potential. Any smooth ambient test's positive-degree angular coefficient is \(O(\sqrt w)\) at the poles by smoothness and its mean-zero angular harmonic. On truncated intervals integration by parts gives boundary term \(w^{3/2}e^{at}(u'/u)f^2=O(w^{3/2})\), which vanishes. The finite ambient energy and nonnegative ground-state remainder permit the endpoint limits. The angular comparison therefore applies without additional boundary conditions. Parseval and smooth density in the weighted energy space prove the Poincare bound (5) for every linear tilt, arbitrary field direction included.



## 3. Uniform marginal comparison

For \(D=|d|>0\), differentiation gives \(h'(t)=D\beta A(r)/r\). Decrease of \(A(r)/r\) and the nonnegative increasing radial argument give concavity of \(h\) on the entire interval, including the continuous derivative at a vanishing radial argument. When \(D=0\) the extra marginal factor is constant. The derivative bounds from (4) are indeed \(D\beta/U\) and \(D\beta/L\), since their bounding radial functions decrease with field length. Enlarging the upper square-root transverse coordinate from \(5/2\) to 3 and taking the norm difference gives \(U-L\le1/2+2\beta\).

The dot-product lower bounds use unit vectors since \(8^2+15^2=17^2\) and \(12^2+5^2=13^2\). They yield \(a=8/17,\ b=12/13,\ l\ge214/85,\ u\ge1514/325\) in \(L\ge aD+l,\ U\ge bD+u\). Then

\[
 LU/D\ge lu/D+abD+bl+au\ge (\sqrt{bl}+\sqrt{au})^2.
\]

Here \(bl\ge2568/1105>232/100\) and \(au\ge12112/5525>219/100\). The product of the latter strict bounds is \(5.0808>81/16\), so the last expression exceeds \(2.32+2.19+4.5=9.01>9\). Hence the derivative spread is strictly below \(\beta(1/2+2\beta)/9\le106/75\). Every step is uniform in \(D\), including arbitrarily large external fields.

For a concave function with derivative in \([m,M]\), subtracting its affine chord of slope \(p\in[m,M]\) gives a nonnegative residual. Integrating the derivative from either endpoint bounds it by the minimum of \((M-p)(t+1)\) and \((p-m)(1-t)\). Their intersection has value \(2(M-p)(p-m)/(M-m)\le(M-m)/2\); the degenerate case is zero. Thus the marginal residual \(R(t)\) lies in \([0,53/75]\). Its remaining affine part combines with \(b\cdot X\) into a linear tilt \(\pi\).

Comparing \(\mu_X=e^R\pi/Z_R\) gives, using the variance infimum over a constant center,

\[
 \operatorname{Var}_{\mu_X} F
 \le e^{53/75}\operatorname{Var}_\pi F/Z_R
 \le e^{53/75}E_\pi|\nabla F|^2/(3Z_R)
 \le e^{53/75}E_{\mu_X}|\nabla F|^2/3 .
\]

The same \(Z_R\) in both comparisons produces just one exponential factor. The logarithm identity \(\log(41/20)=2\operatorname{atanh}(21/61)\) bounds it below by the first two positive series terms, \(42/61+2(21/61)^3/3=487368/680943>53/75\). Hence the coefficient in the Poincare inequality is bounded by \(41/60\), as used in (6). Minor notation: the strict second comparison in display (6) is for positive derivative energy; constant functions give zero on both sides. The nonstrict variance inequality with \(41/60\) holds for all functions.

## 4. Conditional prediction and the Wilson pair

At fixed finite \(b,d\), the normalized conditional density for \(Y\) at \(X\) and its \(X\)-derivatives are bounded, and the fixed actual marginal is uniformly Haar-comparable. For a square-integrable test \(f(Y)\), differentiation of the density and dominated integration therefore yield

\[
 \nabla_{S^3} E[f(Y)\mid X]
     =\beta P_X \operatorname{Cov}(Y,f(Y)\mid X).
\]

Testing this vector against each unit tangent vector and using the tilt covariance bound \(I/4\) gives squared norm at most \((\beta^2/4)\operatorname{Var}(f(Y)\mid X)\). Taking the vector norm by duality avoids an extra dimensional factor. Integrate the marginal Poincare inequality (6). The explained variance is at most \(41\beta^2/240\) times the residual variance. Total variance and centered conditional-expectation adjunction give precisely the maximal-correlation odds in (2). Since \(41(12/5)^2/240=123/125\), the uniform retained fraction is at least \(125/248>1/2\).

The application is to ordinary nondegenerate Wilson link geometry with a single shared plaquette, in which each active link appears once per plaquette. With all other links fixed, left/right unit multiplications and any needed inversion are orthogonal linear maps of the quaternion coordinates. A cyclic real plaquette scalar containing both free links therefore gives a bilinear interaction \(\beta X\cdot OY\) with \(O\) orthogonal, and all other touching plaquettes contribute linear fields in one link at a time. Rotating \(Y\) by \(O\) preserves Haar and gives the actual positive joint law (1). The proof is uniform over its resulting external fields, without assuming any lower bound on their norm.

The accepted conclusion concerns the actual two-link normalized law. An arbitrary-prior channel, a multivariable overlapping update or the full Wilson martingale-shell budget needs separate control. No running-coupling estimate or physical gap follows from this pair loss. No measurements or hardware jobs were used.
