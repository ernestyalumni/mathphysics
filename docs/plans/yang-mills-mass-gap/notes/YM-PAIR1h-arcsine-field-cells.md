# YM-PAIR1h. Tilt-sensitive arcsine field control and a near-zero strict-half region

For the actual SU(2) pair with exponent \(b\cdot x+d\cdot y+\beta x\cdot y\), write \(r(b,d)\) for maximal correlation. We give an analytic improvement to the PAIR1e parameter-box error allowance and a strict-half proof on the field neighborhood \(|b|+|d|\le1/12\) at the target \(\beta=11949/5000\). This is a partial domain result. The complementary compact problem in PAIR1e is still open. Independent paper review requested. No numerical acquisition.

## 1. Derivative of the normalized singular kernel

Relative to the Haar spaces the singular kernel is
\[
 S_{b,d}(x,y)=
 \frac{e^{\beta x\cdot y+b\cdot x/2+d\cdot y/2}}
 {\sqrt{Z(|d+\beta x|)Z(|b+\beta y|)}}.
\]
Let the joint law be \(\mu\), with marginals \(\pi_X,\pi_Y\). Multiplication by \(\sqrt{\pi_X}\) or \(\sqrt{\pi_Y}\) (densities relative to Haar) unitarily identifies the respective marginal \(L^2\) space with Haar \(L^2\). Under those identifications \(S\) maps \(f(Y)\) to its conditional expectation given X. Its top singular value is exactly one, simple: equality in conditional Jensen forces the function to be constant under a joint density strictly positive on the product sphere. Centered singular values are the other singular values, with largest r. For beta>0, the norm r is positive because \(E[Y\mid X]\) is a nonconstant vector function: the map from field to the tilted mean has positive definite derivative (the spherical tilt covariance). Also r<1 by positivity and compactness, or by R133 at the target. These are singular values on the true current marginal spaces, not ones with a frozen mean subtracted.

For a field variation \((u,v)=(\dot b,\dot d)\) the logarithmic derivative of S is
\[
  \frac12\big[u\cdot(x-E[X\mid y])+v\cdot(y-E[Y\mid x])\big].       \tag{1}
\]
All expectations here belong to the true joint law at the current fields. Formula (1) follows by differentiating the normalization factors under their respective Haar integrals.

To handle multiplicities, form the compact self-adjoint dilation \(\mathcal B=\begin{pmatrix}0&S\\S^*&0\end{pmatrix}\) on the fixed two-copy Haar \(L^2\) space. Its second positive eigenvalue, counted with multiplicity, is r. The operator is norm differentiable by the uniform smoothness of its kernel on compact domains, and the ordered eigenvalues are locally Lipschitz by the minmax principle. For a positive nonzero spectral value r, let P be its finite-dimensional spectral projection. Along a differentiable field path, an eigenvector at the nearby ordered eigenvalue has orthogonal complement to P of size \(O(h)\) by the eigenvalue equation and the positive distance from r to the complementary spectrum at the base point. Its Rayleigh difference with the base operator minus r is \(O(h^2)\), since the cross term with P is zero. Dividing the perturbed Rayleigh equation by h bounds every limiting difference quotient in absolute value by the maximum of \(|\langle\psi,\mathcal B'\psi\rangle|\) over unit vectors in P. The top singular mode is at eigenvalue one and separate, so this applies to the ordered centered value even with eigenvalue crossings. It gives the desired derivative bound almost everywhere on a piecewise smooth field path, hence also the integrated bound.

For any such unit positive eigenvector at r, write \(\psi=(\sqrt{\pi_X} f,\sqrt{\pi_Y}g)/\sqrt2\), with centered unit-variance real f,g and \(E[f\mid Y]=r g\), \(E[g\mid X]=r f\). The two components have equal norm by the singular equations. A real basis is sufficient since the operators are real. The contribution of the b variation u to \(\langle\psi,\mathcal B'\psi\rangle\) is
\[
 \frac12 E_\mu[f(X)g(Y)u\cdot(X-E[X\mid Y])]
       =\frac12 E_\mu[g(Y)\operatorname{Cov}(f(X),u\cdot X\mid Y)].
\]
Let \(a(s)=A(s)/s\), \(a(0)=1/4\), decreasing by PAIR1 (3). The conditional X covariance is at most \(a(|b+\beta Y|) I\). Apply conditional Cauchy, followed by Cauchy in Y. The resulting bound is
\[
 \frac{|u|}{2}\sqrt{E[g^2 a(|b+\beta Y|)]}
                      \sqrt{E[\operatorname{Var}(f\mid Y)]}
 \le\frac{|u|}{2}\sqrt{a((|b|-\beta)_+)}\sqrt{1-r^2}.
\]
The last identity for the residual variance uses the actual centered singular equation. The d derivative is analogous. The above eigenvalue argument therefore gives almost everywhere along any such path
\[
 \left|\frac{d}{ds}\arcsin r(b(s),d(s))\right|
 \le \frac12\left(
 |\dot b|\sqrt{a((|b|-\beta)_+)}+
 |\dot d|\sqrt{a((|d|-\beta)_+)}
             \right).                                            \tag{2}
\]
This improves the generic norm or density-ratio perturbation by exploiting the singular predictor and true conditional covariance.

At a parameter-box reference \((b_0,d_0)\), with Euclidean radii \(R_b,R_d\) enclosing each field, integrate the straight path and use the decreasing a:
\[
 \arcsin r(b,d)\le\arcsin r(b_0,d_0)
  +\tfrac12\left[R_b\sqrt{a((|b_0|-R_b-\beta)_+)}
                +R_d\sqrt{a((|d_0|-R_d-\beta)_+)}\right].          \tag{3}
\]
Thus a directed point upper bound together with (3) may certify the entire box. Even discarding the field-dependent improvement, the additional angle is at most \((R_b+R_d)/4\). A certified example uses this bound in comparison against \(\arcsin(1/2)=\pi/6\). At nonzero beta the positivity and separation assumptions used above hold throughout the compact field set.

## 2. Quadratic near-zero estimate

Set \(a=A(\beta)\) and \(c_2=I_3(\beta)/I_1(\beta)=1-4A(\beta)/\beta\). At the target,
\[
       .49<a<.493,\qquad 0<c_2<.2,\qquad a-c_2>.3 .               \tag{4}
\]
The lower bound .49 is GLUE6l §5. For the upper bound, the numerator series there at \(s=\beta^2/4<1.428\), summed through j=4, is bounded above termwise by .5, .238, .042483, .00405, .000241, with remaining tail below .000011 by the next-term ratio. Their sum is below .7848. The first four terms of the denominator at s>1.427 sum to more than 1.903. Since \(\beta<2.39\) and \(2.39(.7848)<.986(1.903)\), this proves \(a<.493\). Also \(c_2<1-1.96/2.4<.183334\), and \(a-c_2>.306666>.3\). By the factorial-series ratio all higher harmonic eigenvalues are at most \(c_2\). At zero fields the positive degree-one dilation eigenvalue is a, with multiplicity four. Its distance to the rest of the dilation spectrum is greater than .3 (including the isolated positive one, the zero accumulation and the negative eigenvalues).

Let \(L=|b|+|d|\) and use the field path \((sb,sd)\), \(0\le s\le1\). Formula (1) bounds the absolute logarithmic kernel derivative by L. Its second derivative is
\[
 -\tfrac12\left[b^\top\operatorname{Cov}(X\mid Y)b
                 +d^\top\operatorname{Cov}(Y\mid X)d\right],
\]
which lies between \(-L^2/8\) and zero. Thus the absolute pointwise second kernel derivative is at most \(L^2 S_{sb,sd}\), since it is the kernel times the sum of that nonpositive log second derivative and a squared log first derivative. The kernel is positive and norm one, so the second derivative operator norm is at most \(L^2\); the same holds for its self-adjoint dilation. Integration gives
\[
 \mathcal B_1=\mathcal B_0+\mathcal B'_0+E,\quad \|E\|\le L^2/2.
\]
Write \(T=S_{0,0}\). At zero fields the exact first derivative is
\[
 S'_0=\tfrac12(M_{b-ad}T+T M_{d-ab}),                            \tag{5}
\]
where \(M_z\) multiplies by \(z\cdot x\). Its norm and hence the dilation first-derivative norm are at most \((1+a)L/2\le3L/4\). Let P project onto the positive eigenvalue a of \(\mathcal B_0\). The operator in (5) changes parity, so \(P\mathcal B'_0P=0\).

There is also a smaller bound on the outward component:
\[
                         \|\mathcal B'_0 P\|\le L/4.              \tag{6}
\]
To see it use a unit vector in P of the form \((f,f)/\sqrt2\) with \(f(x)=2 z\cdot x\) for unit z. Multiplying f by \(u\cdot x\) gives constant projection \((u\cdot z)/2\). The degree-two remainder has squared Haar norm \(|u|^2/6+(u\cdot z)^2/12\le |u|^2/4\), using the Haar fourth moments on S³. Thus the constant component of \(S'_0 f\) in (5) is \((1-a^2)(d\cdot z)/4\), and that of \(S_0^{\prime *} f\) has b in place of d. The degree-two part of \(S'_0 f\) has norm bounded by
\[
 \tfrac14[a|b-ad|+c_2|d-ab|]
 \le\tfrac14[a(1+c_2)|b|+(a^2+c_2)|d|]\le3L/20
\]
by \(a\le1/2,c_2\le1/5\). The reverse obeys the same bound. For the normalized two-copy vector the total squared constant contribution is at most \(L^2/32\), and the total squared degree-two contribution at most \(9L^2/400\). Their sum is less than \(L^2/16\). This proves (6), including all real unit vectors in P.

Put \(V=\mathcal B_1-\mathcal B_0\). Then \(\|V\|\le3L/4+L^2/2\). For \(L\le1/12\), the exact second positive eigenvalue \(r_1=r(b,d)\) is within \(\|V\|\) of a by the ordered-eigenvalue bound. Its distance to the spectrum of \(Q\mathcal B_1 Q\) on \(Q=1-P\) is greater than \(.3-2\|V\|>0\), by (4). The eigenvector's P component is nonzero, otherwise the complementary operator would have that eigenvalue. Solve for its Q component by this complementary resolvent and insert in the P equation. Using the zero compression, (6), and the remainder gives
\[
    r_1-a\le
       L^2/2+\frac{(L/4+L^2/2)^2}{.3-2(3L/4+L^2/2)} .
\]
The expression increases with L on this range. At \(L=1/12\) the denominator is \(121/720\), so the upper bound is \(1/288+(7/288)^2/(121/720)<.007\) by rational comparison. With (4),
\[
                   |b|+|d|\le1/12\quad\Longrightarrow\quad
                   r(b,d)<1/2.                                  \tag{7}
\]
No perturbative remainder has been left as an uncontrolled small-field expansion.

## 3. Optional tighter cell comparison

The same Schur argument can be used at a general field reference with a separated finite cluster P of the highest centered positive dilation eigenvalues, provided a lower bound g on the distance from the highest centered value \(r_0\) to the complementary spectrum is certified. For total field displacement L the uniform second-order norm remainder above still holds, and the first derivative norm is at most L. If \(g>2L\), solve the complementary equation to give
\[
 r_1\le\lambda_{\max}(P\mathcal B_0P+P\mathcal B'_0P)
       + L^2/2+\frac{(\|P\mathcal B'_0Q\|+L^2/2)^2}{g-2L}.
\]
The derivative here is along the proposed displacement, linear in its field components. In a rectangular cell each compressed-eigenvalue term and cross-block norm is convex in the displacements, hence bounded above by its maximum over cell vertices. A directed implementation would need certified spectral projections, derivatives and spectral separation; this is an additional possible refinement, while (3) requires only a scalar singular-value upper bound at the reference. Neither comparison yet certifies the full remaining domain.

## Directional sharpening of the field-cell bound

The conditional input spin is on the sphere, so the sharper minimum \(\min_{|y|=1}|b+\beta y|=||b|-\beta|\) can replace the positive-part lower bound in (2). For (3), replace its one-field argument by the distance from beta to the closed interval \([\max(0,|b_0|-R_b),|b_0|+R_b]\). This uses the actual spherical conditional derivative; the coarser positive-part form remains valid.

More generally keep the conditional covariance in the Cauchy step, giving
\[
 \left|\frac{d}{ds}\arcsin r\right|
 \le\frac12\left(\sqrt{V_b(u)}+\sqrt{V_d(v)}\right),
 \quad V_b(u)=\sup_{y\in S^3}
             u^\top\operatorname{Cov}_{b+\beta y}(X)u.            \tag{8}
\]
For B=|b|>0, write u as its parallel and perpendicular components \(u_\parallel,u_\perp\) relative to b. For conditional field length \(s\in[|B-\beta|,B+\beta]\), the signed cosine of the field relative to b is
\[
                   c(s)=\frac{B^2+s^2-\beta^2}{2Bs}.
\]
This follows by expanding \(|(b+\beta y)-b|^2=\beta^2\). The azimuth can vary over the whole perpendicular sphere. The minimal squared projection of u onto the conditional field direction is therefore
\[
  k(s)^2=\left[\max\{0,|u_\parallel||c(s)|
                     -|u_\perp|\sqrt{1-c(s)^2}\}\right]^2
\]
by the interval of its available scalar perpendicular projection. The conditional covariance equals \(a(s)I+(A'(s)-a(s))\widehat h\,\widehat h^\top\), with nonpositive second coefficient. Thus (8) has the exact scalar supremum representation
\[
   V_b(u)=\max_{|B-\beta|\le s\le B+\beta}
           \big[a(s)|u|^2+(A'(s)-a(s))k(s)^2\big].
\]
At a zero-length conditional field include the limit \(|u|^2/4\), independent of its direction. If B=0 the supremum is exactly \(a(\beta)|u|^2\) by choosing a field direction perpendicular to u. In particular radial field displacements \(u\parallel b\) need only the scalar expression \(a(s)+(A'(s)-a(s))c(s)^2\) times \(|u|^2\); perpendicular displacements have supremum \(a(|B-\beta|)|u|^2\). These are potential certified one-dimensional derivative envelopes for adaptive parameter geometry. No numerical enclosure of these scalar suprema is asserted here.
