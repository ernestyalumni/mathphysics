# YM-R201 | Tilted three-spheres and a joint Wilson curvature bound

## Result

Let \(\sigma\) be probability Haar on the unit round \(S^3\), let \(v\in\mathbb R^4\), \(r=|v|\), and put
\[
          d\mu_v(y)=\frac{e^{v\cdot y}\,d\sigma(y)}
                                   {\int e^{v\cdot z}\,d\sigma(z)} .
\]
The nonnegative weighted Laplacian for \(\int|\nabla f|^2d\mu_v\) has every ordered eigenvalue at least the corresponding Haar eigenvalue, including multiplicities. In particular
\[
       {\rm Var}_{\mu_v} f\le\frac13\int|\nabla f|^2\,d\mu_v
                          \qquad(0\le r<\infty).                    \tag{1}
\]
The constant is sharp over the family, by \(v=0\). At \(r>0\) all comparisons after the constant are strict. A quantitative additional lower bound on the first positive eigenvalue is \(5/4+\sqrt{35}\,r/8\).

For the four-dimensional periodic Wilson law with even periods at least four we give the full Poincaré coefficient (10), uniform after fixing any residual links of the matching, at \(0<t<\sqrt{24/173}\). At \(0<t\le7/20\) this gives the six-percent test on every even strip width \(m\ge96\) with spatial sides \(2m\), using the information argument of YM-R198. A separate example in Section 7 limits any extension by the same pointwise criterion.

## Labels

**conjectured**. Paper calculation. See YM-R201r for critical readings. The uniform first positive eigenvalue estimate (1) is also in Deep Bhattacharjee and Ushashi Bhattacharya, *Mass Gap of Lattice Yang–Mills Theory up to the Dobrushin Ceiling*, Hexagon preprint 2610.00341v1, Lemma 4 and Appendix B, and in 2610.00341v4, Lemma 122 and Appendix J. See YM-R211 for the edition and the earlier parity matching. The all-eigenvalue comparison and the bound growing with tilt are derived here. The comparison uses angular decomposition and a one-dimensional factorization. The endpoint domains and multiplicities are included. The conditional spin estimate concerns variance and spectrum. No logarithmic Sobolev constant is deduced from (1).

## Evidence

### 1. Angular decomposition with the endpoint domain

Rotate \(v\) to the first axis. Write \(y=(\cos\theta,\sin\theta\,\omega)\), \(0<\theta<\pi\), \(\omega\in S^2\). The measure has radial probability density \(p(\theta)\) proportional to \(e^{r\cos\theta}\sin^2\theta\) and uniform angular probability. The squared gradient is \(|\partial_\theta f|^2+\csc^2\theta|\nabla_{S^2}f|^2\). The angular eigenvalues are \(\ell(\ell+1)\) with multiplicity \(2\ell+1\), \(\ell=0,1,\ldots\). Indeed in three Euclidean dimensions the polar Laplacian applied to a harmonic homogeneous polynomial of degree \(\ell\) gives this spherical eigenvalue on restriction. The polynomial decomposition into harmonic polynomials and squared radius times lower degrees follows by taking the orthogonal complement of multiplication by squared radius in the monomial inner product \(\langle x^\alpha,x^\beta\rangle=\alpha!\,\mathbf 1_{\alpha=\beta}\), where its adjoint is the Euclidean Laplacian. Thus the dimension is \(\binom{\ell+2}{2}-\binom{\ell}{2}=2\ell+1\), and the restrictions span a dense subspace by polynomial approximation.

For the scalar radial coefficient in angular degree \(\ell\), multiply by \(\sqrt p\) to pass to \(L^2((0,\pi),d\theta)\). The radial derivative form becomes \(\int |u'-(\cot\theta-(r/2)\sin\theta)u|^2d\theta\). Expanding by parts and adding the angular cost gives \(H_\ell(r,3/2)\) in the family
\[
 H_\ell(r,b)=-\partial_\theta^2+\ell(\ell+1)\csc^2\theta-1
                +\frac{r^2}4\sin^2\theta-b r\cos\theta .            \tag{2}
\]

Use the closed forms obtained from smooth functions of compact support in the open interval. In fact on \(S^3\) smooth functions vanishing near both poles are form dense. For any fixed smooth test, cut off on caps of radius \(2\delta\) with gradient \(O(1/\delta)\) and equal to zero on the caps of radius \(\delta\). The lost squared gradient norm is \(O(\delta)\) since the cap volume is \(O(\delta^3)\) and the weight is bounded at fixed \(r\). Smooth tests are dense in the ordinary first Sobolev norm, equivalent to the weighted one at fixed \(r\). Angular projections preserve the radial decomposition of the norm and energy. Finite angular sums converge in both for smooth functions away from the poles by Parseval for the function, its radial derivative and the angular Laplacian. Thus the original form is the direct sum of these radial realizations.

All forms (2) have common domain \(H^1_0(0,\pi)\). Indeed, with \(d(\theta)=\min(\theta,\pi-\theta)\), we have \(\sin\theta\ge 2d(\theta)/\pi\) and
\[
                 \int\frac{|u|^2}{d^2}\le4\int|u'|^2 .
\]
For the latter integrate by parts against \(1/\theta^2\) on the first half and use Cauchy–Schwarz, with a nonpositive boundary term at the midpoint. Reflect for the other half and pass to the closure. The inverse-square term is therefore controlled on \(H^1_0\). The other potential terms are bounded at fixed \(r,b\), so the form norm after a constant shift is equivalent to the \(H^1_0\) norm. This also identifies the Dirichlet realization in the radial sector \(\ell=0\). The compact interval embedding gives discrete spectra.

### 2. Factorization and deletion of one radial eigenvalue

Take \(0\le b\le(2\ell+3)/2\). Set
\[
 a=\ell+1,\qquad c=b/(2\ell+3),\qquad
 q=\sin^a\theta\,e^{cr\cos\theta},\qquad
 w=q'/q=a\cot\theta-cr\sin\theta,\qquad
 Q=\partial_\theta-w
\]
with domain \(H^1_0(0,\pi)\). Then \(Q\) is densely defined and closed. To see closedness, on compactly supported functions \(\|Qu\|_2^2\) is the integral of \(|u'|^2+(w^2+w')|u|^2\), where \(w^2+w'=a(a-1)\csc^2\theta\) plus bounded terms. The preceding interval estimate gives equivalence of the graph and \(H^1_0\) norms.

The adjoint \(Q^*=-\partial_\theta-w\) also has domain \(H^1_0\). One inclusion follows by parts and the interval estimate. For the converse, if \(Q^*z=h\in L^2\) in the adjoint domain, then \((qz)'=-qh\) distributionally. The product has finite limits at both ends since \(qh\) is integrable, and each limit must vanish since \(z\in L^2\) and \(q\) vanishes to order \(a\ge1\). On the first half of the interval this gives
\[
 z(\theta)=-q(\theta)^{-1}\int_0^\theta q(s)h(s)\,ds,\qquad
 \frac{|z(\theta)|}{\theta}\le C\int_0^1 u^a|h(u\theta)|\,du .
\]
Here \(q(s)/q(\theta)\le C(s/\theta)^a\) for \(s\le\theta\le\pi/2\), with a finite constant at fixed parameters. The \(L^2\) norm on the first half of the last integral is bounded by \(\|h\|_2\int_0^1 u^{a-1/2}du\). The same proof at the other endpoint uses its zero limit. Hence \(z/d\) and \(wz\) lie in \(L^2\), and \(z'=-h-wz\in L^2\). Both traces vanish because \(z/d\in L^2\). This proves the adjoint domain statement.

Expanding the two forms using \(w^2+w'\) and \(w^2-w'\), respectively, now gives the identities
\[
 \begin{split}
 H_\ell(r,b)&=Q^*Q+\ell(\ell+2)
                     +(\tfrac14-c^2)r^2\sin^2\theta,\\
 H_{\ell+1}\left(2cr,\tfrac{2\ell+1}{2}\right)
                     &=QQ^*+\ell(\ell+2).
 \end{split}                                                        \tag{3}
\]
In detail, the inverse-square coefficients are \(a(a-1)\) and \(a(a+1)\), the constant terms before the shift are \(-a^2\), the linear cosine coefficients are \(-(2a+1)cr\) and \(-(2a-1)cr\), and both squared sine coefficients are \(c^2 r^2\). The domain checks ensure that the products in (3) refer to the operators of the indicated closed forms.

The kernel of \(Q\) is exactly the span of \(q\). The formal solution \(1/q\) for \(Q^*z=0\) is outside \(L^2\), so the adjoint has zero kernel. The strictly positive spectra of \(Q^*Q\) and \(QQ^*\) agree with multiplicity. For an eigenvalue \(\xi>0\), the maps \(Q\) and \(Q^*/\xi\) are mutual inverses between the two eigenspaces by their operator equations.

Let \(E_{\ell,j}(r,b)\) denote the eigenvalues of (2) in nondecreasing order, with radial index \(j\) starting at zero. The nonnegative remainder in the first line of (3), the min-max principle and the deletion of the single zero eigenvalue give
\[
 \begin{split}
 E_{\ell,0}(r,b)&\ge\ell(\ell+2),\\
 E_{\ell,j}(r,b)&\ge
       E_{\ell+1,j-1}\left(2cr,\tfrac{2\ell+1}{2}\right)
                                         \qquad(j\ge1).
 \end{split}                                                        \tag{4}
\]
The new coefficient \((2\ell+1)/2\) is admissible for angular index \(\ell+1\). Iteration gives \(E_{\ell,j}(r,3/2)\ge(\ell+j)(\ell+j+2)\). At \(r=0\) every step is an equality. At \(r>0\), if \(c<1/2\) then the remainder in (3) is strictly positive almost everywhere. Its integral against \(|u|^2\) has a positive minimum on the unit sphere of any fixed finite-dimensional subspace. Apply this to the first \(j+1\) eigenfunctions of the left side to see that the comparison is strict. For \(\ell=0,b=3/2\) the first step has \(c=1/2\) and the radial ground is precisely \(q\), the transform of the constant. Every subsequent radial index goes to \(\ell=1,b=1/2\) at unchanged \(r\), where strictness applies.

At Haar level \(n(n+2)\), the labels \(\ell+j=n\) have total multiplicity \(\sum_{\ell=0}^n(2\ell+1)=(n+1)^2\). Sorting preserves the ordered lower bound. To see strictness, enumerate starting with the constant at index zero. At positive tilt every label after the constant with value at most the \(k\)-th Haar value (\(k\ge1\)) has its own Haar value strictly below that threshold. This also holds for the constant. With multiplicities at most \(k\) labels qualify, so the tilted value at index \(k\) is strictly larger. This proves (1).

### 3. A bound growing with the tilt

All nonradial sectors dominate \(H_1(r,3/2)\) by (2). The positive radial spectrum equals the spectrum of \(H_1(r,1/2)\) by the zero-remainder first step in (3). For \(b=1/2\) or \(3/2\), choose \(z_b=\sin^{3/2}\theta\,e^{(b/4)r\cos\theta}\). Using the differential expression on the open interval gives
\[
 \frac{H_1(r,b)z_b}{z_b}
     =\frac54+\frac54\csc^2\theta+
                         \frac{4-b^2}{16}r^2\sin^2\theta
     \ \ge\ \frac54+\frac{\sqrt{35}}8r .
\]
The inequality uses the arithmetic and geometric means and \((4-b^2)/16\ge7/64\). For compactly supported \(u\), subtracting the integral of this quotient against \(|u|^2\) from the form leaves \(\int z_b^2|(u/z_b)'|^2\), by integration by parts. The constant lower bound passes to the form closure. Thus the first positive eigenvalue is at least
\[
                          g(r)=\max\{3,\tfrac54+\sqrt{35}\,r/8\}.
                                                                         \tag{5}
\]

### 4. Conditional products

For a finite product of \(N\) independent tilted spins at arbitrary fixed tilt vectors \(v_e\), the gradient generator is the sum of the one-spin generators on separate factors. Tensor products of their eigenbases give every eigenvalue as a sum. Therefore for every \(s>0\) the full heat trace is bounded by
\[
        \left(\sum_{n\ge0}(n+1)^2 e^{-s n(n+2)}\right)^N .
\]
For the centered trace subtract one. The variance bound, either by this spectral decomposition with the one-spin gaps or by iterated conditional variance, is
\[
       {\rm Var}(F)\le
         \sum_e \frac1{g(|v_e|)}\,\mathbb E|\nabla_e F|^2
                   \le\frac13\mathbb E|dF|^2 .                     \tag{6}
\]
In YM-R190 and YM-R196 the selected links conditional on the residual links \(x\) have precisely these independent tilts \(v_e=t w_e(x)\). Bounds (5)–(6) apply at each fixed \(x\), including residual prefixes fixed at arbitrary values. Thus the conditional variance coefficient \(C_Y\) in YM-R196 (8) can be taken as \(1/3\) at every \(t\ge0\). The derivative of the conditional mean with respect to \(x\) is still required in returning to the full field.

### 5. Joint price of the diagonal and full curvatures

We now work on an even four-dimensional torus with every period at least four, with Wilson face factor \(\exp[-t(1-\operatorname{ReTr} U_p/2)]\). Use the parity matching of YM-R190 Section 3. The log density after integrating the selected spins is
\[
 \Phi(x)=\sum_e \log j(t|w_e|),\quad j(h)=\int_{S^3} e^{h y_1}\,d\sigma(y),
 \qquad w_e=\sum_{i=1}^6 p_{e,i}.
\]
The \(p_{e,i}\) are the three-edge routes around a selected edge \(e\). They use disjoint sets of links at each given \(e\). Each residual link is used six times in the full list. We may fix any subset of the residual links to arbitrary values.

The integrated inequality of YM-R192 Sections 1–2 suffices in a joint form. Define the endomorphism
\[
   \mathcal R=\nabla^2\Phi+
       \bigoplus_a\left(\tfrac3{64}|\nabla_a\Phi|^2 I
                                    -\tfrac14\nabla^2_{aa}\Phi\right)
\]
on the free residual links \(a\). If \(\mathcal R\le(3-\rho_X)I\) with \(\rho_X>0\), then
\(\operatorname{Ent}_x(F^2)\le(2/\rho_X)\mathbb E_x|\nabla F|^2\).
Indeed use YM-R192 (2) on each coordinate for \(f=\sqrt h\) at a positive heat density \(h\). After multiplication by four and addition of the weighted Ricci term, the integral of the sum of the squared Hessian of \(\log h\) and the weighted Ricci form on its gradient is at least the integral of \(3I-\mathcal R\) on that gradient, all with weight \(h\). The extra square with coefficient \(21/704\) can be dropped. Fisher dissipation and integration to equilibrium give the claim. Separate maxima for the two terms of \(\mathcal R\) are unnecessary.

We prove
\[
                   \mathcal R\le\tfrac{173}{8} t^2 I
                         \qquad (t^2\le4/27).                        \tag{7}
\]
At a single selected edge omit the subscript \(e\) and put \(w=\sum p_i,\ r=|w|,\ c_i=p_i\cdot w,\ z_i^2=r^2-c_i^2\), \(z_i\ge0\). We have
\[
       -4\le c_i\le6,\qquad  z_i^2\le(6-c_i)(4+c_i),
\]
since \(|w-p_i|\le5\). Put \(\gamma=t^2 (\log j)'(tr)/(tr)\) by continuity at zero. By YM-R190 Section 3, \(0\le\gamma\le t^2/4\) and the full Hessian of this term is bounded above by \(\gamma J_e\), with \(J_e=|w'|^2+w\cdot w''\) along a geodesic. The gradient in each link of route \(i\) has norm at most \(\gamma z_i\). Its single-link Hessian on a unit velocity equals \(-\gamma c_i\) plus a nonnegative variance, as in YM-R192 Section 3. We keep the sign of \(c_i\). Bound the squared norm of the gradient sum by six times the sum of squares over occurrences. Write \(E_i\) for the sum of the squared velocities of the three links in route \(i\). Inactive links have velocity zero. Thus the contribution charged to this selected edge in the upper bound for \(\mathcal R\) is at most
\[
  \gamma\left(J_e+\sum_i l_i E_i\right),\qquad
  l_i=\frac{c_i}{4}+\frac{z_i^2}{96},
\]
since \((18/64)\gamma\le(18/256)t^2\le1/96\).

Use the route variables of YM-R190 (5), with the three successive velocities denoted \(a,b,h\) in the common initial frame. Put \(u=a+b+h,\ U=a-h,\ D=a-2b+h\),
\(P=|a-b|^2+|b-h|^2\). Then
\[
 E=\tfrac13|u|^2+\tfrac12|U|^2+\tfrac16|D|^2,\qquad
 P=(|U|^2+|D|^2)/2\le3E .
\]
The derivative of the transport is \(u p\), and its second derivative is \((-|u|^2+v)p\), where \(v=-\tfrac43 u\times U+\tfrac13 D\times U\). These formulas include the reversed edges by differentiating the oriented transports. We will use
\[
        J_e+\sum_i l_i E_i\le
                         \sum_i(18 E_i-\tfrac{43}{8}P_i).            \tag{8}
\]
The upper bound is nonnegative term by term.

To prove (8), use \(a_0=11/12\) and \(d_i=(36-a_0r^2)/(6-a_0 c_i)\). All denominators and numerators are positive even at \(r=6\), and \(\sum_i d_i^{-1}=1\) since \(\sum c_i=r^2\). Thus \(|w'|^2\le\sum d_i|u_i|^2\). In one route drop the index, write \(c=c_i,z=z_i,l=l_i\), and bound \(w\cdot(vp)\) by \(z|v|\). Subtracting the resulting upper bound from the right side of (8) leaves at least
\[
  \alpha|u|^2+\beta|U|^2+\delta|D|^2
                 -\tfrac43 z|u||U|-\tfrac13 z|D||U|,
\]
where
\[
 \begin{split}
  \alpha&=6-l/3-d_i+c
      =\frac{11c^2}{12(72-11c)}
                    +\left(\frac{11}{72-11c}-\frac1{288}\right)z^2,\\
  \beta&=(18-l-43/8)/2,\qquad
  \delta=(18-l)/6-43/16 .
 \end{split}
\]
Since \(l\le3/2\) by the bound on \(z^2\), we have \(\delta\ge1/16\). The coefficient \(b_0=11/(72-11c)-1/288\) is positive. Completing the two squares against \(z|u|\) and \(|D|\) costs at most
\[
 \frac4{9 b_0}+\frac{z^2}{36\delta}
       \ \le\ \frac{72-11c}{23}
                +\frac{16(24+2c-c^2)}{156-26c+c^2}
       \ \le\ \beta                                                \tag{9}
\]
in the coefficient of \(|U|^2\). For the first inequality the first term is \(128(72-11c)/(3096+11c)\) and the second increases with \(z^2\). For the second inequality use
\[
 \beta\ge (1188-26c+c^2)/192,\qquad
 \frac{1188-26c+c^2}{192}-\frac{72-11c}{23}
       -(3+c/3)=\frac{252+42c+23c^2}{4416}>0.
\]
Finally
\[
 (3+c/3)(156-26c+c^2)-16(24+2c-c^2)
                     =84-58c+\tfrac13(31+c)c^2>0 .
\]
For \(c\le0\) this is immediate and for \(c\ge0\) drop the cubic and use the negative discriminant. The denominator \(156-26c+c^2=36+(6-c)(20-c)\) is positive. This proves (9) and (8).

By the vertex identity in YM-R190 Section 4, \(\sum P_i\ge4|\dot x|^2\) globally. At a junction the squared difference is the squared sum of the two outgoing velocities. Every pair on distinct residual axes occurs once. At each vertex the sum over these pairs is at least twice the sum of the six outgoing squared speeds, and each edge has two ends. This still holds with zeros on the fixed links. Also \(\sum E_i=6|\dot x|^2\). We may replace each \(\gamma\) by \(t^2/4\) **after** (8). The final coefficient is \(t^2(108-43/2)/4\), proving (7).

### 6. The free field and a thinner separating list

Take \(0<t<\sqrt{24/173}\). Since \(24/173<4/27\), (7) gives \(\rho_X=3-173t^2/8>0\). For any prescribed residual links, linearizing the entropy bound at a constant gives a Poincaré coefficient \(C_X=1/\rho_X\) on the free residual marginal. Together with (6), the conditional variance argument of YM-R196 (8) gives a Poincaré coefficient for the entire free field
\[
           C=\tfrac13+\frac{1+9t^2}{3-173t^2/8}.                   \tag{10}
\]
For clarity, the derivative of the conditional expectation of \(F\) in a unit residual direction is the expected derivative plus the covariance with \(t\sum_e y_e\cdot dw_e\) in that direction. The variance of this latter observable is at most \(27t^2\) by the conditional independence, the covariance bound \(1/4\) and \(\sum_e|dw_e|^2\le108\) in YM-R190. Use (6) for \(F\). The squared gradient of the conditional mean is at most \((1+9t^2)\mathbb E_y |dF|^2\) by Cauchy. The conditional variance plus the variance of the conditional mean gives (10). Separately one may keep the entropy estimate for the selected spins in YM-R192, or use \(\rho_Y=3-9t/2\) here. Indeed for a conditional tilt \(h\cdot y=u,\ |h|=r\le6t\), the joint price is \(-3u/4+3(r^2-u^2)/64\le3r/4\) when \(r\le8\). With this \(\rho_Y\), the descent of YM-R190 Section 5 gives full entropy coefficient \(1/\rho_Y+(1+108t^2/\rho_Y^2)/\rho_X\). The entropy step here imports the conditional exponential moment argument of YM-R190 Section 5 with the stated conditional logarithmic Sobolev inequality. It uses no additional pointwise gradient commutation property. The variance proof needs no all-tilt entropy estimate.

Let the spatial sides be \(2m\), time period \(m\ge8\) even, and \(V=(2m)^3\). The endpoint fields \(X,Y\) here consist of the **spatial links only** at times zero and \(m/2\), respectively, as in the opposite-slice law of YM-R198. No crossing temporal link belongs to either endpoint. The choice of links in YM-R196 Section 5 can be reduced to the following list.

* Take the residual spatial links at zero.
* Take every residual temporal link of the preceding and following crossings.
* For each selected spatial link at zero take just its parallel translate on the adjacent slice on each side.

Those translates are residual, since they are opposite the selected link on a plaquette. All three-edge route arguments for the selected spatial links at zero are present. The conditional law of those selected spins depends only on the list and is independent of every other free link given the list. This proves separation from the opposite slice. Each prefix fixes only residual links. At either fixed time parity, two of the eight spatial parity classes have each particular axis as matching axis. This follows by enumerating the pairs in YM-R190 Section 3. Thus the list has at most
\[
                  N=(9/4+2\cdot3/4+2\cdot3/4)V=21V/4
\]
entries. Their times have distance at most one from zero.

Apply YM-R198 (6) with no exceptional prefixes, \(D=m/2-2\), \(\kappa=\operatorname{arcosh}(1+1/(3tC))\), \(H_t=\sup_{0\le r\le6t}e^r/j(r)\). For \(K_m=2\log Z_m-\log Z_{2m}\) with fixed spatial periods and coupling, this gives exponential decay up to the cubic prefactor at each fixed \(t\) in the stated interval. In particular for \(0<t\le7/20\)
\[
        K_m\le1680 m^3 e^{-(53/100)(m/2-2)}<1/20<\log(53/50)
                          \qquad(m\ge96,\ m\ {\rm even}).            \tag{11}
\]
Indeed (10) is increasing and bounded by \(1/3+6728/1123<19/3\). Hence \(\kappa\ge53/100\) since \(\cosh(53/100)-1<29/200<20/133\). For the first inequality, with \(x=53/100\), use \(x^2/2+x^4/[24(1-x^2/30)]\) as an upper bound by the ratio of successive terms. The ratio defining \(H_t\) increases since \((\log j)'\le1\). At \(r=21/10\), \(j(r)\ge1+r^2/8+r^4/192>33/20\) by the Haar moments \(1/4,1/8\), and \(e^r<41/5\). The last bound follows by summing through degree eight and bounding the remaining terms by \(r^9/[9!(1-r/10)]\). Thus \(H_t<5\), and \(10N(H_t-1)\le1680 m^3\). At \(m=96\), \(e^{(53/100)46}>20^8(1+38/100)>20\cdot1680\cdot96^3\), using \(e^3>20\) from the first nine terms. The bound decreases thereafter since \(3/96<53/200\). The later growth statements requiring \(m\ge512\) keep that separate hypothesis.

### 7. A limit of this pointwise criterion

The marginal joint price itself fails to be less than three on all configurations at sufficiently large \(t\). For integer coordinates \(x\) choose the central link signs
\[
        U_\mu(x)=(-1)^{x_\mu\sum_{\nu\ne\mu}x_\nu} I .
\]
They are periodic on every even torus. The face sign in directions \(\mu,\nu\) is \((-1)^{x_\mu+x_\nu}\) by adding the four exponents modulo two. The two faces containing any link for each given transverse axis have opposite signs. Thus the six routes at every selected edge give three copies of its sign and three of the opposite sign. All \(w_e=0\).

With no residual links fixed, restrict the tangent space at this configuration to one common imaginary direction, using real scalar velocities. All first derivatives of \(\Phi\) vanish. The Hessian is \(t^2 B^*B/4\) where \(B\) sends these velocities to the first variations of the route sums in that direction. Each row has eighteen distinct coefficients of absolute value one, because all transports are central. Each column occurs six times. Thus every diagonal of \(B^*B\) is six and the largest eigenvalue of \(BB^*\) is at least eighteen by its trace divided by its row count. The top price in this subspace is at least
\[
                     (18-6/4)t^2/4=33t^2/8 .
\]
So \(t^2\ge8/11\) rules out the strict pointwise condition used here. This example tests the joint Hessian criterion only. It does not show sharpness of the coefficient \(173/8\). It gives no lower bound on the actual optimal entropy or variance coefficient at large \(t\).

## Not done / not checked

GAP: the one-spin spectrum does not supply a full-field comparison at physical running. The decay estimate for fixed small \(t\) cannot be substituted at \(t\sim a\log M\). The physical seed, continuum construction and mass gap remain open. The proof has no formal replay.

## Resume here

An extension to large \(t\) must control the effect of regions such as the zero-staple configurations in Section 7 by some other argument. Study the weighted contribution of such regions to the integrated inequality or work directly with the local heat projections of YM-R202.
