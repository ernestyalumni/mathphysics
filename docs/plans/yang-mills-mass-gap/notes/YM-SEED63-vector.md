# YM-SEED63. Conditional information in the full three-color Wilson probe

## Result

Use the ordinary periodic SU(2) Wilson law of SEED62c. Let V be the three-vector
\[
 V=\sum_f h(f)\sqrt{\beta}\operatorname{Im}(g_{x_f}U_f g_{x_f}^{-1}),
 \qquad h_{12}=R^5 A_{\rm sp}^3\psi(\cdot/R)
\]
on time-zero 12-faces with the common time-first frame of SEED51. Use sides \(4s,8s,8s,8s\), \(L=\lfloor\beta^{1/12}\rfloor^2\), \(L\le d\le s,\ T=\min(s,\lfloor\beta^{1/4}\rfloor)\) and \(R_0\le R\le L^{1/4}\) with sufficiently large fixed \(R_0\). Let \(\lambda_3,\mu_3\) be the laws of V conditional on the raw exterior \(\mathcal H_d\) and unconditional, respectively. Set
\[
 \begin{split}
 c&=c_R=(\Pi h,h),\quad G_k=N(0,c I_k),\quad
 j_k(x)=\frac{|x|^2-kc}{2c^2},\\
 \delta&=\beta^{-1/2},\quad b=\delta R^4,\quad
 \tau=\delta^2R^5/T,\quad \sigma=\tau/R,\qquad
 Z=\delta^2\mathcal C_d\mathcal U_n .
 \end{split}
\]
Here \(Z\) is the same centered scalar prediction as for one fixed unit color n in SEED62c. It is independent of the choice of n as an exterior variable. With \(2\le p\le C_0\sqrt T\) for any fixed \(C_0\), at sufficiently large coupling I obtain
\[
 \boxed{\begin{split}
 \left\|\left(\int\frac{(d\lambda_3-d\mu_3-Zj_3\,d\mu_3)^2}
                              {d\lambda_3+d\mu_3}\right)^{1/2}\right\|_{L^p}
                                                              &\le C\sigma,\\
 \left\|D_{\rm KL}(\lambda_3\Vert\mu_3)-\frac{3Z^2}{4c^2}\right\|_{L^p}
                                                              &\le C\tau\sigma .
 \end{split}}                                                       \tag{1}
\]
The outer law is the actual exterior marginal. In particular \(I(V;\mathcal H_d)\le C\tau^2\). This controls a joint reading of all three components at one center, including the radius and every spherical height at once. No independence of color coordinates is used.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED61–62c and their inputs. The PI supplied the radial projection identity and the commuting-phase refinement for two parallel insertions. Author-side readers checked the projection sign, the insertion sizes and the scalar Gaussian operator with an extra x. The PI suggested the fixed-pair sign expansion in §5. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED8b-growing SEED51-prediction SEED54c-cosine SEED61-conditional-moments SEED61b-tilted-response SEED62-even-tests SEED62c-information
do
    git show a561b8bc4:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Keep the transfer of the test norm

Write \(H=n\cdot V\), \(\lambda,\mu\) for its conditional and ordinary laws and \(G=G_1\). All exterior and mixed norm conventions \(O_p,O_*\) are those of SEED62c. The root gauge action fixes every exterior link and rotates V by conjugation. Both vector laws are rotation invariant. The six root residual color vectors also rotate together under either law. In fact the score in color l transforms by the same color rotation as the framed face. Thus the sum of the two perpendicular forms in \(\mathcal U_n\) has the same conditional mean for every n, equal to two thirds of the conditional mean of the sum over an orthonormal triple. This also holds unconditionally and proves the assertion about Z.

Use a smooth even radial test f on the line with \(|f(r)|\le(1+|r|)^m\) for a fixed integer m. Put
\[
 u_f^2=G_3[f(|x|)^2]=c^{-1}G[x^2 f(x)^2].
\]
Write \(O_f(a)\) for any bound in absolute value by \(Y_1 u_f+Y_2\) with common exterior envelopes \(Y_1=O_p(a)\) and \(Y_2=O_p(a b^8)\). The envelopes may depend on m and the fixed parameters but are independent of f. Bounds of this form are stable under finite sums, fixed outer Hölder enlargements and sums with the deterministic absolute coefficient budgets in SEED61b.

In the scalar calculation SEED62c §2 we will use tests \(x f(x)\) and \(x^2 f(x)\). The first has Gaussian second norm \(\sqrt c\, u_f\). The second has \(L^q(G)\) norm at most \(C_q u_f\) for each fixed \(1<q<2\). Subsequent multiplications by x and the Stein operators \(\mathscr S,\partial_x\mathscr S\) of SEED62c (3) still allow the final exponent \(4/3\) by reserving sufficiently small decreases at the multiplications. The polynomial envelopes remain uniform.

The mixed WQ product in SEED62c requires the second norm of \(\mathscr S^2(x^2 f)\). The bound
\[
                     \|\mathscr S(x g)\|_{2,G}\le C\|g\|_{2,G}     \tag{2}
\]
pays this with \(g=x f\). Indeed on \(y\ge x>0\) the conjugated uncentered kernel is \(y e^{-(y^2-x^2)/(4c)}/c\). Its row integral is 2 and the column integral is at most 4 using \(y^2-x^2\ge y(y-x)\). Use the centered lower tail on the negative half. The centering scalar \(G[xg]\) is bounded by \(\sqrt c\|g\|_{2,G}\), and its separate upper- or lower-tail kernel on the corresponding half has bounded second norm by the Gaussian tail bound. This proves (2). Thus the \(16,16/7,2\) allocation of SEED62c still applies. In particular its proof gives
\[
                 D_1(x^2 f)= ZG[j_1 x^2 f]+O_f(\sigma),           \tag{3}
\]
where \(D_X(g)=(E_d-E)[Xg(H)]\). The proof uses \(u_f\) in place of the scalar test norm, via (2) and the preceding exponent choices. No estimate from \(u_f\) on the unweighted scalar norm of f is needed.

### 2. Remove one radial derivative on the original field

Use \(P_0=\partial_{v_D,n}\), the larger **interior** variation of SEED62, and keep \(P=\partial_{v',n}\) for its second equation. Write
\[
          Z_{P_0}=H-J-\mathcal D,\qquad P_0H=c+\Omega .
\]
Use the same cutoff D for all colors. Let \(P_{0,i}=\partial_{v_D,i}\) in an orthonormal basis of colors, and let M be the symmetric part of the matrix with entries \(P_{0,i} V_j\), minus \(cI\). Its quadratic form in n is exactly \(\Omega\), so \(M=O_*(\delta^2R^4)\) by polarization and SEED61b (4). Under a rotation at the root, M transforms by orthogonal conjugation. This follows by rotating both the deterministic generator color and the framed probe color.

Choose an invariant smooth cutoff \(\chi\) of \(|M|_{\rm HS}^2\), one through \((c/4)^2\), zero from \((c/2)^2\) onward. Both \(1-\chi\) and \(P_0\chi\) are \(O_*(b^k)\) for every fixed k. Indeed on the transition or omitted region use any fixed power of \(4|M|_{\rm HS}/c\), and the mixed second derivatives on the probe are deterministically bounded by \(C\delta R^2\) by SEED62 (6) with the same path and coefficient bounds for \(v_D\). In particular the projected law of \(\chi\) times the field measure is rotation invariant at every exterior.

For a vector of fixed length r with uniformly random direction, its n projection is uniform on \([-r,r]\). Averaging the derivative of \(x f(x)\) gives \(f(r)\), also at zero by continuity. Consequently for either expectation \(\mathbb E=E_d,E\) one has
\[
 \begin{split}
 \mathbb E[\chi f(|V|)]
    &=\mathbb E[\chi(xf)'(H)]\\
    &=\mathbb E\left[\left\{\frac{\chi Z_{P_0}}{P_0H}
          +\frac{\chi P_0^2 H}{(P_0H)^2}
          -\frac{P_0\chi}{P_0H}\right\} H f(H)\right].              \tag{4}
 \end{split}
\]
The smooth products are extended by zero where the denominator might vanish. The last line is integration by parts on the **whole** derivative. On the omitted region we retain \(f(|V|)\), so no derivative of f needs a bound. Its price is \(O_p(b^k)\) for any fixed k by the mixed moments of the three H components. Such errors fit \(O_f(\sigma)\) by taking k large enough, since \(b^8\le C\sigma\).

One additional local coefficient occurs in (4). With \(h\cdot(d_1v_D)^2\) denoting pointwise multiplication on the face list,
\[
          P_0^2H=-\delta^2 F_n(h\cdot(d_1v_D)^2)+O_*(\delta^3R^2).
                                                                    \tag{5}
\]
To check (5), split off the site rotations in the parallel flow of SEED54c §2. Internal site phases cancel and the base conjugation fixes the n projection. The four signed edge phases left in a face have speeds of magnitude at most \(C/R\). At identity the product is a single phase of speed \(d_1v_D\), with zero second derivative in its imaginary n component. For one link deviation only its part commuting with n contributes. The perpendicular part remains perpendicular between two n phases. Thus on each linear term the second derivative gives exactly minus the squared total speed times the linear imaginary n component. Replace the sum of these components by the actual face component. This replacement and the remaining terms cost \(O_*(R^{-2}(\delta R)^2)\) per face before scaling, by SEED61 (8) and the two insertions. Include \(\delta\) from \(P_0^2 F\) and \(\|h\|_{\ell^1}\le CR^2\). This gives (5). Its displayed polynomial has coefficient mass at most \(C\delta^2\).

### 3. The surviving scalar tests

Write \(g(x)=x f(x)\), an odd test. In (4) expand \(1/(P_0H)\) through the linear term in \(\Omega\), and use \(1/c^2\) in the second term. For the centered contrast the result is
\[
 \begin{split}
 (\lambda_3-\mu_3)[f(|\cdot|)]
     ={}& c^{-1}D_1(x^2 f)-c^{-1}D_J(g)-c^{-1}D_{\mathcal D}(g)\\
       &-c^{-2}D_\Omega(x^2 f)+c^{-2}D_{P_0^2H}(g)
                                                    +O_f(\sigma).
 \end{split}                                                       \tag{6}
\]
Indeed the absolute coefficient errors apart from the cutoff are bounded in mixed norms by
\(C[(\delta^2R^4)^2+b\delta^2R^4+\delta^2\delta^2R^4]\le C'\sigma\), using (5) and SEED62 (3). The tests g and \(x^2 f\) have the \(4/3\) bound of §1, so SEED62c (7) pays their norms under \(\lambda,\mu\). We have used absolute mixed bounds only for these higher terms.

By SEED61b (4), SEED62 (8) and the transfer in SEED62c §2,
\[
 D_\Omega(x^2 f)=O_f(\delta^2R^4/T+\delta^3R^5),\quad
 D_{P_0^2H}(g)=O_f(\delta^2/(RT)+\delta^3R^2).
\]
For the second estimate use (5) and the single-factor odd bound. Both fit \(O_f(\sigma)\).

For the cubic in \(\mathcal D\), a derivative of g would cost a derivative of f. Instead in the tangential replacement SEED62 (7) allow its coefficient X to be a product of two local components, ordinary or residual. This has the same error \(O_f(1/(RT))\) on g, since X and its two first derivatives are bounded in fixed mixed norms by the product rule. On replacing one factor of a triple by its residual, each leading partner derivative now leaves a single-factor odd test, of price \(1/(RT)\), and coefficient errors \(O_*(\delta L+\delta LR/R)\). The term coming from \(HX\) has coefficient \(O(1/R)\) on a pair tested against \(xg=x^2f\), of price \(1/T\). Three residuals cost \(T^{-3/2}\). Thus the same triple price holds on g as on the smooth Stein test in SEED62 (10). Summing with SEED61b (4),
\[
                   D_{\mathcal D}(g)=O_f(\delta^2 R^5/(RT)+
                                             \delta^3 R^6)=O_f(\sigma).
\]

Finally, with \(u=\mathscr Sg\), equation SEED62 (9) gives
\[
                    D_J(g)=D_A(u)+D_{J\Omega'}(u')
                            = ZG[u]+O_f(\sigma).                   \tag{7}
\]
Here \(Gg=0\) and u is even. For clarity, \(u,u'\) have polynomial envelopes and second norms bounded by \(C u_f\) by SEED62c (3). The mixed \(WQ\) estimate uses \(u\) directly in second norm. The paired-product estimates in \(D_A\) need its parity and one controlled derivative, including the derivative on u in the square. The final damping step SEED62 (9) on the two perpendicular residuals uses \(\mathscr S u,(\mathscr S u)'\). Thus all the prices in SEED62 (11)–(12) and SEED62c §2 apply with u in place of the second Stein solution. The remaining coefficient is \(G[u]=G[xg]/c\) by Gaussian integration by parts.

Combining (3),(6),(7) gives the simultaneous estimate
\[
 \begin{split}
  (\lambda_3-\mu_3)[f(|\cdot|)]
   &= ZG[x^2(x^2-3c)f(x)]/(2c^3)+O_f(\sigma)\\
   &= ZG_3[j_3 f(|\cdot|)]+O_f(\sigma).                            \tag{8}
 \end{split}
\]
The \(-3c\) uses both contributions in (7) and (3). Keeping the first test alone would give \(-c\). By rotation averaging the same formula holds for an arbitrary test on \(\mathbb R^3\) with the polynomial envelope, using its \(L^2(G_3)\) norm. Indeed spherical averaging decreases that norm and preserves the envelope. Extend from smooth to Borel tests by bounded approximation and truncation with the same common envelopes as in SEED62c §2.

### 4. Compare radial events and close the entropy estimate

Equation (8) alone leaves a difficulty near zero. Restricting the scalar law to a small interval can give a much larger probability than the vector assigns to the ball of that radius. For a direct comparison use the radial Gaussian equation on three coordinates. For a smooth radial test \(f(r)\) put \(f_0=f-G_3[f(|\cdot|)]\) and
\[
       a(r)=\frac{e^{r^2/(2c)}}{c r^3}
                    \int_r^\infty t^2 e^{-t^2/(2c)} f_0(t)\,dt,
       \qquad U(x)=x a(|x|).
\]
Use the negative integral from 0 to r near zero, valid by centering. This gives the smooth extension there and
\[
           x\cdot U-c\,\operatorname{div}U=f_0(|x|),\qquad
        \nabla U=a I + (a'/r)xx^{\mathsf T}.
\]
For \(1<q\le2\) and also for \(q=\infty\),
\[
          \|U\|_{q,G_3}+\|\nabla U\|_{q,G_3}\le C_q\|f\|_{q,G_3}.   \tag{9}
\]
Here and below radial arguments of f are understood. It suffices to bound \((1+r^2)a\), since \(cr a'=(r^2-3c)a-f_0\). On \(r\le1\), the lower-tail formula costs at most \(C\int_0^1 u^2|f_0(ru)|\,du\). Minkowski in \(r^2dr\) uses \(\int_0^1 u^{2-3/q}du<\infty\). On \(r\ge1\) conjugate the upper-tail formula for \(r^2 a\) by the \(1/q\) power of the radial density. For finite q the Lebesgue kernel on \(t\ge r\ge1\) is
\[
     c^{-1}r^{2/q-1} t^{2-2/q}\exp(-(t^2-r^2)/(2cq')) .
\]
It is bounded by \(c^{-1} t\) times the exponential since \(q\le2\). Both row and column integrals are bounded, as in (2). For infinity bound the original integral by \(C r e^{-r^2/(2c)}\|f_0\|_\infty\) for \(r\ge1\) by one integration by parts. This proves (9).

Apply the first score in all three colors to U. Let \(\pi_3\) stand for either law \(\lambda_3,\mu_3\) and \(\mathbb E\) the corresponding expectation. The identity is
\[
 (\pi_3-G_3)f=
   \mathbb E\left[\sum_i(V_i-Z_{P_{0,i}})U_i(V)
                              +\sum_{i,j}M_{ij}\partial_j U_i(V)\right].
\]
Only the symmetric part of the derivative matrix enters. The two coefficient sizes are \(O_*(b)\) and \(O_*(\delta^2 R^4)\) by SEED62 (3). With \(q=32/31\), (9) gives the same absorption as SEED62c §1. Explicitly the right side is bounded by
\[
  bY\{\pi_3(|U|^q+|\nabla U|^q)\}^{1/q},\qquad Y=O_p(1),\quad Y\ge1 .
\]
For \(0\le f\le1\) the inner test has bounded supremum and Gaussian integral at most \(C G_3 f\). It is radial when using the Euclidean and Hilbert–Schmidt norms. Set \(\epsilon_3=(C_1 bY)^{32}\). The supremum of \(\pi_3 f/(G_3 f+\epsilon_3)\) over radial tests between zero and one is bounded by one plus a quarter of its own \(1/q\) power, by choosing \(C_1\) large. Return this bound to the difference estimate and rotate general tests to radial ones. Thus simultaneously on all Borel sets E,
\[
       \tfrac12 G_3(E)-\epsilon_3\le \pi_3(E)
         \le \tfrac32 G_3(E)+\epsilon_3,\qquad
                                      \epsilon_3=O_p(b^{32}).       \tag{10}
\]
As in the scalar proof one first passes the smooth-test difference estimate involving just \(G_3 f+\epsilon_3\) to Borel tests by approximation before absorbing. All ordinary and conditional fixed moments of V used here are bounded in outer norm by the three scalar mixed bounds.

We give the remaining steps to (1). For any test F of polynomial envelope let \(u=\|F\|_{2,G_3}\). Apply the radial identity to the spherical average of \(j_3 F\) at \(q=4/3\). By Hölder its Gaussian input norm is \(O(u)\). The lower- and upper-tail formulas used for (9) also preserve a fixed polynomial envelope for U and its first derivatives. On the excess \((\mu_3-2G_3)_+\) of mass at most \(\epsilon_3\), use its mass to the power \(1/(2q)\) times a fixed moment bound, as in SEED62c (7). Hence
\[
        |(\mu_3-G_3)(j_3 F)|\le Y_3 u+Y_4,\quad
                         Y_3=O_p(b),\quad Y_4=O_p(b^9).
\]
As \(Z=O_p(\tau)\) and \(b\tau\le C\sigma\), this replaces \(G_3\) by \(\mu_3\) in the signed term of (8) at the same price.

Let B denote the random square root on the first line of (1). Test the resulting estimate with the density of \(\lambda_3-\mu_3-Zj_3\mu_3\) against \(\lambda_3+\mu_3\), divided by \(C(1+|Z|)\) to give a fixed polynomial envelope. Before division the Gaussian second norm is at most \(\sqrt2 B+C(1+|Z|)\epsilon_3^{1/4}\) by (10). Undoing the division gives
\[
                  B^2\le Y_5 B+Y_6,\qquad
              Y_5=O_p(\sigma),\quad Y_6=O_p(\sigma b^8).
\]
Thus \(B=O_p(\sigma)\) by \(b^8\le C\sigma\).

The same raw spatial link list of SEED62c (8) suffices for V. Hence \(l=d\lambda_3/d\mu_3\) satisfies \(|\log l|\le C\beta R^3\). On \(\{l>8\}\) both masses are \(O(\epsilon_3)\) by (10), so its entropy contribution with integrand \(l\log l-l+1\) is \(O_p(\tau\sigma)\). On the remaining set the integral of \(|l-1-Zj_3|^2\) against \(\mu_3\) is at most \(9 B^2\). The same cubic estimate as in SEED62c §4 bounds the integrated Taylor error by \(C(B^2+|Z|^3)\). Replacing the squared linear response by \(Z^2\mu_3(j_3^2)\) costs \(C(B^2+|Z|B+Z^2\sqrt{\epsilon_3})\). Finally \(\mu_3(j_3^2)=G_3(j_3^2)+O(b)=3/(2c^2)+O(b)\) by the radial identity and the variance of the squared length of three independent Gaussian coordinates. This proves the second line of (1).

### 5. The restricted label experiment

For two independent exterior readings let \(l_0,l_1\) be the conditional densities relative to \(\mu_3\), with \(Z_0,Z_1\) the two values of the centered predictor Z. In this paragraph subscripts on Z denote copies. A fair sign selects one of the two conditional vector laws. Conditional on the readings, the expected squared posterior sign is exactly
\[
    G_{\rm pair}=\frac12\int\frac{(l_0-l_1)^2}{l_0+l_1}\,d\mu_3
             =\frac{3(Z_0-Z_1)^2}{8c^2}+O_p(\tau\sigma).           \tag{11}
\]
Indeed for each density the region outside \([1/8,8]\) has mass \(O(\epsilon_{3,i})\) under its own law, the ordinary law and the Gaussian by (10) in both directions. Under the other conditional law the mass is \(O(\epsilon_{3,0}+\epsilon_{3,1})\) by (10) again. On their union bound the integrand by \((l_0+l_1)/2\). On the common good set the difference from \((l_0-l_1)^2/4\) costs at most \(C\sum_i|l_i-1|^3\). Apply the cubic and square estimates of §4 to both, using Cauchy for the cross product. This yields (11) and
\[
                     E G_{\rm pair}=\frac{3E Z^2}{4c^2}
                                                +O(\tau\sigma).
\]
This leading term equals that in the mutual information. Either quantity can lie within the error. The argument also works in dimension one with the numerator factor three replaced by one throughout (11), using SEED62c.

For a translated list of vectors \(V_i\), if the tested reading Y and **all** preceding vectors are jointly measurable in the prescribed distance-\(d_i\) exterior of center i for every i, the chain rule in SEED62c (9) gives
\[
             I((V_i)_i;Y)+\sum_i I(V_i;V_{<i})\le C N\tau^2 .
\]
Any function of the list, including joint processing of all the spherical heights at these centers, obeys the corresponding information upper bound against Y. This does not differentiate or invert the Gram of a height family.

## Not done / not checked

**GAP:** The separated-list hypothesis excludes overlapping patches at unresolved spacings. The number of centers remains in the bound. The first-mask experiment requires the full relevant readings, with the common interface complement, corner, approximation costs and both spectral tails still open on the projection route. Apply the estimates at the issued coupling and volume with cutoff first at fixed outer index, then the same outer returns. No full selector or continuum mass-gap result follows.

## Resume here

For smaller separations first control how the information changes when earlier translated vectors are near the new center. The past must stay in the conditioning law. A chain bound on widely spaced centers by itself cannot be summed over interlaced subgrids.
