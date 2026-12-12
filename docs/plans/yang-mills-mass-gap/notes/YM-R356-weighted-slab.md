# YM-R356 | Slab compression with a local sixth-norm test

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson probability \(\mu\), probability Haar on each link, price \(1-\operatorname{Re}U_p\) per elementary face, coupling \(t\), even time period \(m\), spatial periods \(2m\) and \(V_{\rm sp}=(2m)^3\). Write \(X_j\) for its spatial field at time \(j\) and \(\mathcal C_b=(X_{-b},X_b)\). In the ensemble of YM-R300 (4) take a finite label \(A\) with positive priors \(\pi_a\), smooth positive gauge-invariant likelihoods \(f_a\) of unit integral, and \(\sum_a\pi_a f_a=1\) pointwise. Use nats and the original unit round energy on all links. Put
\[
           \bar E=\sum_a \pi_a\int|d\sqrt{f_a}|^2 d\mu,\qquad
           \Gamma(\theta)=\sup\{I(A:X_0)-\theta\bar E\}.
\]
For integers \(2\le r\le b\), we propose the range
\[
                   m\ge100 L b,\qquad t\ge A_0 b^2                  \tag{1}
\]
with \(L\) a sufficiently large fixed integer and \(A_0\) sufficiently large after fixing \(L\). The conditional bound is
\[
 \boxed{\displaystyle
       I(A:X_0)\le I(X_0:\mathcal C_b)+
           C V_{\rm sp}\left(\frac{\log t}{b^3}+\frac b{r^4}\right)
                         + C\frac{r^2}{t}\bar E .}                   \tag{2}
\]
With \(K(b;m,t)\) twice the log periodic Wilson integral at time length \(b\) less the log at \(2b\), both with the unchanged spatial periods and coupling, this implies for \(r=\lfloor b/(\log t)^{1/4}\rfloor\ge2\)
\[
       \Gamma(\theta)\le 2K(b;m,t)+C V_{\rm sp}\log t/b^3
                 \qquad \left(\theta\ge C_1 b^2/(t\sqrt{\log t})\right).
                                                                         \tag{3}
\]
Thus at \(b=\lfloor c_0\sqrt t\rfloor\) with sufficiently small fixed \(c_0>0\), if the **separate** periodic input \(K(b;b,t)\le C\log t\) holds, then at large \(t\) and under the circumference in (1)
\[
 \boxed{\displaystyle
        \Gamma(\theta)/V_{\rm sp}\le C t^{-3/2}\log t
                          \qquad(\theta\ge C_2/\sqrt{\log t}).}     \tag{4}
\]

## Labels

**conjectured**. Paper argument for independent review. We use the empirical rectangle estimates and open interpolation of YM-R355, the Dirichlet slab chart of YM-R336, the record and conditional law in YM-R335 and YM-R345, and the observations of YM-R343 with \(R=b\). We prove replacements for the coverage and background hypotheses that formerly required an approximation of order \(1/b\) at every link. The support of the comparison law stays convex. No measurements or formal replay.

## Evidence

### 1. Local norms and scalar estimates

Relabel the slab \(0,\ldots,H\), \(H=2b\), with its two spatial caps fixed. The free links \(\mathcal I\) are all temporal links and all interior spatial links. Use one positive orientation per link. Partition the spatial vertices into products \(B\) of half-open intervals of lengths in \([b,2b]\) as in YM-R345. A column of links over \(B\) contains those with spatial tail in \(B\) at every available level. We use a small constant \(\xi>0\). The local test for an array of nonnegative errors \(a_i\), allowing also cap links, is
\[
                \sum_{i\ {\rm over}\ B} a_i^6\le \xi^6 b^{-2}
                            \qquad\text{for every } B .             \tag{5}
\]
Errors absent from a test are set to zero. Constants multiplying \(\xi\) by fixed factors in auxiliary applications can be absorbed by taking \(\xi\) smaller.

Let \(d\) denote scalar differences and
\[
              N_b(\phi)=\sum_{i=(x,y)\in\mathcal I}
                           |\phi_x-\phi_y|^2+b^{-2}\sum_x|\phi_x|^2
\]
for real \(\phi\) with arbitrary cap values. From (5),
\[
       \|a\|_\infty\le \xi b^{-1/3},\qquad
       \sum_{i=(x,y)} a_i^2(\phi_x^2+\phi_y^2)\le C\xi^2 N_b(\phi).
                                                                         \tag{6}
\]
Here the second sum can include the spatial cap links. Indeed, on each column \(\|a\|_4\le C b^{4(1/4-1/6)}\xi b^{-1/3}\le C\xi\) in unnormalized counting norms. Use Hölder and the discrete Sobolev inequality on the column of vertices enlarged by a single spatial lattice step,
\[
                   \|\phi\|_4\le C(\|d\phi\|_2+b^{-1}\|\phi\|_2).
\]
For this inequality bound \(|f(x)|\) along each coordinate line by the sum of absolute first differences plus the line mean of \(|f|\). Multiply the four line bounds to power \(1/3\) each and sum using the product Hölder inequality for functions omitting one coordinate apiece. This gives \(\|f\|_{4/3}\le C(\|df\|_1+b^{-1}\|f\|_1)\). The product inequality follows by Hölder in one coordinate on the three factors containing it, then Hölder between the remaining factor and that product followed by the analogous inequality in three dimensions, down to two. Apply to \(f=|\phi|^3\), bound its first differences in first norm by \(C\|\phi\|_4^2\|d\phi\|_2\) and its first norm by \(\|\phi\|_4^2\|\phi\|_2\). The enlarged columns have bounded overlap. In the sum of first differences move each spatial cap edge one layer inward using the two end temporal links. The resulting path lengths and multiplicities are bounded, giving (6).

We also need two estimates for the **ordinary scalar** Green column \(g=(d^*d)^{-1}\delta_z\) at any interior source with zero Dirichlet cap values. Extend it by zero to the caps and let \(\bar g_i=(g_x+g_y)/2\) on free edges. We claim
\[
                 \sum_{i\in\mathcal I}\bar g_i a_i^2\le C\xi^2,
               \qquad
                 \sum_{i\in\mathcal I}|(dg)_i|a_i\le C\xi .          \tag{7}
\]
For details use graph distance from \(z\), with periodic spatial coordinates. On dyadic edge shells where one plus the smaller endpoint distance is in \([s,2s)\), \(s=1,2,4,\ldots\), one has
\[
        \max\bar g_i\le C s^{-2}e^{-cs/b},\qquad
                   \|dg\|_{2,{\rm shell}}\le C s^{-1}e^{-cs/b}.     \tag{8}
\]
The heat kernel of the walk killed at both caps has supremum at most \(C(1+u)^{-2} e^{-cu/b^2}\) at heat time \(u\) by the product estimates of YM-R336 Section 1. For \(u\ge b^2\) absorb the polynomial ratio from the bound \(C b^{-4}\) into half the survival exponent. Split the heat into two equal times. At distance \(j\) one half travels at least \(j/2\), so symmetry and the supremum bound on the other half give the extra factor
\[
                     C\exp[-c\min(j^2/(1+u),j)].
\]
Indeed on the lifted walk at least one coordinate travels at least \(j/8\), and the moment generating function of that displacement at time \(u/2\) is \(\exp[u(\cosh\lambda-1)]\). Use \(|\lambda|\le1\), and discard paths killed at the ends. For \(j\ge1\), half of the two exponential costs gives \(e^{-c'j/b}\), using \(u/b^2+j^2/(1+u)\ge2j/b-1/b^2\). Integration of the remaining bound costs \(O(j^{-2})\), by splitting at \(1+u=j\) and substituting \(j^2/(1+u)\) in the upper range. At \(j=0\) use the integrated supremum. This proves the first bound in (8). For the second, test the Green equation by \(\chi^2 g\) with \(\chi=1\) on the shell endpoints, supported at distances between \(s/3\) and \(4s\) and having differences \(O(1/s)\), for \(s\ge8\). The identity on one edge
\[
     (g_x-g_y)(\chi_x^2 g_x-\chi_y^2g_y)
             =(\chi_x g_x-\chi_y g_y)^2-g_x g_y(\chi_x-\chi_y)^2
\]
bounds the shell energy by \(C s^{-2}\) times the sum of \(g^2\) in a bounded enlargement. There are at most \(C s^4\) vertices there and the pointwise bound applies. For smaller \(s\) use \(\sum |dg|^2=g(z)\le C\).

Each shell meets at most \(C(1+s/b)^4\) columns, using a harmless extra power, and has at most \(C s^4\) edges. Hölder and (5) give
\[
          \|a\|_{2,{\rm shell}}
             \le C\xi s^{4/3} b^{-1/3}(1+s/b)^{2/3}.
\]
Insert this in (8), with Cauchy for the second sum of (7). The two sums over \(s\le b\) converge geometrically from the factors \((s/b)^{2/3}\) and \((s/b)^{1/3}\), respectively. At \(s>b\) the exponential pays for the remaining powers. This proves (7) uniformly in the source and in the large spatial circumference.

### 2. Dirichlet chart coverage under (5)

At any background \(V_i\) on the free links put \(O_i=\operatorname{Ad}_{V_i}\) on real quaternions, \(D h=h_x-O_i h_y\) on \(i=(x,y)\) and use the adjoint with output at interior vertices. Work in the slice \(\mathscr L_V=\ker D^*\) on imaginary free link arrays. For gauges \(k\) equal to one at both caps, take the chart of YM-R336
\[
   U_i=k_x q(u_i)V_i k_y^{-1},\qquad q(u)=\sqrt{1-|u|^2}+u,\qquad
   \Omega=\left\{u\in\mathscr L_V:
       \sum_{i=(x,y)\in\mathcal I}|u_i|^2(\phi_x^2+\phi_y^2)
                             \le\epsilon^2 N_b(\phi)\ \forall\phi\right\}.
                                                                         \tag{9}
\]
Use \(\epsilon>0\) small. This convex support, injectivity, nonsingular differential and the bound \(|\nabla^2\log J_V(u)[\alpha,\alpha]|\le C\|\alpha\|^2\) on the log Haar Jacobian are exactly those in YM-R336 Sections 1–2. We claim strict coverage if a representative \(A_i\) obtained by an interior gauge satisfies (5) with \(a_i=|A_i-V_i|\), for sufficiently small \(\xi\) after fixing \(\epsilon\).

Follow the short paths from \(V_i\) to \(A_i\), whose current chords are bounded by \(a_i\). Denote also the current field by \(A_i\). On a continued inverse of (9) from identity set
\[
 \begin{gathered}
      h=k^{-1},\qquad z=h-1,\qquad
      (T f)_i=f_x(A_i V_i^{-1}-1),\\
      E=(D+T)h=D z+T h,\qquad
      \lambda_x=\tfrac12\sum_{i\ni x}|E_i|^2,\qquad
      \delta_h=\|z\|_\infty .
 \end{gathered}
\]
Then \(|u_i|\le|E_i|,\ |(T f)_i|\le a_i |f_x|\). The slice equation is stationarity of \(\frac12\|E\|^2\) on the unit spheres of the interior \(h_x\), so YM-R336 (7)–(8) yield for every quaternion test \(\psi\) vanishing on the caps
\[
       \langle Dz,D\psi\rangle
            =\langle\lambda h,\psi\rangle-\langle Th,D\psi\rangle
                                                -\langle E,T\psi\rangle .
                                                                         \tag{10}
\]
Assume \(\delta_h\) stays below a small fixed constant. For nonzero \(\delta_h\) use \(\psi=g z\) with \(g\) based at a maximum of \(|z|\). The left side is \(B_g+\delta_h^2/2\), where \(B_g=\sum_i \bar g_i |(Dz)_i|^2\), by the scalar Green identity. Since \(\langle h_x,z_x\rangle=|z_x|^2/2\), the first term on the right is bounded by \(C\delta_h^2(B_g+\xi^2)\) by (7). The remaining terms in absolute sum are at most
\[
 \begin{aligned}
    &C\sum_i\bar g_i a_i\big(|(Dz)_i|+\delta_h |E_i|\big)
                                  +C\delta_h\sum_i |(dg)_i|a_i\\
    &\hspace{35mm}\le B_g/4+C\xi^2+C\delta_h\xi
 \end{aligned}
\]
by the product rule, (7) and Young's inequality. Absorption gives \(\delta_h\le C\xi\), also when \(\delta_h=0\).

For \(\psi=\phi^2 z\) and \(B_\phi=\sum_i\overline{\phi^2}_i|(Dz)_i|^2\), the left side of (10) is at least \(3B_\phi/4-C\delta_h^2\|d\phi\|^2\). Here bars on a scalar denote the average of the two endpoint values. Use \(|d(\phi^2)_i|\le2\sqrt{\overline{\phi^2}_i}|d\phi_i|\) in the product rule. Now (6) bounds the first term on the right by \(C\delta_h^2(B_\phi+\xi^2 N_b(\phi))\), and the remaining terms in absolute sum by
\[
                B_\phi/4+C\xi^2 N_b(\phi)+C\delta_h^2\|d\phi\|^2 .
\]
These estimates follow by replacing \(\bar g_i\) with \(\overline{\phi^2}_i\) in the preceding edge estimates and using Cauchy on \(\sum_i a_i\sqrt{\overline{\phi^2}_i}|d\phi_i|\). No boundary values of \(\phi\) are prescribed. Thus (6) gives
\[
            \sum_{i\in\mathcal I}|u_i|^2(\phi_x^2+\phi_y^2)
                       \le C(B_\phi+\xi^2 N_b(\phi))
                       \le C'\xi^2 N_b(\phi).
\]
Take \(\xi\) small enough to stay strictly inside both the gauge cutoff and (9). The smooth local inverse, compactness at a limiting path parameter and injectivity, as in YM-R336 Section 3, continue this inverse to the end. Undoing any preliminary interior gauge proves the coverage claim.

### 3. Curvature with weighted background errors

Let \(W_i\) repeat the fixed bottom field \(U^-\) with identity temporal links. Permit exceptional free links with arbitrary \(V_i\), requiring \(V_i=W_i\) elsewhere. Write \(U^{\rm top}\) for the fixed top after its recorded rotation. Permit exceptional top edges, setting their test error to zero. On every spatial block require
\[
     \sum_{e\ {\rm over}\ B,\ {\rm top\ nonexceptional}}
                       |U^{\rm top}_e-U^-_e|^6\le \xi^6 b^{-3}.       \tag{11}
\]
Use the spatial patches \(Q_P\) and weights \(\chi_P\) of YM-R336 Section 4 at spacings in \([L b,2 L b]\), including the four-step padding. The weights have sum of squares one, bounded overlap and neighbor changes at most \(C/(L b)\). A good patch has a specified spatial frame \(\omega^P\) on \(Q_P\) with
\[
     \sum_{e=(x,y)\ {\rm internal\ to}\ Q_P}
          |\omega^P_x U^-_e(\omega^P_y)^{-1}-1|^6\le \xi^6 b^{-3}.   \tag{12}
\]
As there, let \(\mathcal F\) contain every exceptional free link, every free participant of a face with an exceptional free or top link, and all free links with spatial tail in any failed patch. For a slice variation \(\alpha\) use \(\alpha_i^P=\chi_P(x)\operatorname{Ad}_{\omega^P_x}\alpha_i\) at a free link with spatial tail \(x\) on a good patch. Use zero outside the support of the weight and zero spatial variations at the two caps.

Denote by \(\mathcal E(a)\) the sum of squares of ordinary first differences of all components of a variation \(a\), including spatial components on levels \(0,\ldots,H\) with zero cap values and temporal components on \(0,\ldots,H-1\). Set \(E_b(a)=\mathcal E(a)+b^{-2}\|a\|^2,\ E_*=\sum_{P\ {\rm good}}\mathcal E(\alpha^P)\). We claim the same scale estimates as YM-R343 (9). In the coordinates of (9) at \(k=1\) let \(S_V\) denote the sum of Wilson face prices on the slab. For \(2\le s\le b\),
\[
  \nabla^2 S_V(u)[\alpha,\alpha]\ge
       c s^{-2}\|\alpha\|^2-C\|\alpha_{\mathcal F}\|^2
                              -C s^{-2}\|\mathcal M_s\alpha\|^2,    \tag{13}
\]
where \(\mathcal M_s\) is the map of normalized component sums on boxes in YM-R343 (7). We verify the changes to its proof.

Rotate all levels by the good-patch frame, extended arbitrarily beyond its patch. The rotated repeated bottom errors in (12) obey (5) up to an absolute constant because there are \(2b+1\) layers. The nonexceptional top after rotation is bounded in chord by the bottom error plus the chord in (11). Thus on faces meeting the variation support, after setting rotated exceptional backgrounds to identity, each background can be written \(q(w_i)\) with \(|w_i|\) satisfying (5) up to an absolute constant. Use zero for \(w_i\) outside the needed edges. This is possible since the maximum chord is small by (6). On affected exceptional faces every free variation lies in \(\mathcal F\). The change in the directional Hessian costs at most \(C\|(\alpha^P)_{\mathcal F}\|^2\) by bounded incidence and the uniformly bounded second derivatives on the chart, even at arbitrary original backgrounds. This is a quadratic form estimate only.

First, for the ordinary divergence at the interior vertices, compare \(d^*\alpha^P\) to the rotation and weighting of \(D^*\alpha=0\). Exactly as in YM-R336 (15), outgoing terms agree. In an incoming term first move the weight between endpoints, costing \(C/(Lb)\) times the original variation. With the weight at the tail the remaining error is bounded by \(C |w_i||\alpha_i^P|\) on nonexceptional edges and by \(2|\alpha_i^P|\) at exceptions. Apply (6) to the lengths of each localized component, copying the last temporal value onto the top layer. Their scalar \(N_b\)'s are bounded by \(C E_b(\alpha^P)\). Summing gives
\[
     \sum_{P\ {\rm good}}\|d^*\alpha^P\|^2
          \le C\xi^2 E_*+ C b^{-2}(\xi^2+L^{-2})\|\alpha\|^2
                                          + C\|\alpha_{\mathcal F}\|^2.
                                                                         \tag{14}
\]

Second, write \(v_i\) for the tail rotation of the slice coordinate \(u_i\), with zero values on cap edges, and use any variation \(a\) with zero spatial cap data. On a face \(f\) put \(\rho_f=\sum_{i\in f}(|v_i|+|w_i|)\) and \(a_f^*=\sum_{i\in f}|a_i|\). For the fields \(q(v_i)q(w_i)\) we have
\[
             \sum_f \rho_f^2(a_f^*)^2
                   \le C(\epsilon+\xi)^2 E_b(a).                   \tag{15}
\]
Indeed, (9) for \(v\) and (6) for \(w\) apply to the component lengths as above. Moving a component from its base to a nearby endpoint costs boundedly many ordinary differences times the maximum squared coefficient \(C(\epsilon+\xi)^2\). This also proves (15) for any fixed enlargement by adjacent faces, using zero spatial end data and the copied temporal value at the top.

Write \(d_{\rm ext}\) for the ordinary curl. In the Hessian computation of YM-R336 (16)–(18), (15) and Cauchy bound the error from \(\|d_{\rm ext}a\|^2\) by \(C(\epsilon+\xi)E_b(a)\), apart from
\[
                    \sum_f\langle(d_{\rm ext}(v+w))_f,
                                                \mathcal B_f(a,a)\rangle ,
\]
where \(\mathcal B_f\) is the face product's quadratic second variation at identity. Interior summation by parts gives a local coefficient \(v\) or \(w\) times a component of \(a\) and a first difference of \(a\), with the same bound by (15). For each time boundary the remaining coefficient is from the fixed spatial \(w\) only. The quadratic on the neighboring temporal face vanishes when both spatial variations are zero and its two temporal variations coincide, since the corresponding varying product is identity. One spatial variation is already zero. By bounded bilinear coefficients, as in YM-R343 Section 1,
\[
      |\mathcal B_f(a,a)|\le C a_f^*
             \left(|\nabla_{\rm time} a_{\rm sp}|
                                +|\nabla_{\rm sp} a_{\rm time}|\right)_f .
\]
Thus (15) including the caps and Cauchy bound the two boundary contributions by \(C(\epsilon+\xi)E_b(a)\) as well. There is no need for a pointwise \(O(1/b)\) bound at the ends.

Use this estimate with \(a=\alpha^P\), the identity
\(\|d_{\rm ext}a\|^2+\|d^*a\|^2=\mathcal E(a)\) of YM-R336 (13), and (14). The partition error on the ambient Hessian is at most \(C(Lb)^{-2}\|\alpha\|^2\) by YM-R336 (19). Failed patches cost \(C\|\alpha_{\mathcal F}\|^2\). This gives
\[
  \nabla^2 S_V(u)[\alpha,\alpha]\ge
           c E_*- C\|\alpha_{\mathcal F}\|^2
                - C b^{-2}(\epsilon+\xi+L^{-2})\|\alpha\|^2 .       \tag{16}
\]
The constants are independent of \(L\) since only its inverse scale and bounded overlap have entered. The means in YM-R343 (7) sum each component of each good-patch variation over product boxes of side counts in \([s,2s]\) divided by the square root of the box volume. Each map has norm at most one, at most \(C V_{\rm sp} b/s^4\) rows and satisfies
\[
          \|\alpha\|^2\le C s^2 E_*+\|\mathcal M_s\alpha\|^2+
                                                    \|\alpha_{\mathcal F}\|^2
\]
by the partition of squares and product variance bound there. Choose \(L\) large, \(\epsilon\) small, then \(\xi\) small enough also for Section 2. Since \(s\le b\), insertion in (16) proves (13).

### 4. A finite record with a smooth block test

Fix the constants of Section 3, then choose a sufficiently small constant \(\delta>0\) and finally \(A_0\) sufficiently large in (1). Use the following finite choices at fixed original caps \(U^-,U^+\). All nonnegative amplitudes for a draw have sum of squares one, with their squares giving the draw probabilities.

* At each lower corner \(p\) of a block \(B=B_p\), use the averaged anchor of YM-R345 (11). For \(g_x\) the original temporal column product from the bottom to the top, form
\[
           a_p'=|B|^{-1}\sum_{x\in B} U^-_{p,x}g_x(U^+_{p,x})^{-1}.
\]
The cap paths are ordered coordinate runs. Use the smooth net draw of radius \(\delta\) at its normalization, with the special identity symbol and cutoffs at \(1/2,3/4\) as in that note, giving a center \(c_p\). This alphabet has bounded size at fixed \(\delta\).
* In each initial cell over a closed spatial block with height \(H\) interpolate between frames one at the bottom corners and \(c_p\) at the top corners. Use the two fields \(U,W\) and the nested grids of YM-R345 Sections 2 and 4. At each new interior vertex the unnormalized value \(Z\) is the multilinear average of \(W_{v,z}^{-1}F_v U_{v,z}\) over the older corners \(v\). Normalize if \(|Z|\ge3/4\), use the original temporal column product to this vertex if \(|Z|\le1/2\), and draw smoothly with sine and cosine amplitudes in between. Record interior branches. On the top always use normalization at \(|Z|\ge1/2\) and identity otherwise. On the bottom the frame remains one. Active corner paths on any shared face stay in the face. In particular the transformed top depends only on the caps and anchor symbols on **every** history.
* Write \(A_i=F_x U_i F_y^{-1}\) in the resulting frame and \(U^{\rm top}\) for the transformed top. For each spatial block \(B\) put
\[
   S_B=\sum_{i\in\mathcal I\ {\rm over}\ B}|A_i-W_i|^6,\qquad
                    z_B=b^2 S_B/\xi^6 .
\]
Draw a default with amplitude \(\cos\vartheta(z_B)\) and an exceptional choice with amplitude \(\sin\vartheta(z_B)\), using a smooth nondecreasing angle zero through \(1/2\) and equal to \(\pi/2\) from \(1\) onwards. The default sets \(V_i=W_i\) on all free links over \(B\). On the other branch mark all these free links exceptional and independently draw a net center \(V_i\) at each \(A_i\) of radius \(c\xi/b\), using the smooth amplitudes of YM-R335 (8). Choose \(c>0\) so \(C b^4(c\xi/b)^6\le\xi^6 b^{-2}\), with \(C b^4\) the bound on the number of links in a column. Record the branch and all these net symbols.
* On the top test (11) first with no exceptions in each \(B\), marking the whole block of top edges if it fails. Test (12) using the three-dimensional bottom interpolation against identity with ordered corner paths from the lower corner of the patch as initial frames. Declare the patch failed on any needed normalizer below \(3/4\) or failure of (12). These tests and all maps in Section 3 are determined by the original caps and the record. No extra output is required for the top or bottom tests.

For every positive draw probability the representative \(A_i\) obeys (5) against the recorded background, including on every exceptional block. The bottom frame is fixed and the top change is predetermined at fixed caps and record. After that change \(A_i\) is an interior-gauge representative of the free field. At arbitrary fixed caps the probabilities are invariant under all interior gauges fixing the caps, by covariance of the interpolation and temporal fallback as in YM-R345 Section 4. Thus Section 2 applies even on fields where every test fails. In the reference measure there will be no restriction by the tests.

### 5. Probability and derivative costs

To control any specified initial cell, interior vertex, block or patch use one deterministic local list of YM-R355 with exponent \(P=30\). Use the full slab and spatial maximum radius \(16 L b\) about that location as in YM-R345. Include all straight rectangles there of sides at most \(6 L b\), the relevant four-dimensional initial cells and their two three-dimensional caps, and the relevant bottom patches. There are polynomially many placements since \(b\le\sqrt t\). Any enlarged lists in the proof of YM-R355, possibly outside the slab, enter only the unconditional probability estimate. Use \(\tau,\nu\) of that note, so
\[
        b^{2/3}\tau=o(1),\qquad b\nu\le A_0^{-1/2}+o(1)             \tag{17}
\]
uniformly as \(t\to\infty\) in (1). By increasing \(A_0\) all required smallness thresholds hold even at fixed \(b\).

On the specified event each summand of \(a'_p\) differs from \(g_p\) by at most \(C_L b^{2/3}\tau\) by exchanging the full vertical run with at most three cap runs. The supported symbols satisfy \(|c_p-g_p|\le2\delta\) by (17). For each initial cell the edge discrepancy per unit length at the corners for \(U,W\) is thus at most \(C_L(\delta/b+b^{-1/3}\tau)\), including top edges by their corresponding full vertical rectangles. Both fields meet the hypotheses of YM-R355 (11) on this cell and separately on its top. In particular repeated spatial marks for \(W\) come from the bottom and mixed marks vanish. Choose \(\delta\) small so that (17) and the initial bound allow (11) of that note. Every normalization in this cell succeeds by induction, uniformly over its supported choices, and
\[
    \begin{aligned}
       S_B^{1/6}&\le C_L b^{4/6}(\delta/b+b^{-1/3}\tau+\nu),\\
       \left(\sum_{e\ {\rm over}\ B,\ {\rm top}}
                          |U^{\rm top}_e-U^-_e|^6\right)^{1/6}
                     &\le C_L b^{3/6}(\delta/b+b^{-1/3}\tau+\nu).
    \end{aligned}                                                     \tag{18}
\]
Each edge with spatial tail in a half-open block lies in the corresponding closed cell. On a bottom patch the initial ordered corner paths have per-length discrepancy at most \(C_L b^{-1/3}\tau\) by exchanging the last run across at most two others. Apply the three-dimensional estimate there to give the second bound in (18) for the sixth root in (12), with \(\delta=0\). Thus by first shrinking \(\delta\) and then increasing \(A_0\) we can ensure \(z_B\le1/2\) and all the local tests in (11)–(12). Every location used for its own anchor averages, corner paths and ancestors is in the specified neighborhood, including across a seam by consistent short lifts. No global success event or conditional probability estimate at realized caps is required.

Write \(D\) for the total discrete record, \(p_d=s_d^2\) for the conditional probability of a record given the stationary field with \(s_d\) the nonnegative product of amplitudes. Then
\[
        \mathbb E|\mathcal F|\le C V_{\rm sp} b t^{-30},\qquad
                 H(D\mid\mathcal C_b)\le C V_{\rm sp}/b^3 .          \tag{19}
\]
There are \(O(V_{\rm sp}/b^3)\) blocks and patches, each having \(O_L(b^4)\) free links in its column, with a bounded number of incident faces per edge. Failure at each specified location costs at most \(C t^{-30}\) in unconditional probability. This proves the first bound. The anchors cost \(O(V_{\rm sp}/b^3)\) by alphabet size. Among \(O(V_{\rm sp}b)\) interior vertices each fallback has probability at most \(C t^{-30}\). The same bound holds for the exception bit on each block. Use binary entropy on these flags, then on an exceptional block at most \(C b^4\log t\) nats for its net symbols, by the alphabet size \(O((b/\xi)^3)\) per link. These additional charges are bounded by \(C V_{\rm sp} b t^{-30}\log t\).

At fixed original caps the amplitudes are smooth in the free variables. Any dependent normalized branch vanishes in a neighborhood of a zero denominator through its own amplitude, as in YM-R345 Section 4.1. The top decision and the patch tests are fixed at each history. Write \(d_{\mathcal I}\) for the original free derivative. We claim
\[
 \begin{aligned}
   \int\sum_d|d_{\mathcal I}s_d|^2d\mu
        &\le C\frac{V_{\rm sp}}{b^3}
                \left(b^{-2}\delta^{-2}+(b^7+b^{15}+b^9)t^{-30}\right),\\
   \frac{r^2}{t}\int\sum_d|d_{\mathcal I}s_d|^2d\mu
        &\le C V_{\rm sp}/b^3 .                                    \tag{20}
 \end{aligned}
\]
Indeed, at one anchor the spatial average on disjoint temporal columns gives squared Hilbert–Schmidt derivative at most \(C H/|B|\le C/b^2\) before the smooth draw of squared derivative cost \(C/\delta^2\). At a supported history, (14) of YM-R345 bounds each interior frame derivative, that of the unnormalized \(Z\), and that of each \(A_i\) by \(C b^{3/2}\) in Hilbert–Schmidt norm. This uses at most \(K=\lceil\log_2(2b)\rceil\) refinements, with old derivative norms multiplied by at most two and path derivative cost \(C\sqrt b\) added at each level. Thus the squared derivative sum of a vertex decision is at most \(C b^3\), vanishing outside its transition. There are \(O(b^4)\) such vertices per block. For a block decision use
\[
        \|d_{\mathcal I} S_B\|\le C b^4 b^{3/2},\qquad
        \|d_{\mathcal I} z_B\|^2\le C_\xi b^{15}.
\]
The first estimate uses bounded chords and the derivative bound for a single link. Its decision derivative vanishes for \(z_B\le1/2\). On the exceptional branch each net draw has squared derivative sum at most \(C_\xi b^5\), with \(O(b^4)\) links. All nonanchor charges are therefore supported on the complements of their respective unconditional local events for every supported prefix.

For each successive draw the squared derivatives of the joint amplitudes sum to the preceding charge plus the new charge averaged with the preceding squared amplitudes. The cross term vanishes by differentiating the sum of squares one of the new amplitudes. A zero of a smooth nonnegative amplitude has zero derivative. This proves the first line of (20) by averaging prefixes and then the stationary field. The second follows since \(r^2/t\le1\) and \(b\le\sqrt t\). The penalty \(b^{15}\) leaves a large margin in the chosen probability exponent.

### 6. Use the same comparison law through the last observation

We detail the dependence on the record in applying YM-R343 Sections 3–5. First integrate the exterior at the **original** caps to get the slab label likelihoods \(\widehat f_a\) of YM-R335 (5), whose averaged free energy is at most \(\bar E\). At these caps and a fixed record \(d\) with probability \(P_d>0\) rotate the top by the recorded frame. This is a fixed isometry on the incident temporal links, preserving all the slab prices with the correspondingly rotated top links. Use the unweighted prior in the chart (9) with gauge integrated out, a measure \(\gamma_d\) of mass \(m_d\le1\). By coverage and interior gauge invariance,
\[
       P_d=\int p_d\,d\gamma_d,\qquad
       \nu_d=p_d\gamma_d/P_d,\qquad \omega_d=\gamma_d/m_d,\qquad
       D_{\rm KL}(\nu_d\Vert\omega_d)\le-\log P_d .
\]
The two probability laws are the actual and comparison laws of \(u\) before the noisy observations. The last inequality uses \(0\le p_d\le1\) and \(m_d\le1\).

Starting at \(s_0=b\), use \(s_{j+1}=\max(r,\lceil s_j/2\rceil)\) until reaching \(r\), with one scale if \(r=b\). Observe \(u_{\mathcal F}\) with independent noise variance \(1/(K_0t)\) per real coordinate and then all \(\mathcal M_{s_j}u\) with independent noise variances \(s_j^2/(K_0t)\), using centered Gaussian noises and fixed large \(K_0\). Call the whole output \(Y\). The maps, background and domain are fixed for all these scales. The channel conditional on \(u\) is identical for the two laws, with fresh noise at each step. By (13) and the log Jacobian bound, the posterior under \(\omega_d\) after the exceptional observation and through scale \(s_j\) has potential Hessian at least \(c t/s_j^2\) on \(\Omega\) for every output history. Indeed the exceptional and current quadratic penalties absorb the two losses in (13), all earlier penalties are convex, and \(t/b^2\) is large. No such curvature assertion about the posterior under \(\nu_d\) is needed.

Under the actual law the initial group costs at most \(C V_{\rm sp}\log t/b^3\) in label information averaged over the caps and record, by (19), the initial row count \(C V_{\rm sp}/b^3\), and the scalar Gaussian variance bound. The inputs are uniformly bounded at each link by (9), and the initial row magnitudes are at most \(C b^2\). At every finer stage the previous comparison posterior has curvature \(ct/s_{j-1}^2\), the mean map has norm at most one, and \(s_{j-1}/s_j\le2\). Thus the prediction bound of YM-R343 (19)–(22) applies. In particular the divergence of the entire output list is at most \(-\log P_d\) by data processing. The squared prediction errors normalized by each new noise variance, using the comparison conditional predictor, have a joint exponential moment under the comparison output law bounded by the exponential of a constant times the summed row count at a small fixed exponent. This follows by the linear tilt variance bound under the previous curvature and iteration, since each error is a function of the outputs through its stage. The entropy inequality then pays the output divergence only once in transferring the sum to the true law. Gaussian comparison with the same fresh covariance bounds the label information of each refinement by half its normalized prediction error after noise subtraction. The summed row count is \(O(V_{\rm sp} b/r^4)\) by geometric summation of (13)'s counts. Averaging the divergence charge costs at most \(H(D\mid\mathcal C_b)\). Hence
\[
        I(A:Y\mid\mathcal C_b,D)\le
                   C V_{\rm sp}\left(\frac{\log t}{b^3}+\frac b{r^4}\right).
\]

After the final observation, use the comparison posterior with curvature \(ct/r^2\). The actual label-conditioned density relative to it is proportional to \(s_d^2\widehat f_a\). The convex-domain log-Sobolev argument and posterior averaging of YM-R343 (23) and YM-R335 (19)–(20) give
\[
        I(A:\mathcal I\mid\mathcal C_b,D,Y)
                 \le C\frac{r^2}{t}\left(
                        \bar E+\int\sum_d|d_{\mathcal I}s_d|^2d\mu\right),
\]
where \(\mathcal I\) in the information denotes the free field. In this step the gradients act on \(s_d\sqrt{\widehat f_a}\), and the true posterior weights cancel the normalizations. The coordinate comparison uses the fixed representative \(q(u_i)V_i\) with bounded differential. The derivative of the sampled frame was charged in (20) for the selection probabilities. Thus (19)–(20), the two information bounds and the chain rule of YM-R335 (6) prove (2), using \(b^{-3}\le b/r^4\).

By YM-R318 (22), \(I(X_0:\mathcal C_b)\le2K(b;m,t)\). At the indicated integer \(r\) we have \(b/r^4\le C\log t/b^3\) and \(r^2/t\le b^2/(t\sqrt{\log t})\). Taking the supremum proves (3). Under the extra periodic assumption of (4), YM-R165 (1) gives \(K(b;m,t)\le(2m/b-1)^3 K(b;b,t)\le C V_{\rm sp}\log t/b^3\). The stated choice of \(b\) then proves (4).

## Not done / not checked

GAP: The weighted coverage, boundary Hessian estimate, smooth block record and empirical input all require independent review. The pressure premise of (4) is separate. The upper bound on total capacity in (4) still diverges on physical meshes. It does not bound the larger compressed heat log return, construct a continuum theory, establish the physical seed or prove a mass gap.

## Resume here

Audit the dyadic Green bounds in (7)–(8), the use of the unrestricted cap values in (6), and the endpoint cancellation before (16). For each record verify both the unconditional support of the rare derivative charges and the strict coverage with its chosen background, including when a whole column is exceptional.
