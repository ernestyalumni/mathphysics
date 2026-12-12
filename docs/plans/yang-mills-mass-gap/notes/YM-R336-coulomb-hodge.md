# YM-R336 | A Dirichlet Coulomb chart and a localized curvature estimate on a slab

## Result

Take the spatial three-torus of periods \(2m\) and the time interval \(j=0,\ldots,H\) with \(H=2b,\ b\ge2\) integral. Let \(V_{\rm sp}=(2m)^3\). Work with unit quaternions and real counting metrics. The bottom and top spatial links are fixed. The free links \(\mathcal I\) consist of all interior spatial links and all temporal links. Gauges \(k\) have value one on both caps. All links are based in positive directions, with \(i=(x,y)\) denoting an oriented edge in the slab. The price per face is half the squared chord of its product from identity. Write \(S\) for their sum, with cap-only terms immaterial.

Use a background \(V_i\) of arbitrary unit quaternions on the free links, with adjoint transports \(O_i=\operatorname{Ad}_{V_i}\) acting also on real quaternions by conjugation. For a site field set
\[
       (D_V h)_i=h_x-O_i h_y .
\]
Use \(D_V^*\) with the output restricted to interior vertices. It is adjoint to the gradient on fields vanishing at the two ends. Put
\[
      \mathscr L_V=\ker D_V^*
                \quad\text{on imaginary quaternion free link fields}.
\]
For a real scalar \(\phi\) on **all** slab vertices, with no boundary restriction, let
\[
    N(\phi)=\sum_{i=(x,y)\in\mathcal I}|\phi_x-\phi_y|^2
                         +b^{-2}\sum_x|\phi_x|^2 .
\]
Define a convex set \(\Omega_\epsilon\subset\mathscr L_V\) by
\[
        \sum_{i=(x,y)\in\mathcal I}|u_i|^2(\phi_x^2+\phi_y^2)
                          \le\epsilon^2 N(\phi)
                         \qquad\text{for every real }\phi .          \tag{1}
\]
This is a compact convex neighborhood of zero in the slice. Testing single vertices gives \(\|u\|_\infty\le C\epsilon\). With \(q(u)=\sqrt{1-|u|^2}+u\) for an imaginary quaternion \(u\), consider
\[
                 \Phi(k,u)_i=k_x q(u_i)V_i k_y^{-1} .                \tag{2}
\]

There exist sufficiently small absolute constants \(\epsilon>0,\ c_*>0\) with the following properties.

* **Chart.** For \(m\ge4b\), (2) is injective on the indicated gauges times \(\Omega_\epsilon\), with nonsingular derivative. Its Haar density relative to gauge Haar and counting-metric Lebesgue volume in the slice is a positive constant at fixed background times \(J_V(u)\). The derivative estimate below is uniform, while the constant in the density can depend on \(V\). We have
\[
                        |\nabla^2\log J_V(u)[\alpha,\alpha]|
                                      \le C\|\alpha\|^2 .             \tag{3}
\]
Every field that some interior gauge takes within chord \(2\eta\) of \(V_i\) on every free link is covered with \(u\in\Omega_{\epsilon/2}\) if \(b\eta\le c_*\). The constants are uniform even for a very irregular background.

* **Curvature.** Suppose also \(m\ge100 L b\) for a sufficiently large fixed integer \(L\), and \(b\eta\le c_*\). Use the repeated bottom layer with identity time links as the background except at specified exceptions. Section 4 describes the exact allowed exceptions, the test on the fixed caps and the linear maps \(\alpha\mapsto\alpha_{\mathcal F},\mathcal M\alpha\). The second has norm at most one and at most \(C V_{\rm sp}/b^3\) rows. In the chart set \(S_V(u)=S(\Phi(1,u))\). Then throughout \(\Omega_\epsilon\), for all \(\alpha\in\mathscr L_V\),
\[
       \boxed{\displaystyle
        \nabla^2 S_V(u)[\alpha,\alpha]
             \ge c b^{-2}\|\alpha\|^2
                        -C\|\alpha_{\mathcal F}\|^2
                        -C b^{-2}\|\mathcal M\alpha\|^2 .}           \tag{4}
\]
In particular a sufficiently large quadratic observation penalty on the two displayed maps restores curvature of order \(t/b^2\) for \(t S_V-\log J_V\) when \(t\ge A b^2\) for sufficiently large \(A\).

## Labels

**conjectured**. Deterministic paper argument for independent review. This note contains the chart and curvature input to YM-R335. It does not estimate the probabilities of choosing backgrounds, the number of exceptions, or any partition function. No measurement or formal replay.

## Evidence

### 1. Scalar estimates and the differential of the chart

Use the ordinary scalar difference \(d\) on free links. For site functions with Dirichlet values zero at the caps the inverse of \(d^*d\) has nonnegative Green columns \(g=g_z\), extended by zero on both caps. Uniformly in the interior source \(z\),
\[
               g_z(z)\le C,\qquad
               \sum_x g_z(x)\le C b^2,\qquad
               \sum_i |(d g_z)_i|\le C b .                          \tag{5}
\]
Here are details. The scalar heat with generator \(-d^*d\) is the product of three independent circle walks and the time-coordinate walk killed at 0 and \(H\), all with jump rate one in each direction. The mean killing time from \(j\) is \(j(H-j)/2\), by the one-dimensional second difference equation. Markov's inequality at \(H^2\) and the Markov property at successive such intervals give a survival bound \(C e^{-c s/H^2}\) at heat time \(s\).

On a circle of length \(N\) the heat row has maximum at most \(C((1+s)^{-1/2}+1/N)\) by summing the Fourier multipliers \(e^{-4s\sin^2(\pi k/N)}\) on centered frequencies and using probability for \(s\le1\). Its first difference has first norm at most \(\min(2,s^{-1/2})\), since the walk is a difference of two independent Poisson counts of mean \(s\) modulo the period. Shifting one count by one costs first norm \(\mathbb E|1-K/s|\le s^{-1/2}\) for \(K\) of that Poisson law. The time kernel on the interval is the difference of the two circle kernels on period \(2H\) from the source and its negative, restricted to the interval. This follows from the boundary values and the heat equation. The corresponding two estimates hold with a fixed factor, including the first differences against zero at the caps. The full row thus has first-difference first norm at most \(C s^{-1/2}\). Its maximum for \(s\le H^2\) is at most \(C(1+s)^{-2}\), since all circle lengths are at least \(H\). At later times its maximum is bounded by \(C H^{-4}\) by the semigroup property. Splitting the heat at \(s/2\) inserts the additional survival factor \(C e^{-cs/H^2}\) in both estimates, with changed constants. Integration proves (5).

For any quaternion site field, allowing both real and imaginary components, \(\xi\) vanishing at both caps,
\[
             \|\xi\|_\infty\le C\|D_V\xi\|,\qquad
             \|\xi\|\le C b\|D_V\xi\| .                             \tag{6}
\]
Indeed \(|(d|\xi|)_i|\le|(D_V\xi)_i|\) on every edge. For scalar functions the first estimate follows by pairing the difference with \(d g_z\), whose squared norm equals \(g_z(z)\). The second follows by summing differences in the time direction and applying Cauchy. In particular \(D_V\) is injective on the interior gauge tangents.

Use the norm \(\|D_V\xi\|\) for gauge tangents and \(\|\alpha\|\) for slice tangents. Stripping the endpoint gauges and right trivializing the output, the differential in (2) with \(\dot k_x=k_x\xi_x\) is
\[
   M_u(\xi,\alpha)_i=
       \xi_x-\operatorname{Ad}_{q(u_i)}O_i\xi_y
                    +q'(u_i)[\alpha_i]\,q(u_i)^{-1}.
\]
At zero this is the isometry \(D_V\xi+\alpha\) onto the whole free link tangent space by orthogonal decomposition. The deviation at \(u\) on a given link is bounded by \(C |u_i|(|\xi_y|+|\alpha_i|)\). Apply (1) with \(\phi=|\xi|\), then (6), and use \(\|u\|_\infty\le C\epsilon\). This gives operator deviation at most \(C\epsilon\), so \(M_u^{-1}\) is uniformly bounded for small \(\epsilon\).

Take \(J_V(u)=|\det M_u|\) in these metrics. The metric change on the gauges has constant volume factor \(\det(D_V^*D_V)^{1/2}\) at fixed background in addition to the Haar normalizations. Stripping the endpoint gauges and right trivializing the output are isometries, so this is the change of variables claimed in the Result up to a constant. Along a slice direction \(\alpha\), each scalar output row on link \(i\) of \(M'_u\) has norm at most \(C|\alpha_i|\), and each row of \(M''_u\) at most \(C|\alpha_i|^2\). This follows by (6) for evaluations of the gauge input and the bounded derivatives of \(q\) on the small ball. In the second log determinant derivative the trace of \(M''_u M_u^{-1}\) is bounded by the sum of its row bounds. The trace of \((M'_u M_u^{-1})^2\) is bounded absolutely by \(\|M'_u M_u^{-1}\|_{\rm HS}^2\). This proves (3). The argument holds on a neighborhood of the closed set by taking \(\epsilon\) with a fixed margin.

### 2. Injectivity on the convex support

If two displayed parameter pairs in (2) have the same output, then some gauge \(h=1\) at both caps satisfies
\[
                 h_x q(u_i)=q(u'_i) O_i h_y .
\]
Put \(z=h-1\). Without assuming that \(h\) is close to one, the exact identity is
\[
 \begin{aligned}
  D_V z&=u'-u+E,\\
  E_i&=\sqrt{1-|u'_i|^2}-\sqrt{1-|u_i|^2}
             +(q(u'_i)-1)O_i z_y-z_x(q(u_i)-1).
 \end{aligned}
\]
It follows that
\[
          |E_i|\le C\epsilon |u'_i-u_i|
                  +C|u'_i||z_y|+C|u_i||z_x| .
\]
For the first term use that the derivative of the real part of \(q\) is \(O(\epsilon)\) on the joint ball. By (1) and (6), now applied to the quaternion field \(z\),
\[
              \|E\|\le C\epsilon(\|u'-u\|+\|D_V z\|).
\]
The fields \(u'-u\) and \(D_V z\) are orthogonal by the slice condition on the imaginary part and by the reality of the remaining component of \(D_V z\). Thus
\(\|E\|^2=\|u'-u\|^2+\|D_V z\|^2\).
Both terms vanish for small \(\epsilon\), and \(h=1\) by (6). This proves injectivity, including the gauge coordinate.

### 3. Coverage from a linkwise approximation

Suppose initially \(|A_i-V_i|\le2\eta\) on all free links for the field to be represented. A preliminary interior gauge effecting such an approximation can be undone at the end. Join \(V_i\) to \(A_i\) by the short great-circle paths so the same chord bound holds throughout. At the starting point (2) has \(u=0,\ k=1\). We prove estimates on any continued inverse while it stays on the stated chart and \(h=k^{-1}\) remains close to one. Use \(A_i\) also for the current link along the path.

Write \(a_i=A_i V_i^{-1}\), and define on real quaternion site fields
\[
        (T f)_i=f_x(a_i-1),\qquad
        E_i=((D_V+T)h)_i=h_x a_i-O_i h_y .
\]
Then \(|E_i|=|q(u_i)-1|\), since \(q(u_i)=h_x a_i (O_i h_y)^{-1}\). In particular \(|u_i|\le |E_i|\). The equation \(D_V^*u=0\) is stationarity of
\[
                 \frac12\sum_i |E_i|^2
              =\sum_i(1-\operatorname{Re}(h_x a_i(O_i h_y)^{-1}))
\]
under variations of the unit \(h_x\)'s at interior sites. Indeed a left variation by imaginary \(\xi_x\) gives first variation \(\langle u,D_V\xi\rangle\). Therefore the ambient derivative is normal to each unit sphere, giving
\[
       (D_V+T)^* E=\lambda h,\qquad
       \lambda_x=\tfrac12\sum_{i\ni x}|E_i|^2                         \tag{7}
\]
at interior vertices. For the multiplier take the inner product with \(h_x\). At either endpoint of a link this gives one minus the dot product of the two unit vectors in its difference. With \(z=h-1\), and \(D_V1=0\), the weak equation for any site field \(\psi\) vanishing at the caps is
\[
       \langle D_V z,D_V\psi\rangle
         =\langle\lambda h,\psi\rangle
            -\langle T h,D_V\psi\rangle-\langle E,T\psi\rangle .      \tag{8}
\]

#### 3.1. A scalar Green test

Set \(\delta=\|z\|_\infty\) and assume for now \(\delta\le\delta_0\) with \(\delta_0\) a small fixed number. For nonzero \(\delta\), take \(g\) of (5) based at a vertex achieving the maximum, put \(\psi=g z\), and use \(\bar g_i=(g_x+g_y)/2\). We have the exact identity
\[
        \langle D_V z,D_V(g z)\rangle
           =\sum_i\bar g_i |(D_V z)_i|^2+\tfrac12\delta^2 .
\]
The remaining term in the linkwise expansion is
\((g_x-g_y)(|z_x|^2-|z_y|^2)/2\) and \(g\) solves the scalar Dirichlet equation. Write \(B_0=\sum_i\bar g_i |(D_V z)_i|^2\). Since \(\langle h_x,z_x\rangle=|z_x|^2/2\), the first term on the right of (8) is at most
\[
              \tfrac12\delta^2\sum_i \bar g_i |E_i|^2
                             \le C\delta^2(B_0+b^2\eta^2).
\]
Here \(E=D_V z+T h,\ |(T h)_i|\le2\eta\). The other two terms in absolute sum are bounded by
\[
 C\eta\sum_i \bar g_i\big(|(D_V z)_i|+\delta |E_i|\big)
                     +C\eta\delta\sum_i |(d g)_i|
              \le B_0/4+C b^2\eta^2+C b\eta\delta
\]
by (5), bounded incidence, the product difference identity for \(g z\), and Young's inequality. Thus absorption for small \(\delta_0\) gives
\[
                              \delta\le C b\eta .                    \tag{9}
\]
It also holds if \(\delta=0\). In this case \(|u_i|\le|E_i|\le2\eta\) directly, so (10) below follows as well. No derivative bounds for a covariant Green kernel are required.

#### 3.2. Arbitrary scalar-square tests and continuation

Use \(\psi=\phi^2 z\) in (8), with **arbitrary** real \(\phi\) including its boundary values. This test is admissible because \(z\) vanishes on both caps. For \(B_\phi=\sum_i\overline{\phi^2}_i |(D_V z)_i|^2\), the left side is bounded below by
\[
                         \tfrac34 B_\phi-C\delta^2\|d\phi\|^2 .
\]
Indeed the product-difference error has size at most \(C\delta\sum_i\sqrt{\overline{\phi^2}_i}|d\phi_i|| (D_V z)_i|\). The multiplier term is at most \(C\delta^2(B_\phi+\eta^2\|\phi\|^2)\), with possible endpoint contributions only enlarging this upper bound. As in Section 3.1 the remaining terms have absolute sum at most
\[
       B_\phi/4+C\eta^2\|\phi\|^2+C\delta^2\|d\phi\|^2 ,
\]
using \(|d(\phi^2)_i|\le 2\sqrt{\overline{\phi^2}_i}|d\phi_i|\). It follows by (9) that
\[
    \sum_i |u_i|^2(\phi_x^2+\phi_y^2)
        \le C(B_\phi+\eta^2\|\phi\|^2)
        \le C(b\eta)^2 N(\phi) .                                    \tag{10}
\]
The values of \(\phi\) at the caps cost nothing beyond \(N(\phi)\). This will matter for time-link variations.

Choose \(c_*\) so that whenever \(b\eta\le c_*\), the right side of (9) is below \(\delta_0/2\) and the last coefficient in (10) below \(\epsilon^2/4\). Consider the maximal continuation of the local inverse from the initial field under the two restrictions. At each point the inverse is locally smooth by Section 1. Since \(N\) is positive definite, the strict form margin in (10) is an interior condition on this finite-dimensional slice. The bounds just proved prevent it reaching either the boundary of (1) or the chosen gauge cutoff. At a limiting path parameter compactness on the fixed finite lattice gives a convergent subsequence of inverse parameters, whose limit lies strictly inside both restrictions. The local inverse and Section 2 then continue the same branch. This proves the claimed coverage all the way to the target field.

### 4. The precise background, exceptions and spatial patches for (4)

Write \(s\) for a spatial vertex. Denote the fixed bottom and top spatial fields by \(U^-,U^{\rm top}\). Let \(W_i\) repeat \(U^-\) on every spatial layer with identity on time links. The following are the only hypotheses on the background for the curvature assertion.

* On every free link outside a specified set of exceptional free links, \(V_i=W_i\).
* On every fixed top edge outside a specified set of exceptional top edges, \(|U^{\rm top}_e-U^-_e|\le\eta\).
* The bottom spatial field is tested on the patches below. A failed patch can be entirely exceptional.

There is no count restriction on either type of exception. Define \(\mathcal F\) to include all exceptional free links and every free participant of any elementary face containing an exceptional free or top link. Additional links from failed patches will be specified below. All coordinates of a listed free link are included in the restriction \(\alpha_{\mathcal F}\). This restriction is a linear map from the slice to the indicated ambient coordinates.

Use a coarse grid of spatial intervals of integer lengths between \(L b\) and \(2 L b\) on each circle, and an independent fine grid with lengths between \(b\) and \(2b\). Such partitions follow by dividing a length by the lower endpoint and distributing the remainder. Let \(p\) index the coarse grid vertices, \(\lambda_p\) be the product linear hat functions, and
\[
               \chi_p(s)=\frac{\lambda_p(s)}
                                  {(\sum_{p'}\lambda_{p'}(s)^2)^{1/2}} .
\]
Then \(\sum_p\chi_p(s)^2=1\), at most eight functions are positive at any point, and the neighbor changes have magnitude at most \(C/(L b)\). Indeed the \(\lambda_p\)'s sum to one, so their vector norm is bounded below by \(1/\sqrt8\). Use each weight at the spatial tail of a link, independent of time.

Take \(L\ge10\) and \(m\ge100 L b\). The closed support box for \(p\) between its two neighboring grid vertices on each coordinate, enlarged by four lattice spacings on each side, is the patch \(Q_p\). It has a consistent lift with all side lengths in edges at most \(4 L b+8\le5 L b\), contained within spatial maximum distance \(3 L b\) of \(p\). The patches have bounded overlap, with an absolute bound. A patch is good if a specified site frame \(\omega^p_s\) there obeys
\[
              |\omega^p_s U^-_{s,s'}(\omega^p_{s'})^{-1}-1|
                                      \le\eta                        \tag{11}
\]
on every internal edge. Any prescribed rule for its frame may be used. On a failed patch include in \(\mathcal F\) all free links with spatial tail in \(Q_p\). No recursive propagation of marks is required.

For a good patch put
\[
                  \alpha^p_i=\chi_p(s)\operatorname{Ad}_{\omega^p_s}
                                    \alpha_i
\]
at each free link with spatial tail \(s\), using zero where \(\chi_p=0\). Extend the spatial components by zero to both caps. For each fine block \(B\) of vertices (the product of half-open fine intervals) meeting the nonzero support of \(\chi_p\), retain three real components
\[
        (\mathcal M\alpha)_{p,B}
                    =(H|B|)^{-1/2}
                         \sum_{j=0}^{H-1}\sum_{s\in B}
                                    \alpha^p_{j,s,{\rm time}} .      \tag{12}
\]
There are rows only for good patches. This map is linear, has norm at most one by Cauchy, disjointness of the fine blocks for a given \(p\) and the partition of squares, and has at most \(C V_{\rm sp}/b^3\) rows since any fine block meets only a bounded number of coarse supports.

### 5. Difference estimates on the slab

For an ordinary imaginary link variation \(a\), with zero spatial variations on the caps, write \(\mathcal E(a)\) for the sum of squares of all first differences of all components. Spatial components occupy levels \(0,\ldots,H\), temporal components \(0,\ldots,H-1\), and a time difference is included when both values are present. Use ordinary signed curl \(d a\) on the faces and ordinary divergence \(d^* a\) at the interior sites. With the usual choice of signs for differences,
\[
                   \|d a\|^2+\|d^*a\|^2=\mathcal E(a).              \tag{13}
\]
Indeed the diagonal squares give all these differences. The mixed terms cancel by summation by parts in the two coordinate directions, using the zero tangential end values for the time direction. More explicitly, the time difference on a spatial component is the map from the \(H-1\) interior levels to the \(H\) crossings with zero endpoint padding. Its adjoint maps the \(H\) crossing values to their \(H-1\) consecutive signed differences. Both commute with the spatial differences and their adjoints. Thus the mixed curl product for a spatial and a time component is precisely canceled by the corresponding divergence product. This also explains the absence of an endpoint penalty on the temporal component.

Let \(E_*=\sum_{p\ {\rm good}}\mathcal E(\alpha^p)\). We have
\[
     \|\alpha\|^2\le C b^2 E_*+\|\mathcal M\alpha\|^2
                                          +\|\alpha_{\mathcal F}\|^2 .\tag{14}
\]
For each good patch, the spatial components obey the time Poincaré bound by summing from zero. For the time component use variance on each \(B\times\{0,\ldots,H-1\}\) with constant \(C b^2\), and retain its normalized mean (12). The variance bound on a product of intervals follows by the one-dimensional difference bound and tensorization. On an interval take the average of squared pair differences and bound each by Cauchy along its connecting segment. Summing in the patches gives (14), since the missing squares of the failed patches are bounded by the last term. All constants here are independent of \(L\).

For \(\alpha\in\mathscr L_V\), the localized divergence satisfies
\[
     \sum_{p\ {\rm good}}\|d^*\alpha^p\|^2
            \le C\big(\eta^2+(Lb)^{-2}\big)\|\alpha\|^2
                                      +C\|\alpha_{\mathcal F}\|^2 .  \tag{15}
\]
To see this, compare at each interior site the ordinary divergence with the rotation by the local frame and multiplication by \(\chi_p\) of \(D_V^*\alpha=0\). The outgoing terms agree. For an incoming link \(i=(x,y)\), comparing \(\chi_p(s_x)\operatorname{Ad}_{\omega^p_{s_x}}\) with \(\chi_p(s_y)\operatorname{Ad}_{\omega^p_{s_y}} O_i^{-1}\) costs the weight difference and at most \(C\eta\) times the latter weight, by (11) for spatial links and identity background for temporal links. At exceptional free links replace \(C\eta\) by 2. Both sites are in \(Q_p\) whenever either weight is nonzero. Bounded incidence and overlap give (15).

### 6. A local price Hessian estimate

Here is the estimate used on a good patch after rotating all levels by its fixed frame. Consider link fields
\[
                          q(v_i)q(w_i)
\]
with free \(v\) satisfying (1) as an ambient inequality, with \(v=0\) on the caps, and with fixed \(\max_i |w_i|\le C\eta\) including the caps. In this section no divergence condition on \(v\) or on the test variation \(a\) is used. Set
\[
                       E_b(a)=\mathcal E(a)+b^{-2}\|a\|^2 .
\]
Writing \(S_w(v)\) for the sum of prices in these variables, we claim
\[
       \left|\nabla^2 S_w(v)[a,a]-\|d a\|^2\right|
                          \le C(\epsilon+b\eta)E_b(a) .              \tag{16}
\]
The boundary terms in this assertion are part of the estimate.

For a face \(f\) put \(\rho_f=\sum_{i\in f}(|v_i|+|w_i|)\), \(a_f^*=\sum_{i\in f}|a_i|\). We first have
\[
                  \sum_f \rho_f^2(a_f^*)^2
                             \le C(\epsilon+b\eta)^2 E_b(a).        \tag{17}
\]
For the \(w\)'s this is bounded incidence. To handle \(v\), use as scalar tests in (1) the lengths of the component fields \(a_\mu\) at the base sites. For the time component extend the last value at \(j=H-1\) to \(j=H\) by copying it. Then each scalar test satisfies \(N(\phi)\le C E_b(a)\). For terms where an \(a\)-component is at another vertex of the same face, move its base to an endpoint of the \(v_i\) link by at most two differences. The extra squares of these differences cost \(C\epsilon^2\mathcal E(a)\) by \(\|v\|_\infty\le C\epsilon\) and bounded overlap. This reasoning also works for a fixed enlargement by a bounded number of adjacent faces, with a fixed factor. Copied and zero spatial end data make the same bounds valid for shifts at the ends.

Write \(F_f\) for the face product minus one in real quaternion coordinates and choose the curl orientation to match its first variation. Taylor expansion at \(v=w=0\) gives
\[
 \begin{aligned}
       F_f&=(d(v+w))_f+O(\rho_f^2),\\
       F_f'[a]&=(d a)_f+O(\rho_f a_f^*),\\
       F_f''[a,a]&=\mathcal B_f(a,a)+O(\rho_f(a_f^*)^2).
 \end{aligned}
\]
Here \(\mathcal B_f\) is the fixed quadratic second variation at zero, the same translated bilinear expression for each face of a given orientation. All errors are uniform by smoothness on the small chart. In the Hessian of \(\frac12\sum_f|F_f|^2\), (17) and Cauchy control the difference from the leading squares up to the term
\[
                    \sum_f\langle (d(v+w))_f,\mathcal B_f(a,a)\rangle.
                                                                         \tag{18}
\]
Indeed the squared first derivatives cost at most \(C\sum_f (|(d a)_f|\rho_f a_f^*+\rho_f^2(a_f^*)^2)\) in error, and the remaining second derivative errors at most \(C\sum_f\rho_f^2(a_f^*)^2\).

Sum (18) by parts in the difference direction of each curl term. In the interior, differences of \(\mathcal B_f\) are sums of products of a local \(a\) and a local first difference of \(a\) by the product difference rule. Ordinary translations between the adjacent faces preserve the quadratic coefficients. Therefore (17), with the stated bounded enlargement, and Cauchy bound all these terms by \(C(\epsilon+b\eta)E_b(a)\). There is no spatial boundary. The end terms in time have \(v=0\) on the fixed spatial edges and coefficient from \(w\) of size at most \(C\eta\). They are bounded by \(C\eta\) times the sum of squares of the incident components on the first and last temporal faces. For any sequence on \(H\) or \(H+1\) consecutive levels, at any specified one of those levels,
\[
        |a_j|^2\le C b^{-1}\sum_k |a_k|^2
                                  +C b\sum_k |a_{k+1}-a_k|^2
\]
by comparing with every other level and averaging. Hence the end terms cost \(C b\eta E_b(a)\). This proves (16).

### 7. Localize only the quadratic forms

Let \(H_V\) denote the ambient Hessian of \(S_V(u)\) in the free coordinates at a point of \(\Omega_\epsilon\). The local price formulas define it on a neighborhood in the ambient space, before restriction to the slice. Entries are uniformly bounded even at exceptional links because each \(V_i\) is a unit quaternion and all \(u_i\) are in a fixed small ball. Each row couples only a bounded number of links, on common faces. The partition of squares gives
\[
      \left|\sum_p H_V[\chi_p\alpha,\chi_p\alpha]-H_V[\alpha,\alpha]\right|
                              \le C(Lb)^{-2}\|\alpha\|^2.             \tag{19}
\]
Indeed on each incident pair \(i,i'\) the difference multiplier is
\(-\frac12\sum_p(\chi_p(s_i)-\chi_p(s_{i'}))^2\), of order \((Lb)^{-2}\). Failed patches have total absolute contribution at most \(C\|\alpha_{\mathcal F}\|^2\).

For each good patch rotate the whole field by its frame at all levels, extending the frame arbitrarily outside \(Q_p\). The face prices are invariant under this operation, the test field becomes \(\alpha^p\) and \(u\) is rotated by the adjoint at each link tail, retaining (1). On the faces meeting the test support, the rotated background is within \(C\eta\) of identity except for exceptional free and top edges by (11). On a nonexceptional top edge the bound is \(2\eta\) by comparison with the bottom edge in the same frame. Replace the rotated background at these exceptions by identity for the purpose of the quadratic estimate. All free variations in an affected face are in \(\mathcal F\). The difference costs at most \(C\|(\alpha^p)_{\mathcal F}\|^2\) by the bounded local Hessian. Outside the faces meeting the support set the rotated background to identity wherever necessary, since those faces contribute zero to the directional Hessian. The remaining background has the form \(q(w_i)\) with \(|w_i|\le C\eta\), including the caps. Thus (16) applies to the resulting expression with \(a=\alpha^p\). This replacement changes no integration law. In particular we have made no assumption that localized variations lie on the original divergence-free slice.

Using (13), (15), (16) and (19), and summing over the good patches, yields
\[
 \begin{aligned}
       H_V[\alpha,\alpha]\ \ge\
          &(1-C(\epsilon+b\eta))E_* - C\|\alpha_{\mathcal F}\|^2\\
          &-C b^{-2}(\epsilon+b\eta+b^2\eta^2+L^{-2})\|\alpha\|^2 .
 \end{aligned}                                                       \tag{20}
\]
The constants before these small quantities are independent of \(L\). Indeed only a bounded overlap, the inverse length in the weight differences and the fine-grid variance constant have entered. Use (14) to bound \(E_*\) from below. Taking \(L\) sufficiently large and then \(\epsilon,c_*\) sufficiently small, consistent also with Sections 1–3, proves (4).

For clarity, on this slice consider any fixed outputs \(y_1,y_2\) and any fixed sufficiently large \(K_0\). By (3)–(4) the potential
\[
       t S_V(u)-\log J_V(u)
        +\tfrac12 K_0 t\|u_{\mathcal F}-y_1\|^2
        +\tfrac12 K_0 t b^{-2}\|\mathcal M u-y_2\|^2
\]
has Hessian at least \(c' t b^{-2} I\) on the full convex set for \(t\ge A b^2\). This includes the case of many failed patches. The dimension of \(u_{\mathcal F}\) can then be large, a cost that must be controlled separately in any information bound.

## Not done / not checked

GAP: Independent review is required. The coverage claim is conditional on having a representative close in chord on every free link, including the exceptional ones for which the background itself is allowed to vary. The slope condition (11) is only on good spatial patches. No probabilistic record, uniform global Wilson log-Sobolev estimate, continuum construction or mass gap follows from this deterministic calculation.

## Resume here

Check the use of both caps in (5)–(10), especially the availability of scalar tests in (1) with nonzero boundary values. Then challenge the time-component end terms in (16), the distinction between localization and projection in (19), and the treatment of arbitrary exceptional links in (20).
