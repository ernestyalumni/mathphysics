# YM-R389 | The short-time capacity and its neighboring-slice information

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson law \(\mu\) at coupling \(t\ge1\), unit quaternions, product probability Haar and elementary price \(1-\operatorname{Re}U_p\). Use even time period \(m\ge4\), spatial periods \(2m\), \(V=(2m)^3\) spatial sites, \(X=X_0\) the central spatial field and \(X_h\) the spatial field \(h\) steps later on the ring. For the ensembles of YM-R300 (4), finite labels with positive priors and smooth positive gauge-invariant likelihoods \(f_a\) with \(\int f_a\,d\mu=1,\ \sum_a\pi_a f_a=1\), use nats and the unit round link metrics. Write
\[
      \bar E=\sum_a\pi_a\int|d\sqrt{f_a}|^2d\mu,\qquad
      \Gamma(\theta)=\sup\{I(A:X)-\theta\bar E\}.
\]

For every fixed integer \(1\le h\le m/2\), we propose
\[
 \boxed{\displaystyle
       \Gamma(\theta)=I(X:X_h)+3V\log(1/(t\theta))+O_h(V),
                          \qquad 0<\theta\le1/t .}                  \tag{1}
\]
The error is uniform down to arbitrarily small positive \(\theta\). The \(3V\) is half the number \(9V-3V\) of real spatial link degrees of freedom after the site gauge action. The common rotation left after tree fixing is included in this count. The proof of (1) is independent of a pressure or chart asymptotic.

We also obtain finite transfer bounds. Write \(g(u)=\log Z_u\) for the log ordinary Wilson integral with these same spatial periods and time period \(u\), \(\lambda\) for the norm of its positive transfer, \(z(u)=g(u)-u\log\lambda\) and \(K(h)=2g(h)-g(2h)\). Then
\[
 \boxed{\begin{aligned}
   z(m)&\le I(X:X_h)\le g(h)+g(m-h)-g(m)\le K(h),\\
   I(X:X_{-h},X_h)&\le 2z(h)-z(m).
 \end{aligned}}                                                     \tag{2}
\]
Here the notation \(I(X:X_{-h},X_h)\) uses the two caps jointly. These estimates hold also at \(h=m/2\) with one distinct cap. For \(h=1\) the ordinary one-crossing integral uses its actual temporal identification.

For a sufficiently large fixed integer \(b_*\), at sufficiently large \(t\) and \(m\ge2b_*\), the short-box inputs of Section 6 give
\[
 \boxed{\displaystyle
        \Gamma(\theta)=T_0+3V\log(1/(t\theta))+O(V),\qquad
        T_0=\tfrac32\log t+\log\log t,\qquad 0<\theta\le1/t .}       \tag{3}
\]
The additive accuracy distinguishes the \(T_0\) term when \(V=o(\log t)\). The input for (3) only needs comparable tori of sides \(O(\sqrt{\log t})\). No transverse pressure expansion for \(b\asymp\sqrt t\) is required for (3).

Finally, under the longer-scale inputs of YM-R382 as well, for \(m\ge200L_0 b_*\) and large \(t\) we propose
\[
 \boxed{\displaystyle
       0\le\Gamma(\theta)\le C\left(\log t+
                     V[t\min\{\theta,1\}]^{-3/2}\right),
                                  \qquad\theta\ge1/t.}              \tag{4}
\]
This extends its lower cutoff on \(\theta\). The estimate in (4) saturates at order-one duration.

## Labels

**conjectured**. Paper argument for independent review. The finite comparisons use a single shifted Wilson crossing and positive transfer as in YM-R330 and YM-R370. Sections 1–5 prove (1)–(2) without a long-box hypothesis. Section 6 uses the deterministic angular and chart estimates of YM-R326 and YM-R351, the coverage of YM-R355, and the arguments of YM-R365 and YM-R370 on short tori. The extension to (4) also uses the slab, prediction and stationary comparison hypotheses of YM-R382. No measurement or formal replay.

## Evidence

### 1. Transfer estimates and the cost of aligning two close slices

Let \(\sigma\) be product probability Haar on the \(3V\) spatial links, \(\mathcal G=SU(2)^V\) with probability Haar acting by
\((gX)_{xy}=g_xX_{xy}g_y^{-1}\). Write \(T\) for the ordinary transfer on \(L^2(\sigma)\). With \(M\) the spatial magnetic price and \(\|\cdot\|\) the ambient Euclidean norm on all quaternion coordinates, put
\[
         K_0(X,Y)=
          e^{-t(M(X)+M(Y))/2-t\|X-Y\|^2/2},\qquad T=K_0 P ,
\]
where \(P\) averages the site action. The kernel \(K_0\) commutes with \(P\), is positive and is trace class by the Gaussian Fourier factorization \(K_0=F^*F\) of YM-R330 Section 2. Thus \(T\) is positive trace class, has strictly positive continuous kernel, and \(Z_u={\rm Tr}\,T^u\). The trace formula at \(u=1\) follows as well by the Hilbert–Schmidt factors \(F^*,FP\).

Write \(q_j(x)=T^j(x,x)\), so \(\int q_j\,d\sigma=Z_j\). The joint density of \(X,X_h\) is \(T^h(x,y)T^{m-h}(y,x)/Z_m\), with both marginals \(q_m/Z_m\). The affinity of this joint density with the product of its marginals is bounded by
\[
  \frac{\langle\sqrt{q_m},T^h\sqrt{q_m}\rangle^{1/2}
        \langle\sqrt{q_m},T^{m-h}\sqrt{q_m}\rangle^{1/2}}
       {Z_m^{3/2}}
                                         \le \lambda^{m/2} Z_m^{-1/2}.
\]
Use Cauchy on the two kernels under the integral. Relative entropy is at least minus twice log affinity by Jensen, proving the first lower bound of (2). For the upper bound use
\(T^j(x,y)\le\sqrt{q_j(x)q_j(y)}\) by positivity and continuity, including \(j=1\). Taking the expected log density ratio and using
\[
              \mathbb E\log(q_j(X)/q_m(X))\le\log(Z_j/Z_m)
\]
for \(j=h,m-h\) gives \(g(h)+g(m-h)-g(m)\). Convexity of \(g\) on integer powers by spectral Cauchy yields the upper bound \(K(h)\) since \(m-h\ge h\).

For two distinct caps \(Y=X_{-h},W=X_h\), the density ratio of \((X,Y,W)\) to its \(X\) and joint \((Y,W)\) marginals is
\[
              \frac{Z_m T^h(Y,X)T^h(X,W)}
                                 {q_m(X)T^{2h}(Y,W)} .
\]
The common remaining arc has canceled. Bound each numerator kernel by its diagonal Cauchy estimate. The log of the product
\[
                \frac{q_h(X)}{q_m(X)}
                      \sqrt{\frac{q_h(Y)q_h(W)}{q_m(Y)q_m(W)}}
\]
has expectation at most \(2\log(Z_h/Z_m)\). The remaining variable factor has expectation
\[
          \mathbb E\frac{\sqrt{q_m(Y)q_m(W)}}{T^{2h}(Y,W)}
              =\frac{\langle\sqrt{q_m},T^{m-2h}\sqrt{q_m}\rangle}{Z_m}
              \le\lambda^{m-2h}.
\]
Thus Jensen gives \(2z(h)-z(m)\) for the joint information. At \(m=2h\) the two variables coincide and this same bound is \(K(h)\). This proves (2). Since \(z\) decreases, the second bound is at most \(2K(h)\).

For use in (1), the actual product \(G\in\mathcal G\) of the first \(h\) temporal gauge fields satisfies
\[
                           \mathbb E\|X-GX_h\|^2\le C h^2 V/t .     \tag{5}
\]
Here is a short proof of the required single-crossing estimate. Shift one transverse edge in the Gaussian kinetic difference on the first crossing by a deterministic \(v\in\mathbb R^4\), giving \(K_v=F^* B_v F\) with unitary Fourier multiplication \(B_v\). After trivializing the temporal links through the open arc as in YM-R330 Section 1, the shifted integral equals
\[
             {\rm Tr}(K_v K_0^{m-1}P)
                ={\rm Tr}(B_v F K_0^{m-1}P F^*).
\]
The operator after \(B_v\) is positive trace class of trace \(Z_m\). Thus the shifted integral is at most \(Z_m\). Expanding the square gives \(\mathbb E e^{s\cdot U}\le e^{|s|^2/(2t)}\) for the four-coordinate edge difference \(U\) on that crossing by \(v=s/t\). It follows by both signs and differentiation at zero that \(\mathbb E|U|^2\le4/t\). Sum over edges, then telescope the \(h\) crossings after transporting each to the starting layer. Norms of the summands are unchanged, so Cauchy gives (5). This bound is in the original stationary law, with no fixed temporal transport or exterior.

### 2. Entropy with gauge orbit volume retained

For a density \(p\) relative to \(\sigma\), use
\[
           D(p)=\int p\log p\,d\sigma,\qquad
           E(p)=\int |\nabla\sqrt p|^2 d\sigma,\qquad
           w_a(x)=\int_{\mathcal G}e^{-a\|x-gx\|^2}\,dg .
\]
For inverse noise scale \(a\ge1\), set
\[
          B(a)=\tfrac{9V}2\log a+\mathbb E_\mu\log w_a(X),
                                                        \qquad a\ge1 .
\]
For every smooth strictly positive gauge-invariant \(p\) and \(a\ge1\) we claim
\[
           D(p)\le \tfrac{9V}2\log a+
                       \int p\log w_a\,d\sigma+C V+(2a)^{-1} E(p).
                                                                         \tag{6}
\]

Let \(P_s\) be the product heat semigroup of the unit round three-spheres with generator the nonpositive Laplacian. It is convolution with independent group increments. Thus \(E(P_s p)\le E(p)\) by convexity of squared gradient divided by density and invariance under translations. Entropy dissipation and Jensen give
\[
  D(p)\le D(P_s p)+4s E(p)
                       \le \int p\log(P_{2s}p)\,d\sigma+4s E(p).
\]
The second inequality uses self-adjointness and \(P_s\log(P_s p)\le\log(P_{2s}p)\).

The single-link kernel satisfies, for \(0<u\le1\),
\[
                  k_u(x,y)\le C u^{-3/2} e^{-c|x-y|^2/u}.
\]
For clarity the diagonal bound follows from the unit \(S^3\) harmonic count \(\sum_{l\ge0}(l+1)^2 e^{-u l(l+2)}\le C u^{-3/2}\), and positivity in operator order gives the same supremum. The harmonic count uses the restrictions of degree-\(l\) homogeneous harmonic polynomials, with dimension \(\binom{l+3}3-\binom{l+1}3\), eigenvalues from the radial Laplacian and completeness by polynomial density. For the off-diagonal factor the Laplacian of \(f(y)=e^{r e\cdot(y-x)}\) for \(|e|=1,r\ge0\) is at most \((r^2+3r)f(y)\), since a linear coordinate has gradient norm at most one and Laplacian minus three times the coordinate. Thus \(P_u f(x)\le e^{u(r^2+3r)}\). Apply the exponential tail bound in eight signed ambient directions with \(r\) proportional to distance divided by \(u\), using distance at most two, to bound the heat mass outside distance \(d\) by \(C e^{-c d^2/u}\) for \(0\le d\le2\). In the convolution at \(u/2,u/2\), every intermediate point has distance at least \(|x-y|/2\) from one end. Use its tail bound and the other kernel's supremum to get the displayed estimate.

Since \(p\) is invariant, average the product kernel for \(P_{2s}p(x)\) over \(gx\). For fixed \(x,y\) choose \(g_0\) minimizing \(\|g_0 x-y\|\). The triangle inequality gives \(\|gx-y\|\ge\|gx-g_0x\|/2\). Therefore for some absolute \(c'>0\),
\[
                  (P_{2s}p)(x)\le C^{3V}s^{-9V/2} w_{c'/s}(x)
                                      \qquad(0<s\le1/2).
\]
Take \(s=\eta/a\) with fixed \(0<\eta\le\min\{c',1/8\}\). Then \(w_{c'/s}(x)\le w_a(x)\) and \(4s\le1/(2a)\), proving (6).

For a lower comparison use the gauge-averaged noise kernel
\[
       Q_a(y\mid x)=j(a)^{-3V}
               \int_{\mathcal G} e^{-a\|y-gx\|^2/2}\,dg,\qquad
          j(a)=\int_{S^3}e^{-a|1-q|^2/2}\,dq\asymp a^{-3/2}.        \tag{7}
\]
The single-link estimate follows by integrating in geodesic distance using the \(\sin^2\) area factor and chord comparable with that distance. The same integration gives mean squared chord at most \(C/a\) for the normalized single-link noise. The kernel is symmetric in \(x,y\) by gauge inversion. By the squared triangle inequality for any \(g_0\in\mathcal G\),
\[
           \log Q_a(y\mid x)\ge \tfrac{9V}2\log a+\log w_a(x)
                                  - C V-a\|y-g_0x\|^2 .             \tag{8}
\]
In this inequality \(g_0\) may be chosen separately on each realization. Indeed compare \(gx\) with \(g_0x\) before doing the group integral.

### 3. Neighboring-slice entropy and a lower test ensemble

Write \(p_X\) for the actual density of the central spatial field with respect to \(\sigma\). For \(Y=X_h,\ h\ne0\bmod m\), the density \(p_{X\mid Y}\) is invariant under the entire site gauge group on the central layer because the latter acts trivially at \(Y\). Let \(p_a\) denote the density of \(X\) given label \(a\) in an arbitrary allowed ensemble, with \(\pi_a\) its prior. These densities are invariant as well. The average Fisher bounds needed are
\[
              \mathbb E_Y E(p_{X\mid Y})\le C t V,\qquad
              \sum_a\pi_a E(p_a)\le 2\bar E+ C t V .               \tag{9}
\]
For the first, write \(q\) for the full Wilson density relative to all-link Haar. Before marginalization the squared gradient integral in the central spatial variables is
\[
               \int|\nabla_X\sqrt q|^2
                  =\tfrac14\mathbb E_\mu\Delta_X(t S)\le C t V ,
\]
by integration by parts, with \(S\) the total face price. Each of the \(3V\) links meets a bounded number of smooth face terms with bounded second derivatives. Marginalization decreases the gradient integral by Cauchy, and division by the marginal of \(Y\) cancels on averaging \(Y\). For the second bound use the same argument on \(q f_a\), apply the squared product rule bound to \(\sqrt q\sqrt{f_a}\), and use \(\sum_a\pi_a f_a=1\). Here \(\bar E\) includes all links.

By (6) at scale \(t\) and (9) we have \(\mathbb E_Y D(p_{X\mid Y})\le B(t)+C V\). By comparison with \(Q_t(X\mid Y)\), nonnegativity of relative entropy, (8), symmetry and (5), the reverse bound is at least \(B(t)-C_h V\). Consequently
\[
                 D(p_X)=B(t)-I(X:X_h)+O_h(V).                     \tag{10}
\]
For \(a=1/\theta\ge t\), applying (6) at that scale to each label-conditioned density and (9) gives
\[
                 \Gamma(\theta)\le B(a)-D(p_X)+C V .                \tag{11}
\]
Indeed the coefficient of \(\bar E\) from (6) is at most \(1/a=\theta\), and \(tV/a\le V\).

Use now a random output \(Z\) given \(X\) with density \(Q_a(Z\mid X)\). It can be drawn as a uniform site change \(g_0X\) followed by independent single-link noise in (7). Equation (8) averaged with this very \(g_0\) gives
\(\mathbb E\log Q_a(Z\mid X)\ge B(a)-C V\). The marginal \(p_Z\) satisfies \(D(p_Z)\le D(p_X)\) because the symmetric channel preserves \(\sigma\). The continuous label therefore has \(I(X:Z)\ge B(a)-D(p_X)-C V\).

For clarity the energy cost for finite discretizations of this label is at most \(C a V\). Before site averaging, the log density derivative in a link at \(x\) has magnitude at most \(a\) times the chord to its observed link after the gauge change, by tangent projection. The mean squared chord is at most \(C/a\). Integrate over the output and sum over links to get the stated bound on the integral of the squared derivative of the square root. Mixing over gauges and grouping outputs into finite cells can only decrease that integral by Cauchy. In detail for each positive-volume cell take its likelihood to be its conditional probability divided by its actual marginal probability. These likelihoods are smooth, positive, gauge invariant on the full field and have the required pointwise mean. The prior cancels the constant division in the weighted energy. Finite partitions of decreasing maximum diameter recover the continuous information, since for fixed \(a,t,m\) the two densities in the ratio are positive continuous on compact sets and the log ratio is uniformly continuous. Taking the supremum over finite labels with \(\theta=1/a\) proves the reverse of (11) up to \(C V\). Thus
\[
        \Gamma(\theta)=I(X:X_h)+B(1/\theta)-B(t)+O_h(V).
                                                                         \tag{12}
\]

### 4. Orbit volume to logarithmic accuracy uniform in the scale

Fix a deterministic spanning tree of the spatial graph. Set its links to identity by the unique gauge change pinned at its root. This does not change \(w_a(x)\), by conjugating the integrated gauge. Let \(u_e\) be the imaginary part of a remaining transformed link. There are \(n=2V+1\) such links. Let \(d_1,d_2,d_3\) be the three singular values including possible zeros of the map
\[
                       H_x w=(w\times u_e)_{e\ {\rm off\ tree}},
                                             \qquad w\in\mathbb R^3 .
\]
Uniformly for \(a\ge1\) and every spatial field,
\[
            \log w_a(x)=-\tfrac32(V-1)\log a
                          -\tfrac12\sum_{j=1}^3\log(1+a d_j^2)
                          +O(V).                                    \tag{13}
\]
The error does not multiply \(\log a\).

To verify (13), use the tree-fixed representative and write
\(D(g)=\sum_{e=(v,w)}|g_v x_e-x_e g_w|^2\). For \(q=g_{\rm root}\), put \(D_0(q)=\sum_{e\ {\rm off\ tree}}|q x_e-x_e q|^2\). The constant-site integral satisfies
\[
                 \int e^{-aD_0(q)}\,dq
                         \asymp\prod_j(1+a d_j^2)^{-1/2}
                                                  \qquad(a\ge0).     \tag{14}
\]
Conjugation by Haar \(q\) is Haar rotation in three dimensions. Write it as angle-axis vector \(w\), \(|w|\le\pi\). Its Haar density is bounded above on this ball and below on a fixed neighborhood of zero, by the radial factor \(\sin^2(|w|/2)/|w|^2\) up to an absolute normalization. The chord of rotating a vector \(u_e\) is \(2|\sin(|w|/2)|\,|w\times u_e|/|w|\), comparable with \(|w\times u_e|\). Integrate over enclosing and enclosed cubes in singular coordinates to obtain (14), also at singular tuples.

For a lower bound on \(w_a\), restrict each nonroot \(g_v\) independently to a chord ball of radius \(a^{-1/2}\) about \(q\). Each ball has volume at least \(c a^{-3/2}\). On this product \(D(g)\le C D_0(q)+C V/a\). This gives the desired lower bound by (14). For the upper bound the tree part \(D_{\rm tr}\) is a sum of squared chord differences on tree edges. Hence
\[
             |g_v-q|^2\le V D_{\rm tr},\qquad D_0(q)\le C V^2 D(g)
\]
by tree paths and the triangle inequality on the remaining links. Use \(D(g)\ge D_{\rm tr}/2+c V^{-2}D_0(q)\). The tree factor integrates leaf by leaf to at most \((C a^{-3/2})^{V-1}\) at fixed \(q\). In (14) replacing \(a\) by \(c a/V^2\) costs at most \(C V^3\), since there are just three singular values. This is absorbed by \(e^{C V}\). Both bounds prove (13).

### 5. Almost singular orbits under the original law

We show that for \(d_{\min}=\min_j d_j\)
\[
                   \mathbb E_\mu\log(1+1/(t d_{\min}^2))\le C.     \tag{15}
\]
It suffices to use two fixed distinct off-tree links, with transformed imaginary parts \(u,v\). Conditional on every other link of the full field, the original value of either link has on \(S^3\) a density proportional to \(e^{\ell\cdot q}\) with \(|\ell|\le6t\), since each incident face uses the link once. The tree gauge only uses tree links. Thus the same form holds for the transformed link under this conditioning, by fixed orthogonal left and right multiplications. No independence of the two links is required.

For a unit three-sphere variable with this tilted density and any fixed two-dimensional coordinate plane in \(\mathbb R^4\) we have
\[
              \Pr\{|\operatorname{proj} q|\le r\}
                                   \le C(1+|\ell|)r^2
                                   \qquad(0<r\le1/4).               \tag{16}
\]
The Haar projection has constant density on the unit disk. Indeed \(q=(p,\sqrt{1-|p|^2}e^{{\rm i}\phi})\) has constant area factor in \(dp\,d\phi\) by the induced metric. Split \(\ell=(\ell_1,\ell_2)\) accordingly and let \(R=|\ell|\). At \(|p|\le1/4\), integration of the circular part of the tilted numerator costs at most
\[
         C\frac{\exp(\ell_1\cdot p+|\ell_2|\sqrt{1-|p|^2})}
                     {\sqrt{1+|\ell_2|}} .
\]
This follows by the quadratic lower bound on \(1-\cos\phi\) on \([-\pi,\pi]\). The total normalizer is at least \(c e^R(1+R)^{-3/2}\) by a ball at the maximum. If \(|\ell_2|\ge R/2\), Cauchy bounds the exponent by \(R\) and the resulting density by \(C(1+R)\). Otherwise the exponent is at most \(3R/4\), also sufficient. This proves (16).

For nonzero \(u,v\), the smaller singular value of the matrix with columns \(u,v\) is a lower bound on \(d_{\min}\), as one sees from the two summands of \(H_x^*H_x\). Its square is at least
\[
     \frac{|u\times v|^2}{|u|^2+|v|^2}
              \ge\tfrac12\min\{|u_{\perp v}|^2,|v_{\perp u}|^2\} .
\]
Both vectors are nonzero almost surely. For the first event of small perpendicular component condition on all links except the one yielding \(u\), then use (16) on the imaginary plane perpendicular to \(v\). Reverse the roles for the other event. Thus
\(\Pr\{\sqrt t\,d_{\min}\le z\}\le C z^2\) for \(0<z\le1\), enlarging the constant when the projected radius exceeds \(1/4\). Integrating the log tail proves (15).

Now for \(a\ge t\), the difference
\[
        \log(a/t)-\log\frac{1+a d_j^2}{1+t d_j^2}
\]
lies between zero and \(\log(1+1/(t d_{\min}^2))\) almost surely. Equations (13) and (15) imply
\[
             \mathbb E_\mu\log\frac{w_a(X)}{w_t(X)}
                            =-\tfrac{3V}{2}\log(a/t)+O(V).
\]
Together with the \(9V/2\) in \(B(a)\) this proves (1) from (12). The logarithmic coefficient is uniform even if \(a/t\) grows much faster than the spatial volume.

### 6. The short-box argument down to a fixed lower side

Set \(L=\log t\). For any fixed \(C_0\), take all \(b_*\le b\le C_0\sqrt L\) and \(b\le N_i\le2b\), with \(b_*\) a sufficiently large fixed integer. The claims here use the chart, angle and coverage inputs indicated in Labels. Write \(W=\prod_i N_i=O(L^2)\) and use the angle variable \(a\) again in the sense of YM-R365 Section 2. For its unweighted fifth-norm chart integral \(Y_N(a)\) and full Gaussian integral \(G_N(a)\) we have uniformly
\[
                         \log(Y_N(a)/G_N(a))=o(1).                  \tag{17}
\]
Here the constant action and constant Jacobian at \(a\) are removed in \(Y_N\). This estimate only compares the two transverse integrals.

Indeed on the ordinary mean-zero transverse linear slice the Hessians of the normalized negative log densities are at least \(ct\Delta_{\rm lat}\), for the Gaussian on the entire slice and for the actual fixed-angle law on its convex fifth-norm ball by YM-R351 (2). The bounded log Jacobian Hessian is absorbed since \(t/b^2\) is large. Both laws have zero mean in each entry by translation invariance. Their one-entry tails satisfy \(C e^{-ct u^2}\) at threshold \(u\), by the linear tilt variance bound or YM-R374 (16) with the bounded ordinary inverse diagonal. This argument for (16) only needs the stated Hessian and the convex set. Thus both **normalized** laws assign mass \(1-o(1)\) to the centered entrywise cube of radius \(C_2\sqrt{L/t}\) on the slice, by a union bound. That cube lies in the fifth-norm ball since \(b\sqrt{L/t}=o(1)\). On the cube the difference of the unnormalized log integrands in (17) is bounded in absolute value by
\[
                       C W L^{3/2}/\sqrt t+C W L/t=o(1).
\]
The first term uses bounded local third derivatives of the face price and the second uses YM-R351 (2) for \(\log J\). The linear terms on the slice vanish by translations and removal of constants. Comparing the integrals over this same cube and then dividing by the two near-one probabilities proves (17). This argument avoids assuming that the whole fifth-norm ball has uniformly small Taylor remainder.

For completeness the following checks extend the needed parts of the short-torus comparisons to these \(b\).

* YM-R326 (2), (10) require the angular tube and \(t\ge\log^2(2b)\) sufficiently large. YM-R351 imposes an absolute lower bound on \(b\). The coverage argument YM-R355 (1)–(3) at any fixed polynomial exponent uses its small-scale \(\nu=\sqrt{L/t}\) here, with \(b\nu=o(1)\). Thus it covers the sixteen signs with the required polynomial failure bound, including fixed \(b\).
* In YM-R365 the spatial periods are comparable to \(b\) and the distinguished transfer period is \(2b\), with mixed ratios as in YM-R370 Section 4.1. The angular comparison uses \(t^{-1/2}\) orbit resolution and the bounded angular oscillation from (17). The spatial kernel bounds use \(b\ge b_*\) only. The failure bound in YM-R365 (17) follows from \((b^{3/4}/\sqrt t)^p\le C_p t^{-p/8}\), and the error in (19)–(22) uses \(\sqrt{b/(V_{\rm slice}t)}=O(1/(b\sqrt t))\), \(V_{\rm slice}\asymp b^3\), and \(b\le\sqrt t\). None of these requires \(b^2\ge L\). This yields the same lower bound \(z_A(2b)\ge T_0-C\) for each triple \(A\in\{b,2b\}^3\) as YM-R370 (13).
* With (17), the log integrals in YM-R370 Section 4.2 have the same form there with the common extensive coefficient \(3\log(c_H(2\pi/t)^{3/2})\) and bounded error, where \(c_H=(2\pi^2)^{-1}\). The angular integral contributes its \(\log L\), and the ordinary reduced determinant ratio \(D_{(2b,A)}/D_{(b,A)}^2\asymp b^{-2}\) holds with absolute constants by the product formula there. Consequently \(K(b;A)=T_0+O(1)\) for those four shapes up to permutation. The finite argument YM-R370 Sections 2–3 then gives, at every \(n\ge b\),
\[
       K(b;n,t)\le T_0+C(n/b)^3,\qquad
             z_{(2n,2n,2n)}(b)\ge T_0-C(n/b)^3 .                    \tag{18}
\]
The second inequality uses \(g(b,2n,2n,2n)-q b(2n)^3\le z_{(2n,2n,2n)}(b)\) and YM-R370 (10), with the common slope \(q\) there. All statements in (18) refer to ordinary integrals.

For \(m\ge2b_*\) choose \(h=b_*\) in (1)–(2). The information upper bound \(T_0+C V\) uses (18) at \(b=b_*, n=m\). If \(m\le\sqrt L\) use (18) instead at \(b=n=m\) for \(z(m)\ge T_0-C\). For \(m>\sqrt L\), \(T_0\le C V\) and nonnegativity is enough for the lower bound \(T_0-C V\). Therefore \(I(X:X_{b_*})=T_0+O(V)\), proving (3).

### 7. Complete the scale choices for the slab bound

For (4) now also assume the larger-scale inputs of YM-R382. Its estimates (2)–(3) extend to
\[
              b_*\le b\le c_0\sqrt t,\qquad
                  m\ge100L_0 b,\qquad 2\le r\le b .                 \tag{19}
\]
Here is why the missing short interval is covered. At \(b<\sqrt L\), apply Section 6 at all needed scales, including \(4b\), with a sufficiently large fixed \(C_0\). In particular (17) gives the angular oscillation at the auxiliary \(8b\) periods of YM-R381. The all-period bound YM-R374 (6) follows at side \(4b\) by YM-R370 (10)–(11) at that scale, just established with bounded tolerance. The finite weighted extensions of YM-R374 Sections 1–4 only need those inputs, polynomial coverage and the single-slice estimates checked in Section 6. Its straight-run estimate in Section 5 uses \(4b\le\sqrt t\) and the uniform inverse bounds. In YM-R381 the sum of normalizer losses is controlled by \(C\log(2b)(bL/t+L/t)=o(1)\) on the small-angle part \(z\le256L\). All its remaining derivative, path and counting estimates use \(b\ge b_*\) and \(b\le c_0\sqrt t\). In this range the slab records and restrictions of YM-R356 and YM-R382 use \(b\nu=o(1)\) and \(b^{2/3}\sqrt{L/t}=o(1)\), also for fixed \(b\). Thus their posterior calculation is unchanged. For the cap term use (18) at \(b\) with (2) and \(z(b)\le K(b)\), which give the required \(C(\log t+V/b^3)\) bound. This proves (19) as an extension of the allowed scales under the indicated hypotheses.

Let \(C_1\) be a common energy constant in YM-R382 (2) on (19), increased to at least one. For \(m\ge200 L_0 b_*\) and \(\theta\ge4 C_1 b_*^2/t\), choose
\[
        r=b=\left\lfloor\min\{c_0\sqrt t,\sqrt{\theta t/C_1},
                                             m/(100L_0)\}\right\rfloor .
\]
The minimum is at least \(2b_*\) for sufficiently large \(t\), the floor is at least half that minimum, and \(C_1 b^2/t\le\theta\). In \(V/b^3\) the circumference term costs a bounded constant, since \(V/m^3=8\). This gives (4) in that range. For \(1/t\le\theta\le4C_1 b_*^2/t\) use monotonicity \(\Gamma(\theta)\le\Gamma(1/t)\) and (3), since the factor \([t\min\{\theta,1\}]^{-3/2}\) is bounded below by a positive constant there. A constant label supplies the lower bound zero. The two ranges include the common endpoint \(1/t\) of (3) and (4). No estimate at \(\theta=0\) is needed.

## Not done / not checked

GAP: The independent finite argument in (1)–(2) needs review, particularly the three missing global gauge directions and the use of posterior Fisher information before marginalization. The additional short-box chain for (3) and the larger-scale hypotheses for (4) also require independent checks. The \(O(V)\) resolution in (3) cannot show decay at fixed duration. The term \(T_0\) only has asymptotic content at this resolution when it exceeds the allowed error. No result here establishes a physical mass gap or a continuum construction.

## Resume here

Check the two-cap cancellation in (2) and the actual single-crossing comparison in (5). Check (6)–(12) using the same gauge kernel on all raw spatial links. Verify the singular-value lower tail for the two fixed off-tree links, then the order of the limits in (17)–(19). For application at longer duration, (2) keeps the normalized transfer trace at the full period in the upper bound on both caps.
