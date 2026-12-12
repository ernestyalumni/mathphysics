# YM-R335 | Conditional information on a longer Wilson slab

## Result

Use the ordinary fundamental \(SU(2)\) Wilson law \(\mu\) with probability Haar, coupling \(t\), even time period \(m\), spatial periods \(2m\), and \(V_{\rm sp}=(2m)^3\). Write \(X_j\) for the spatial field at time \(j\). A finite label \(A\) has positive priors \(\pi_a\) and smooth strictly positive site-gauge-invariant likelihoods \(f_a\) on the full field, normalized under \(\mu\) with \(\sum_a\pi_a f_a=1\) pointwise. Put
\[
    \bar E=\sum_a\pi_a\int |d\sqrt{f_a}|^2\,d\mu,\qquad
    \Gamma(\theta)=\sup\{I(A:X_0)-\theta\bar E\}
\]
for the original all-link unit round energy and the single-observation ensemble of YM-R300 (4). Use nats.

Take an integer \(b\ge2\) and absolute constants \(L,A_0\) sufficiently large, \(L\) fixed first as in YM-R336, with
\[
                  m\ge100 L b,\qquad t\ge A_0 b^3\log(2b).           \tag{1}
\]
Put \(\mathcal C=(X_{-b},X_b)\). The proposed estimates are
\[
 \boxed{\displaystyle I(A:X_0)\le I(X_0:\mathcal C)
              +C V_{\rm sp} b^{-3}\log t+C b^2t^{-1}\bar E ,}        \tag{2}
\]
\[
 \boxed{\displaystyle \Gamma(\theta)
              \le 2K(b;m,t)+ C V_{\rm sp} b^{-3}\log t
                  \qquad(\theta\ge C_0 b^2/t).}                     \tag{3}
\]
Here \(K(b;m,t)\) compares twice the log Wilson partition function at time length \(b\) with the log at \(2b\), both on the original spatial sides \(2m\) and at the same \(t\).

For any fixed \(0<a<1/3\), the separate periodic estimate of YM-R327 (2) at \(b=\lfloor t^a\rfloor\), if valid, gives for large \(t\) and the circumference condition of (1)
\[
           \Gamma(\theta)/V_{\rm sp}\le C_a t^{-3a}\log t
                           \quad (\theta\ge C_0 t^{2a-1}).           \tag{4}
\]
The slab construction itself also allows \(b=\lfloor c(t/\log t)^{1/3}\rfloor\) with small fixed \(c>0\). At that endpoint the second term of (3) per site is \(O((\log t)^2/t)\) for \(\theta\ge C_1 t^{-1/3}(\log t)^{-2/3}\). A matching estimate on the first term there requires its own periodic input. The fixed-exponent assertion of YM-R327 alone would not imply that endpoint.

## Labels

**conjectured**. Paper argument for independent review. The probabilistic input is the ordinary straight-rectangle tail of YM-R330 (1). The deterministic inputs are the chart, localized curvature and specified exceptions of YM-R336. The interpolation of sparse transports follows the geometry of YM-R318 Section 3, with noisy anchors and direct rectangle control. The convex-domain log-Sobolev inequality and the cap comparison use YM-R318 (20) and (22). YM-R322 supplies motivation for testing entire columns. Its stack price estimate, its individual chart choices and its curvature estimate are not assumed here. No measurement, simulation or formal replay.

## Evidence

### 1. A finite randomized record

Write the slab from \(-b\) to \(b\) in coordinates \(j=0,\ldots,H=2b\), with caps \(U^-,U^+\), and let \(\mathcal B\) consist of the free slab links, excluding cap spatial links. Conditional on \(\mathcal C\), the exterior is independent of \(\mathcal B\) under \(\mu\), by the single-face factorization. Set
\[
         \widehat f_a=\mathbb E_\mu[f_a\mid\mathcal C,\mathcal B].
\]
This is a smooth likelihood at fixed caps, invariant under all interior gauges identity at the caps. The original free-link energy satisfies
\[
       \sum_a\pi_a\int |d_{\mathcal B}\sqrt{\widehat f_a}|^2d\mu
                             \le\bar E,\qquad
                   \sum_a\pi_a\widehat f_a=1 .                     \tag{5}
\]
For the first inequality, commute free-link derivatives with the exterior integral at fixed caps and use Cauchy in the square-root derivative.

We will generate a discrete random record \(D\), then a list \(Y\) of continuous Gaussian observations, by kernels from the slab and caps. The auxiliary randomness is independent of the label conditional on the full field. The chain rule gives
\[
 \begin{aligned}
 I(A:X_0)\le{}& I(X_0:\mathcal C)+H(D\mid\mathcal C)
            +I(A:Y\mid\mathcal C,D)\\
            &+ I(A:\mathcal B\mid\mathcal C,D,Y).                  \tag{6}
 \end{aligned}
\]
Indeed first enlarge the label by the caps, then enlarge the conditional observation by the slab and the auxiliary data. We use noisy records so that the original support in gauge coordinates can be charged by a smooth weight. No hard success constraint on the unobserved variables will be imposed in the reference law.

Use two positive constants \(\lambda,M\), the first sufficiently small and the second sufficiently large, fixed independently of \(t,b,m\). Define
\[
        \eta=M\sqrt{b\log t/t},\qquad \rho=\lambda\eta,\qquad
                              \delta=\lambda b\eta .                 \tag{7}
\]
After these constants and \(L\) are fixed, choose \(A_0\) in (1) large enough for \(b\eta\) to satisfy all the required smallness bounds, in particular \(b\eta\le c_*\) in YM-R336. Indeed \(b^3\log t/t\) decreases for \(t>e\), and at the lower endpoint of (1) is at most \(C(1+\log A_0)/A_0\) uniformly in \(b\).

For a small radius \(r\) on the unit quaternion group use a finite list of centers and smooth nonnegative functions \(\psi_\nu\) such that
\[
      \sum_\nu\psi_\nu^2=1,\qquad
      \sum_\nu |d\psi_\nu|^2\le C r^{-2},\qquad
      \psi_\nu(g)>0\ \Longrightarrow\ |g-g_\nu|\le r .              \tag{8}
\]
The list has size at most \(Cr^{-3}\). For example start with a maximal \(r/4\)-separated chord net, choose smooth bumps of the scaled squared chord equal to one on radius \(r/4\) and zero from radius \(r\), and normalize by the square root of the sum of squares. The small-ball volume bound gives bounded overlap. All radii used below have logarithm of their reciprocal at most \(C\log t\).

For each spatial site \(s\) let \(G_{s,j}\) be its temporal links and \(P_{s,j}\) their ordered product from level zero up to \(j\), with \(P_{s,0}=1\) and \(g_s=P_{s,H}\). Partition the spatial circles into intervals of lengths in \([b,2b]\), and take the product grid \(\mathcal P\) of their endpoints. At every \(p\in\mathcal P\) draw a center \(c_p\) for \(g_p\) with probabilities \(\psi_\nu(g_p)^2\) in (8) at radius \(\delta\), independently conditional on the field. These are the first part of \(D\). There are at most \(C V_{\rm sp}/b^3\) such draws. The fine spatial blocks of YM-R336 can use this same grid.

At fixed caps and fixed anchor centers form an interpolated frame \(\widehat g_s\) exactly as in YM-R318 Section 3, replacing the anchor values by \(c_p\). In detail the product linear hat weights \(\lambda_p(s)\) are nonnegative, sum to one, have neighbor changes at most \(C/b\) and have at most eight nonzero values at any point. With \(U^\pm_{p s}\) the cap products from \(p\) to \(s\) in coordinate order on the short lifts, normalize the quaternion
\[
          \sum_p\lambda_p(s)(U^-_{p s})^{-1}c_p U^+_{p s}
\]
to length one, using identity in case of zero. The frame is held fixed when differentiating free links with this record. The true anchor transports are not fixed.

### 2. A smooth representative and the second part of the record

Write \(v_s=g_s\widehat g_s^{-1}\). Fix a smooth imaginary-quaternion function \(r(v)\) on the group, equal to the principal logarithm on a fixed neighborhood of identity and zero outside a slightly larger neighborhood away from minus identity. This can be done by a smooth cutoff. No switch of charts is needed at a bad site. Use the frames
\[
  L_{s,j}=\exp(-j r(v_s)/H)P_{s,j}\quad (0\le j<H),
                          \qquad L_{s,H}=\widehat g_s .
\]
Let \(A_i\) denote the resulting transformed free link on \(i=(x,y)\), namely \(L_x U_i L_y^{-1}\). This symbol with a link index denotes a quaternion, distinct from the label \(A\). The bottom cap is unchanged and the transformed top is
\[
                   U^{\rm top}_e=\widehat g_s U^+_e\widehat g_{s'}^{-1}
                             \quad(e=(s,s')).
\]
Equivalently, first rotate only the top frame, keeping its value fixed in the record, then use interior gauges. The first operation is an isometric change of slab variables at fixed caps and anchor centers. It is used only on the slab side of the conditional density. No rotation of the actual exterior law is made.

At fixed anchors and caps the \(A_i\)'s are invariant under interior gauges. A gauge at an interior site right multiplies its partial temporal product by the inverse gauge, which cancels the gauge on the link. Furthermore each \(A_i\) has derivative with respect to the original free links bounded in squared Hilbert–Schmidt norm by \(C H\). It depends on at most two columns of temporal products and one spatial link, with bounded individual derivatives by the product rule, bi-invariance and the smooth cutoff. These assertions hold for **all** fields, including those outside the region of the principal log.

Let \(W_i\) repeat \(U^-\) on the free spatial links with identity on time links. For each free link \(i\) use the following second draw, independently conditional on the field and all anchor centers. Choose nonnegative amplitude functions of \(A_i\),
\[
       \chi_{i,0}=\cos\vartheta(|A_i-W_i|/\eta),\qquad
       \chi_{i,\nu}=\sin\vartheta(|A_i-W_i|/\eta)\,\psi_\nu(A_i),
\]
where \(\vartheta\) is smooth with values in \([0,\pi/2]\), zero through 1 and equal to \(\pi/2\) from 2 onwards. The \(\psi_\nu\)'s use radius \(\eta\) in (8). Zero is a separate symbol. The draw has probabilities equal to the squares of these functions. For zero use \(V_i=W_i\). Otherwise mark an exceptional free link and use its selected center as \(V_i\). For every outcome of positive probability,
\[
           |A_i-V_i|\le2\eta\quad\text{on every free link},\qquad
      \sum_\nu |d_{A_i}\chi_{i,\nu}|^2
                   \le C\eta^{-2}{\bf1}_{|A_i-W_i|>\eta},           \tag{9}
\]
where the derivative sum includes zero. The sharp comparison on the right is only an upper bound on smooth derivatives.

These two stages complete \(D\). A fixed possible record \(d\) has probability \(p_d\) given the slab and caps equal to the product of the specified squared amplitudes. Write \(s_d=\sqrt{p_d}\) as their nonnegative amplitude product. Each \(s_d\) is smooth in the free links at fixed caps and record choices and is invariant under interior gauges. The dependence on the interpolation centers is discrete. The derivatives do not act on the normalized frame as a function of its data.

### 3. The cost of exceptions and of the random choices

Use exactly the coarse spatial patches \(Q_p\) of YM-R336 Section 4, on an additional grid of spacings in \([Lb,2Lb]\). To avoid confusion with the fine anchors write \(P\) for a coarse grid vertex. On the box \(Q_P\) use the bottom cap frame given by ordered paths from its lower corner. Declare the patch good if YM-R336 (11) holds there, otherwise failed. Declare a top edge exceptional if \(|U^{\rm top}_e-U^-_e|>\eta\). All these decisions are known from \(\mathcal C,D\). Define \(\mathcal F\) and \(\mathcal M\) as in YM-R336 Section 4. In particular \(\mathcal F\) includes every exceptional free link, the free participants in every face touching any exceptional free or top link, and the free links based in each failed patch.

#### 3.1. An unconditional local witness

For each specified link or coarse patch, center a spatial box of maximum radius \(16 L b\) at the base of the link or the coarse grid vertex, using a consistent lift. Include the whole time slab. The circumference in (1) makes these lifts available even with the indicated enlargement. Use as witness that the following deterministic lists of straight width-one rectangles in this neighborhood have chords at most \(\rho\).

1. Include every rectangle with a spatial edge at the bottom and vertical sides of equal length \(1\le j\le H\) through the slab.
2. On each cap include all spatial width-one rectangles with length at most \(6 L b\), in either orientation of either axis in their plane.

Only rectangles contained in the chosen box are needed. The number is at most \(C_L b^4\). Each length is within its period. By YM-R330 (1), increasing \(M\) in (7) once \(\lambda\) and \(L\) are chosen, the witness fails with probability at most \(C t^{-30}\). Indeed \(t\rho^2/(8\ell)\ge \lambda^2 M^2\log t/(48L)\) on these lists. The dimension factor \(C_L b^4\) and the prefactor \(C(1+t)^3\) are absorbed by that choice. This uses the ordinary ring with **no conditioning**. Both the witness and its center are deterministic for the particular contribution being estimated. No union bound over the entire ring is used.

For a link witness, the vertical rectangles give, for its spatial neighborhood of interest and any \(e=(s,s')\) there,
\[
  |P_{s,j}X^{\rm slab}_{j,e}P_{s',j}^{-1}-U^-_e|\le\rho,\qquad
  |g_s-U^-_e g_{s'}(U^+_e)^{-1}|\le\rho .
\]
The second formula follows from \(j=H\). All anchors charged to an endpoint are within \(2b+1\) coordinate steps per axis. Along the ordered paths the second estimate puts each transported anchor center within \(C b\rho+\delta\) of the true \(g_s\). The paths from an active anchor to neighboring sites differ, after adding the joining edge, by sorting its final step through at most two later coordinate runs per cap. Each run costs at most \(\rho\) by a cap rectangle of length at most \(2b+1\), including signed steps. Cancellations are exact. Thus the transported centers change by at most \(C\rho\) after the endpoint transports. The difference of weights has sum zero. Subtracting the same \(g_s\) from all transported vectors in this term bounds it by \(C(b\rho+\delta)/b\). The norms before normalization are at least \(1-C(b\rho+\delta)\). Normalization and the Lipschitz property of the principal log near identity give
\[
 \begin{aligned}
     |r(v_s)|&\le C(b\rho+\delta),\\
     |U^{\rm top}_e-U^-_e|
             +|r(v_s)-\operatorname{Ad}_{U^-_e}r(v_{s'})|
                                    &\le C(\rho+\delta/b).
 \end{aligned}                                                       \tag{10}
\]
Here the neighborhood of the principal log applies by (7) and small \(b\eta\). For the second log difference first compare \(v_s\) with \(U^-_e v_{s'}(U^-_e)^{-1}\) using the \(g_s\) and top-link estimates, then take logarithms.

The time links in this case are \(\exp(r(v_s)/H)\) even at the last crossing. For interior spatial links, the two frame rotations of the already transported link at level \(j\) differ after conjugation by \(U^-_e\) by at most \(C(\rho+\delta/b)\), by (10) and \(j/H\le1\). It follows that \(|A_i-W_i|\le C(\rho+\delta/b)\) for the specified free link. Thus by fixing \(\lambda\) sufficiently small the default symbol has probability one on this witness, **for every supported anchor choice**. The same argument excludes a specified top exception on its witness.

For a coarse patch witness, the bottom corner paths stay within a box of side at most \(5 L b\). Sorting the last step uses at most two bottom cap rectangles of length at most that side. This proves the slope condition of YM-R336 (11) for small \(\lambda\). These arguments only require the stated neighborhood. Taking any of the deterministic witness boxes across a periodic seam just selects the corresponding lifts of its edges.

#### 3.2. Counts and entropy

There are \(O(V_{\rm sp} b)\) free links, \(O(V_{\rm sp})\) top links and \(O(V_{\rm sp}/(L b)^3)\) coarse patches. A single exceptional edge costs itself and the bounded number of free participants in incident faces. A failed patch costs at most \(C_L b^4\) links. By linearity of expectation and the witness bounds,
\[
       \mathbb E|\mathcal F|\le C V_{\rm sp} b\,t^{-30},\qquad
                    H(D\mid\mathcal C)\le C V_{\rm sp} b^{-3}\log t .
                                                                         \tag{11}
\]
The first count may include all three scalar coordinates per free link. For the second bound the anchors take \(O(\log t)\) nats each. Use subadditivity and the unconditional probability at most \(C t^{-30}\) of a nonzero outcome per free link. Binary entropy plus that probability times the log of its alphabet contributes at most \(C t^{-30}\log t\) at large \(t\), since the alphabet has polynomial size. Flags determined by \(\mathcal C,D\) cost no extra information. The expectation is under the stationary field and the indicated draws. There is no assumption on the frequency of failure conditional on a given cap, a given anchor record or a given label.

#### 3.3. Derivative of the choice probabilities

Write \(d_{\mathcal B}\) for the full free derivative at fixed caps in the original product metric. The required quadratic bound is
\[
  \int \sum_d |d_{\mathcal B}s_d|^2\,d\mu
       \le C \frac{V_{\rm sp}}{b^3}\frac{H}{\delta^2}
                   +C V_{\rm sp} b\,\frac{H}{\eta^2}t^{-30} .         \tag{12}
\]
For normalized nonnegative amplitudes \(a_j\) with \(\sum_j a_j^2=1\), one has \(\sum_j a_j\,d a_j=0\). Hence the sum of squared derivatives of product amplitudes is additive for independent draws at a fixed field, including when their coordinate gradients act on shared variables. For two successive stages, with second-stage amplitudes \(c_{j,k}\) normalized in \(k\) for each \(j\), the exact rule is
\[
             \sum_{j,k}|d(a_j c_{j,k})|^2
                  =\sum_j |d a_j|^2+\sum_j a_j^2\sum_k|d c_{j,k}|^2 .
\]
Thus no count of all possible histories appears. The derivative of an anchor product \(g_p\) has squared Hilbert–Schmidt norm at most \(C H\). Combining this with (8) proves the first charge. Use the same derivative bound for each \(A_i\), (9) and the witness bound uniform over supported anchors in Section 3.1 to prove the second. Since \(\delta^2=\lambda^2 b^2\eta^2\) and \(\eta^2=M^2 b\log t/t\), (12) implies
\[
               \frac{b^2}{t}\int \sum_d |d_{\mathcal B}s_d|^2\,d\mu
                       \le C V_{\rm sp} b^{-3}.                     \tag{13}
\]
In detail \(H/\delta^2\le C t/(b^2\log t)\) and \(H/\eta^2\le C t/\log t\). The factors \(b^6t^{-30}\) in the comparison with the target are bounded on (1).

### 4. Pass to the convex chart at each fixed record

At fixed \(\mathcal C,d\) use the transformed top \(U^{\rm top}\) and background \(V_i\) determined by these data. Let \(\mathcal B'\) be the slab variables obtained from the free links by only rotating the top frame by \(\widehat g\). Thus the last temporal links are right multiplied by the inverse frame and the other free links are unchanged. The transformed representative \(A_i\) of Section 2 is in this interior gauge orbit. Whenever \(p_d>0\), (9) supplies a representative within \(2\eta\) of \(V_i\) on every free link. The coverage and injectivity of YM-R336 therefore apply on the entire support needed for this record, without excluding any configuration of the original measure. In particular, writing
\[
        \mathcal B'_i=k_x q(u_i)V_i k_y^{-1},
           \qquad u\in\Omega_\epsilon\ \text{in }\mathscr L_V,
\]
we use the convex support (1) and the map (2) of YM-R336. Its inverse is measurable on the image by continuity and injectivity on the compact parameter set. The actual label likelihood and the record amplitude in this chart depend only on \(u\) by gauge invariance.

Use the notation \(J_V,S_V\) of YM-R336. The true coordinate density given \(\mathcal C,d\) is proportional to
\[
                       e^{-t S_V(u)} J_V(u)\,s_d(u)^2
                           \quad (u\in\Omega_\epsilon).              \tag{14}
\]
Indeed prior to the record, the interior slab has its ordinary Wilson density relative to product Haar conditional on both caps. The fixed top change preserves Haar and face prices in the new frames, and the gauge in the display is integrated with probability Haar, with the remaining constant in its volume factor depending only on the fixed data. The conditional probability of the specified record multiplies this law by \(s_d^2\). All support where this likelihood is positive lies strictly inside the chart by YM-R336 (10). There is no assertion that the support of \(s_d\) is convex. We use it as a weight in the convex reference of Section 5.

For each scalar function \(F\) of the slab invariant under the interior gauges, in this chart,
\[
                 |\nabla_u F|^2\le C |d_{\mathcal B} F|^2             \tag{15}
\]
pointwise at every representative, with record choices and caps fixed. Indeed the representative with \(k=1\) changes each free link only through its own \(q(u_i)\) with bounded derivative. Restricting the domain to the linear slice is a contraction. Undoing the fixed top change is an isometry and the original free derivative norm is the same at every interior gauge representative. This argument requires no derivative of a selected inverse gauge. It applies to \(\sqrt{\widehat f_a}\), to \(s_d\), and to their product.

### 5. Linear observations in the chart

After the record, independently given \(\mathcal C,\mathcal B,D\), make the following Gaussian observations with independent standard real noises
\[
                Y_1=u_{\mathcal F}+(K_0 t)^{-1/2}N_1,\qquad
                Y_2=\mathcal M u+b(K_0 t)^{-1/2}N_2.                \tag{16}
\]
Here \(Y=(Y_1,Y_2)\), \(K_0\) is a sufficiently large absolute constant and \(\mathcal M\) is exactly the normalized block map of YM-R336 (12), with its spatial patch weights and the sum over **all** \(H\) time links at a site. The list dimensions are fixed by \(\mathcal C,D\). An arbitrary value outside the conditioned support has no effect.

From (1) of YM-R336, \(\max_i|u_i|\le C\epsilon\). Every scalar component of \(\mathcal M u\) has magnitude at most \(C b^2\), by the normalized sum over \(O(b^4)\) terms. The Gaussian noise of each scalar in (16) has variance at least \(1/(K_0t)\). Thus
\[
                 I(A:Y\mid\mathcal C,D)\le C V_{\rm sp} b^{-3}\log t .
                                                                         \tag{17}
\]
For detail, conditional on the data, bound the label information by that of the full input. For a scalar signal \(U\) with independent Gaussian noise of variance \(\sigma^2\), the information is bounded above by \(\frac12\log(1+{\rm Var}(U)/\sigma^2)\), using the Gaussian of matching mean and variance to upper-bound the output entropy. The sum of these scalar upper bounds applies by subadditivity at the output and independent noises at fixed input. Even the larger signal bound costs at most \(C\log t\) per scalar on (1). Use the expected count (11) and the deterministic row bound in YM-R336. No variance estimate under a favorable conditional law is needed.

At fixed \(\mathcal C,d,y\), use the reference \(\omega\) on the entire convex \(\Omega_\epsilon\) with potential
\[
    t S_V(u)-\log J_V(u)
             +\tfrac12 K_0 t\|u_{\mathcal F}-y_1\|^2
             +\tfrac12 K_0 t b^{-2}\|\mathcal M u-y_2\|^2 .          \tag{18}
\]
By YM-R336 (3), (4) and Section 7 this has Hessian at least \(c t b^{-2}\) on the slice, since (1) here implies the required \(t\ge A b^2\). This is true for every recorded choice, even one on which every patch has failed. The Gaussian factors are present in the true density as well as in this reference. No gradient cost for inserting them a second time is incurred.

### 6. Posterior divergence and averaging

In the data of (18) the true coordinate probability and its conditional probabilities given the label are
\[
         \nu=\frac{s_d^2\omega}{\omega(s_d^2)},\qquad
         \nu_a=\frac{\widehat f_a s_d^2\omega}
                          {\omega(\widehat f_a s_d^2)},\qquad
         \pi_{a\mid \mathcal C,d,y}
             =\pi_a\frac{\omega(\widehat f_a s_d^2)}{\omega(s_d^2)} .
\]
Only data of positive conditional density are needed. The gauge variable retains independent Haar under each of these laws. The mean of the label divergences to \(\omega\) is the information of the coordinates plus \(D(\nu\Vert\omega)\). By the convex-domain log-Sobolev inequality of YM-R318 (20) with curvature \(ct/b^2\), the conditional information at fixed data is at most
\[
           \frac{C b^2}{t}
                \frac{\sum_a\pi_a\int
                          |\nabla_u(s_d\sqrt{\widehat f_a})|^2\,d\omega}
                            {\omega(s_d^2)} .                        \tag{19}
\]
The convex-domain argument extends to the bounded convex set (1) of YM-R336 by approximation with inscribed full-dimensional polytopes and the smooth convex exhaustion there. Functions \(s_d\sqrt{\widehat f_a}\) are smooth in the chart, and may vanish. Apply the inequality first to their squares plus a positive constant and pass to the limit, bounding the Fisher integrand by four times the squared gradient of the function. The zeros of a record thus impose no derivative on a support boundary.

For precision in averaging (19), fix \(\mathcal C\) and a record \(d\). Let \(\gamma_d\) be the **unweighted** image in \(u\) of the stationary conditional slab law restricted to this chart with gauge variables integrated out. This is a finite measure, possibly of mass below one. It contains the chart-dependent Haar constant and has density proportional to \(e^{-t S_V}J_V\). Let \(l_y(u)\) be the normalized conditional noise density of (16). Then the density of the joint observation \(d,y\) given \(\mathcal C\) is
\[
                      \int s_d(u)^2 l_y(u)\,d\gamma_d(u),
\]
while \(\omega\) is \(l_y\gamma_d\) normalized. Consequently multiplying (19) by that density cancels both the denominator and the normalization of \(\omega\). Integration in \(y\) removes \(l_y\) by its total mass one. In particular this does not replace the posterior weights by the prior at any fixed observation.

Using (15) to return to the original free link gradients, the resulting contribution is at most
\[
 \begin{aligned}
      I(A:\mathcal B\mid\mathcal C,D,Y)
      &\le \frac{C b^2}{t}
         \int\sum_d\sum_a\pi_a
                  |d_{\mathcal B}(s_d\sqrt{\widehat f_a})|^2\,d\mu\\
      &\le C\frac{b^2}{t}\bar E+C V_{\rm sp} b^{-3}.                 \tag{20}
 \end{aligned}
\]
Indeed each chart integral of a nonnegative original squared gradient is bounded by its full-field integral for that record. At fixed original free data \(\sum_d s_d^2=1\), \(\sum_a\pi_a\widehat f_a=1\). The product derivative therefore gives the sum of the original likelihood energies and the squared amplitude derivatives, with the cross terms vanishing. Use (5) and (13). A rare record can concentrate a posterior label. Its cost in (20) was integrated without any pointwise bound on the conditional probabilities.

Equations (6), (11), (17) and (20) give (2). The ordinary transfer comparison YM-R318 (22) gives \(I(X_0:\mathcal C)\le2\log S_b\le2K(b;m,t)\), where \(S_b={\rm Tr}\,T^b/\|T\|^b\) for the projected Wilson transfer on the original spatial sides \(2m\). This step uses the cap bridge and transfer positivity only. Taking the supremum with \(\theta\ge C_0 b^2/t\) proves (3). Finally for every fixed \(a<1/3\) with \(a>0\), \(b=\lfloor t^a\rfloor\) satisfies the temperature condition of (1) eventually, so the additional periodic comparison gives (4).

## Not done / not checked

GAP: This paper argument and its dependencies need independent review. The pressure input for (4) is separate from the conditional information estimate. On the running meshes \(m=L_{\rm phys}N,\ t\asymp\log N\) with any fixed positive physical multiplier \(L_{\rm phys}\), the heat thresholds eventually lie below the smallest time of YM-R301. Even (4) leaves a total upper bound diverging with the spatial volume on those meshes. It gives no upper bound on the larger compressed heat log return. A physical profile, continuum existence, uniqueness and mass gap remain open.

## Resume here

The geometric checks are the uniformity in supported choices in (10) and the small chart assumptions needed for (14). The information checks are the quadratic cost (12), the genuine observation law (16) and the removal of the chart-specific normalizations after (19). A further gain would require controlling information in the conditional means (12) of YM-R336 below their crude logarithmic price or extending the radius beyond (1).
