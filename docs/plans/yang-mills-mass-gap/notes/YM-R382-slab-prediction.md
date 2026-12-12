# YM-R382 | A bounded-cost observation for each further spatial block of the slab

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson law \(\mu\) with unit quaternions, product probability Haar, price \(1-\operatorname{Re}U_p\) per elementary face, coupling \(t\), even time period \(m\), spatial periods \(2m\) and \(V_{\rm sp}=(2m)^3\). Use \(X_j\) for the spatial field at time \(j\) and \(\mathcal C_b=(X_{-b},X_b)\). As in YM-R300 (4), take a finite label \(A\) with positive priors \(\pi_a\) and smooth positive gauge-invariant likelihoods \(f_a\) of unit integral, with \(\sum_a\pi_a f_a=1\) pointwise. Write
\[
           \bar E=\sum_a\pi_a\int |d\sqrt{f_a}|^2d\mu,\qquad
           \Gamma(\theta)=\sup\{I(A:X_0)-\theta\bar E\}.
\]
The energy uses the original unit round metrics on all links. All information is in nats.

For large \(t\), a sufficiently large fixed integer \(L_0\), sufficiently small fixed \(c_0>0\), and integer scales with
\[
       \sqrt{\log t}\le b\le c_0\sqrt t,\qquad
                         m\ge100L_0 b,\qquad 2\le r\le b ,           \tag{1}
\]
we propose, under the inputs below,
\[
 \boxed{\displaystyle
        I(A:X_0)\le I(X_0:\mathcal C_b)
               + C\left(\log t+\frac{V_{\rm sp} b}{r^4}\right)
                                      +C_1\frac{r^2}{t}\bar E .}    \tag{2}
\]
In particular
\[
 \boxed{\displaystyle
        \Gamma(\theta)\le C\left(\log t+\frac{V_{\rm sp} b}{r^4}\right)
                                   \qquad(\theta\ge C_1 r^2/t).}    \tag{3}
\]
One convenient range, with all constants fixed independently of \(t,m,\theta\), is
\[
 \begin{gathered}
          m\ge200 L_0\sqrt{\log t},\qquad
                        \theta\ge4C_1(\log t)/t ,\\[1mm]
       \boxed{\displaystyle
        \frac{\Gamma(\theta)}{V_{\rm sp}}
          \le C\left(\frac{\log t}{V_{\rm sp}}+
                     [t\min\{\theta,1\}]^{-3/2}\right).}             \tag{4}
 \end{gathered}
\]
In (4) there is no further decrease asserted as \(\theta\) grows past a fixed constant. At a fixed positive \(\theta\) and \(m\ge\sqrt t(\log t)^{1/3}\), the proposed density bound is \(O_\theta(t^{-3/2})\).

Relative to YM-R356 (2), the conditional cost \(C V_{\rm sp}\log t/b^3\) is replaced by a single \(C\log t\) and \(C V_{\rm sp}/b^3\), the latter already covered by \(C V_{\rm sp}b/r^4\). This uses a different **first** observation and pays the log price at only one root. The curvature and energy scales are unchanged. The periodic cap price in (3) uses the separate estimate of YM-R370. The range here uses the short-box lower cutoff for the periodic comparison.

## Labels

**conjectured**. Paper argument for independent review. We use the slab chart, record, probability and curvature estimates of YM-R356, the conditional comparison of YM-R335 and YM-R343, and the actual stationary estimate YM-R381 (3), including the hypotheses of YM-R374. For (3)–(4) we use the cap bound YM-R318 (22) and YM-R370 (4) with its short-box inputs. No measurements or formal replay.

## Evidence

### 1. Fixed data and the additional block tests

Relabel the slab levels \(0,\ldots,H\) with \(H=2b\), so the target slice is at \(b\). The original caps are \(U^-,U^+\). Free links \(\mathcal I\) are the temporal links between caps and the interior spatial links. Use the record \(D\) of YM-R356 Section 4 unchanged, with its half-open spatial blocks \(B\) of side lengths in \([b,2b]\) and the patches \(Q_P\) of YM-R336 Section 4 at spacing in \([L_0b,2L_0 b]\). Use counting norms. A free link lies over \(B\) if its spatial tail is in \(B\).

At fixed caps and record \(d\), write \(F_{x,H}\) for the recorded top frame. The transformed top is \(U^{\rm top}_{xy}=F_{x,H}U^+_{xy}F_{y,H}^{-1}\) on each edge, and the bottom is unchanged. The free background \(V\) repeats the bottom spatial field and has identity temporal links, except on the recorded exceptional links. The top, \(V\), the failures and the patch frames are determined at these fixed data. Recall the chart of YM-R356 (9) for the field after changing the top,
\[
 \begin{split}
      U'_i&=k_x q(u_i)V_i k_y^{-1},\qquad
             i=(x,y),\qquad q(v)=\sqrt{1-|v|^2}+v,\\
      \Omega&=\left\{u\in\mathscr L_V:
          \sum_{i=(x,y)\in\mathcal I}|u_i|^2(\phi_x^2+\phi_y^2)
                                  \le\epsilon^2 N_b(\phi)
                                             \text{ for every real }\phi\right\},\\
      N_b(\phi)&=\sum_{i=(x,y)\in\mathcal I}|\phi_x-\phi_y|^2
                                                +b^{-2}\sum_x|\phi_x|^2 .
 \end{split}                                                         \tag{5}
\]
Here \(k\) equals one at both caps, \(\mathscr L_V\) is the imaginary linear slice of covariant divergence zero at the interior vertices, and \(\phi\) may have arbitrary cap values. Write \(S_V,J_V\) for the slab price and Haar Jacobian in this chart. In particular \(\|\nabla^2\log J_V\|\le C\), and \(\max_i|u_i|\le C\epsilon\) by testing at vertices.

Compute **additional** cap frames \(\omega^\pm_{B,x}\) of YM-R381 (4) on the closed block, using the original caps, regardless of the recorded top change. Call \(B\) bad if any of the following occurs.

* The free or top block over \(B\) is exceptional, or a failed patch meets the closed block.
* Either of these additional cap frames uses an interpolation normalizer of norm less than \(3/4\), or on either cap
\[
            \sum_{e=(x,y)\ {\rm internal\ to\ the\ closed\ block}}
                    |\omega^\pm_{B,x}U^\pm_e(\omega^\pm_{B,y})^{-1}-1|^6
                                                         >\xi^6 b^{-3}.
                                                                         \tag{6}
\]

These tests depend on the original caps and \(d\) alone. Include all free links over bad blocks in the set \(\mathcal F\) of YM-R356 Section 3, retaining all its previous entries. No new choice or probability factor is introduced. A nonbad block is called good.

For every specified block the unconditional probability of being bad, including randomness of the record, is at most \(C t^{-30}\). For the first test use YM-R356 Section 5, with a bounded number of patches meeting each block. For the second test use its same local witness, including the two three-dimensional caps for this cell. The initial ordered corner products in YM-R381 have initial per-length discrepancy at most \(C b^{-1/3}\tau\) against identity by the corner rectangle exchanges of YM-R356, with \(\tau,\nu\) as in its (17). The interpolation estimate YM-R355 (11) then gives normalizers at least \(3/4\) and sixth-root sum at most \(C b^{1/2}(b^{-1/3}\tau+\nu)\). This is at most \(\xi b^{-1/2}\) by \(b^{2/3}\tau=o(1)\) and \(b\nu\le c_0+o(1)\) after reducing \(c_0\). This estimate includes the boundary edges. There is no simultaneous success requirement on the full torus.

For \(p_d=s_d^2\) the conditional probability of the record given the field, with its smooth nonnegative amplitude at fixed original caps, we retain
\[
 \begin{aligned}
    \mathbb E|\mathcal F|&\le C V_{\rm sp} b t^{-30},\\
    H(D\mid\mathcal C_b)+
          \frac{r^2}{t}\int\sum_d |d_{\mathcal I}s_d|^2 d\mu
                                             &\le C V_{\rm sp}/b^3 .
 \end{aligned}                                                       \tag{7}
\]
Indeed there are \(O(V_{\rm sp}/b^3)\) blocks with \(O(b^4)\) free links each. The other bounds and strict coverage of every supported record are exactly YM-R356 (19)–(20) and Section 4. The derivative \(d_{\mathcal I}\) uses the original free-link metric.

### 2. The new first observation controls the missing temporal means

On a good block put
\[
        \mathcal N_B(u)=\frac1{|B|}\sum_{x\in B}
                 \omega^-_{B,x}
                  \left(\prod_{j=0}^{H-1}q(u_{x,j;{\rm time}})\right)
                               F_{x,H}(\omega^+_{B,x})^{-1} .         \tag{8}
\]
The product is ordered from bottom to top. For the actual field this equals \(M_B\) of YM-R381 (2). Indeed changing the top multiplies the temporal product on the right by \(F_{x,H}^{-1}\). The interior gauges in (5) telescope with identity at both ends, and the temporal \(V_i\) over \(B\) are identity. Formula (8) is defined and smooth on all of \(\Omega\), including points where the record would have zero selection probability. The cap frames and top frame are held fixed.

For temporal entries over \(B\) denote the restricted array by a subscript \(B,T\). Use a spatial cutoff \(\phi\) equal to one on \(B\) with distance slope at most \(1/b\), supported within distance \(b\) of it and independent of time. Then \(N_b(\phi)\le C b^2\) by counting, so
\[
     \|u_{B,T}\|_2\le C\epsilon b,\quad
     |\mathcal N_B(u)-\mathcal N_B(0)|\le C\epsilon,\quad
     |d^2\mathcal N_B(u)[\alpha,\alpha]|
                                \le C b^{-2}\|\alpha_{B,T}\|_2^2 .   \tag{9}
\]
For the middle estimate use unit products and
\(|B|^{-1}\sum_{x,j}|u_{x,j;{\rm time}}|\le\sqrt{H/|B|}\|u_{B,T}\|_2\).
For the last estimate bound the second directional derivative by \(C|B|^{-1}\sum_x(\sum_j|\alpha_{x,j;{\rm time}}|)^2\), using bounded first and second derivatives of \(q\).

The local rotations in (8) have two useful alignment properties. Choose a patch \(P=P(B)\) of maximal \(\chi_P\) at the lower root \(p_B\). At most eight weights are nonzero at one point and their squares sum to one, so \(\chi_P(p_B)\ge1/\sqrt8\). Its neighbor changes are bounded by \(C/(L_0 b)\), giving \(\chi_P\ge1/4\) throughout the closed block when \(L_0\) is large. This single patch contains the closed block and is good by the first test. On \(B\) define
\[
       R_x=\omega^-_{B,x} F_{x,H}(\omega^+_{B,x})^{-1},
                    \qquad J_x=\omega^P_x(\omega^-_{B,x})^{-1},
\]
where \(\omega^P\) is the recorded bottom patch frame. Write \(R_*,J_*\) for their values at \(p_B\). Then
\[
                     \max_{x\in B}(|R_x-R_*|+|J_x-J_*|)
                                      \le C\xi .                    \tag{10}
\]
Indeed across an internal edge of \(B\) the first difference of \(R_x\) is bounded by the two cap discrepancies in (6) plus \(|U^-_e-U^{\rm top}_e|\). This follows by inserting the two original cap links and using the definition of \(U^{\rm top}\). For \(J_x\) use the bottom discrepancy of (6) and that of the bottom patch in YM-R356 (12). By that equation and its (11), the counting sixth norms of both differences are at most \(C\xi b^{-1/2}\). The three-dimensional box estimate
\(\operatorname{osc} f\le C b^{1/2}\|\nabla f\|_6\) applies componentwise. To see this, reflect the vertex array evenly at the two end vertices of each coordinate to make a torus of periods \(2(n_i-1)\), where \(n_i\) counts the vertices of \(B\). Each edge is used boundedly often. Apply YM-R365 (11) for the supremum of the centered field using \(b\) times the normalized fourth norm of the differences, then increase the normalized exponent to six and convert to counting norm. These periods are comparable with \(b\), as required by that ordinary kernel bound. This proves (10).

Differentiating the product in (8) gives
\[
 \left|d\mathcal N_B(u)\alpha-
       \left(\frac1{|B|}\sum_{x\in B,j}
                   \operatorname{Ad}_{\omega^-_{B,x}}
                               \alpha_{x,j;{\rm time}}\right) R_*\right|
          \le C(\epsilon+\xi)b^{-1}\|\alpha_{B,T}\|_2 .             \tag{11}
\]
In fact at \(u=0\) the indicated formula with \(R_x\) inside the sum is exact. Replacing \(R_x\) by \(R_*\) costs the \(\xi\) term by (10). In each differentiated column the change going from \(0\) to \(u\) costs at most \(C(\sum_j|u_{x,j;{\rm time}}|)(\sum_j|\alpha_{x,j;{\rm time}}|)\). After averaging, Cauchy and the first bound of (9) give \(C(H/|B|)\|u_{B,T}\|_2\|\alpha_{B,T}\|_2\le C\epsilon b^{-1}\|\alpha_{B,T}\|_2\).

For a good patch write \(\alpha_i^P=\chi_P(x)\operatorname{Ad}_{\omega^P_x}\alpha_i\) at spatial tail \(x\), zero off its support. Use \(E_*=\sum_{P\ {\rm good}}\mathcal E(\alpha^P)\) of YM-R356, where \(\mathcal E\) is the squared counting norm of all ordinary first differences, with spatial entries zero on the caps. The normalized temporal sum in the selected patch satisfies
\[
 \left|\frac1{\sqrt{H|B|}}\sum_{x\in B,j}\alpha^P_{x,j;{\rm time}}
       -\chi_P(p_B)\sqrt{\frac{|B|}{H}}\,
                     \operatorname{Ad}_{J_*}
                         ((d\mathcal N_B(u)\alpha) R_*^{-1})\right|
       \le C(\epsilon+\xi+L_0^{-1})\|\alpha_{B,T}\|_2 .             \tag{12}
\]
Here conjugation acts on all real quaternions. Apply (11), (10) and the variation bound on \(\chi_P\). The factor \(\sqrt{|B|/H}\asymp b\) converts the \(1/|B|\) in (11) to the normalized sum.

On \(B\times\{0,\ldots,H-1\}\) apply the ordinary product Poincaré estimate to that temporal component of \(\alpha^P\). Its squared norm is at most \(C b^2\) times the sum of internal squared first differences plus the squared normalized sum in (12). Since \(\chi_P\ge1/4\) on \(B\), this controls \(\|\alpha_{B,T}\|_2^2/16\). Absorb the small error in (12), then sum over good blocks. When the same patch is selected on different blocks their internal difference sets are disjoint. Bad blocks are in \(\mathcal F\). For the spatial components use the time Dirichlet Poincaré estimate on each good patch and the partition of squares, with failed-patch tails in \(\mathcal F\). The result is
\[
       \|\alpha\|_2^2\le C b^2 E_*+C\|\alpha_{\mathcal F}\|_2^2
                             + C b^2\sum_{B\ {\rm good}}
                                         |d\mathcal N_B(u)\alpha|^2 .
                                                                         \tag{13}
\]
Only the **temporal** mean has to be restored. Insert (13) in the form bound YM-R356 (16). After increasing \(L_0\) and decreasing \(\epsilon,\xi\), on the entire domain (5)
\[
       S_V''(u)[\alpha,\alpha]\ge c b^{-2}\|\alpha\|_2^2
            -C\|\alpha_{\mathcal F}\|_2^2
            -C\sum_{B\ {\rm good}}|d\mathcal N_B(u)\alpha|^2 .       \tag{14}
\]
The constants here can be held fixed on further diminishing the small parameters. The same is true of the linear form estimates YM-R356 (13) for \(2\le s\le b\), since the exceptional set has only grown.

### 3. A bounded discrete observation with uniform curvature

At a good block set \(\sigma=(K t)^{-1/2}\) and take the finite real four-dimensional lattice
\[
       \Lambda_B=\{\mathcal N_B(0)+\sigma j:\ j\in\mathbb Z^4,\quad
                          |j_i|\le\lfloor\delta/\sigma\rfloor\}.
\]
Use fixed large \(K\), then fixed small \(\delta>0\). Given \(u\), draw \(Y_B\) in this lattice with probabilities proportional to
\[
                     \exp\{-|y-\mathcal N_B(u)|^2/(2\sigma^2)\}.
                                                                         \tag{15}
\]
All good blocks use independent draws given \(u\) and the fixed data. On bad blocks use a deterministic empty output. The lattice depends only on the fixed caps and \(d\). It is common to the true and comparison laws. The parameter \(\delta\) here is distinct from the earlier anchor radius.

By (9) take \(\epsilon\) small enough that the signal \(n=\mathcal N_B(u)\) is within \(\delta/4\) of the lattice center throughout \(\Omega\). For sufficiently large \(t\), every coordinate then has two consecutive allowed sites at distance at most \(\sigma\) from its signal value. The one-dimensional normalizing sums are bounded above by a constant by Gaussian summation on the whole translated lattice and below by a positive constant. The coordinates are independent under (15), so
\[
             \operatorname{Cov}_n(Y_B)\succeq c\sigma^2 I_4,\qquad
                        \mathbb E_n |Y_B-n|^2\le C\sigma^2 .         \tag{16}
\]
For the first inequality use a pair of independent copies and the two sites of uniformly positive mass in each coordinate. For the second, the same Gaussian sum with squared distance in lattice units is bounded uniformly in the translation.

For any allowed output \(y\), its negative log probability as a function of \(n\) has gradient \(\sigma^{-2}(\mathbb E_n Y_B-y)\), of norm at most \(C\delta Kt\), and Hessian \(\sigma^{-4}\operatorname{Cov}_n(Y_B)\). Both identities include the derivative of the normalization. By (9) and (16) the negative log likelihood as a function of \(u\) has directional Hessian at least
\[
              cKt|d\mathcal N_B(u)\alpha|^2
                          - C K\delta\,t b^{-2}\|\alpha_{B,T}\|_2^2 .
                                                                         \tag{17}
\]
The bounded range in (15) controls the second derivative term of the nonlinear signal at **every** output.

In addition observe \(Y_{\mathcal F}=u_{\mathcal F}+(K_F t)^{-1/2}G_{\mathcal F}\) with an independent real standard Gaussian per coordinate. Take \(K_F,K\) sufficiently large for the losses in (14) and YM-R356 (13), then \(\delta\) sufficiently small that the summed negative error in (17) uses at most one quarter of the positive \(t/b^2\) curvature in either estimate. This ordering is possible by the uniform constants after (14) and disjoint temporal blocks. Now reduce \(\epsilon,\xi\) as needed, fix the record parameters of YM-R356 and finally reduce \(c_0\) for all prior, coverage and Jacobian bounds.

With base potential \(t S_V-\log J_V\) on \(\Omega\), adding the negative log likelihoods of this initial group gives Hessian at least \(c' t/b^2\) for all outputs, by (14), (17) and (5). At a finer scale \(s<b\) add the independent linear observation of YM-R343 (17) of \(\mathcal M_su\) with noise variance \(s^2/(K_F t)\) per coordinate. By YM-R356 (13) its quadratic penalty and the exceptional penalty absorb the losses at that scale. The only negative error from (17) is \(O(K\delta t/b^2)\), still absorbed since \(s\le b\). All other earlier linear penalties are convex. Thus after any such sequence through \(s\) the Hessian is at least \(c' t/s^2\) uniformly on the same convex domain at every output history.

### 4. Entropy under the actual stationary law

Order the blocks along a deterministic rooted spanning tree of their face-neighbor graph with parents preceding children. Write \(Y_{\rm block}=(Y_B)_B\). We claim
\[
              H(Y_{\rm block}\mid\mathcal C_b,D)
                            \le C\log t + C V_{\rm sp}/b^3 .         \tag{18}
\]
The alphabet at a good block has size at most \(C t^2\). Use this bound at the root. At a good child \(B\) with good parent \(C\), the predictor \(\mathcal L_{BC} Y_C\) of YM-R381 (2) is known given the caps, record and earlier outputs. For any law on \(\Lambda_B\) and any predicted \(w\in\mathbb R^4\), its entropy is at most
\[
                           C+\sigma^{-2}\mathbb E|Y_B-w|^2 .
\]
Indeed compare by nonnegative relative entropy with probabilities proportional to \(\exp(-|y-w|^2/\sigma^2)\). The sum of these weights is uniformly bounded above, even if \(w\) lies outside the lattice box. Use this comparison conditionally with the specified predictor, then average. Writing \(G_{BC}\) for the event that both blocks are good, the error charge satisfies
\[
 \begin{aligned}
   \sigma^{-2}\mathbb E[{\bf1}_{G_{BC}}|Y_B-\mathcal L_{BC}Y_C|^2]
     &\le C+C K t\,\mathbb E_\mu|M_B-\mathcal L_{BC}M_C|^2\\
     &\le C' .                                                       \tag{19}
 \end{aligned}
\]
For the first step use (8), (16), the contraction of \(\mathcal L_{BC}\) and the squared triangle inequality. For the signal error drop the indicator and sum over records with probabilities of total mass one. The score on the right is defined on the **original** stationary field for this fixed neighbor pair, independent of the record used to encode it. The second step is exactly YM-R381 (3), in range since (1) implies all four periods are at least \(16b\). No conditional estimate at the disclosed caps, record or parent is invoked.

A good child of a bad parent uses at most \(C\log t\) nats on an event of probability \(C t^{-30}\) for that parent. A bad child has deterministic output. Summing all the conditional entropy charges proves (18). The exceptional Gaussian output adds at most \(C\mathbb E|\mathcal F|\log t\) nats of label information by scalar Gaussian comparison and the deterministic coordinate bounds in (5). This remains valid conditional on the preceding block outputs because its new noise is independent. By (7) this cost is bounded by \(C V_{\rm sp}/b^3\).

### 5. Use one comparison law throughout the refinement

We detail the measures because the probability estimate (19) and the curvature assertion of Section 3 refer to different laws. At the original caps first integrate the exterior to obtain the likelihoods \(\widehat f_a\) of YM-R335 (5) on the slab. Their average is one and their mean free energy is bounded by \(\bar E\) after integrating the caps, by conditional independence of the exterior and Jensen for the Fisher information. Use the top change for each fixed record, a fixed isometry on the incident temporal links. Let \(\gamma_d\) be the stationary slab probability given the caps restricted to the unweighted chart (5) after that change, with the interior gauges integrated out. Its mass \(m_d\le1\). By strict coverage and interior gauge invariance, for every record with \(P_d=\Pr(D=d\mid\mathcal C_b)>0\),
\[
         P_d=\int p_d\,d\gamma_d,\qquad
         \nu=\frac{p_d\gamma_d}{P_d},\qquad
         \omega=\frac{\gamma_d}{m_d},\qquad
                    D_{\rm KL}(\nu\Vert\omega)\le-\log P_d .         \tag{20}
\]
The actual prior at that record is \(\nu\). The comparison prior \(\omega\) has the base potential of Section 3 with **no** record selection factor or further success restriction. The divergence bound follows by \(0\le p_d\le1\) and \(m_d\le1\).

Start at \(s_0=b\) and use \(s_j=\max(r,\lceil s_{j-1}/2\rceil)\) until reaching \(r\). Observe the initial group of Sections 3–4 and then only at \(j\ge1\) the independent linear outputs
\[
               Y_j=\mathcal M_{s_j}u+\sigma_j G_j,\qquad
                               \sigma_j=s_j/\sqrt{K_Ft}.
\]
At \(r=b\) there are no such additional outputs. These are the normalized linear box sums of YM-R356 (13), with norm at most one and \(d_j\le C V_{\rm sp}b/s_j^4\) rows. Hence \(\sum_{j\ge1}d_j\le C V_{\rm sp} b/r^4\) by geometric summation, allowing a shorter final step. Use the identical channel under both laws in (20). All fresh noises are independent given \(u\) and the fixed data, and independent of the label given those quantities.

Here are the details of the prediction bound with the discrete first outputs. Write \(P,Q\) for the laws of the whole output list \(Y\) under \(\nu,\omega\). By data processing \(D_{\rm KL}(P\Vert Q)\le-\log P_d\). Given all outputs before \(j\), including the full initial group, let \(\bar u_j\) be the comparison conditional mean. Put \(Z_j=\sigma_j^{-1}(Y_j-\mathcal M_{s_j}\bar u_j)\). These are functions of the outputs through stage \(j\). Every allowed initial pattern has positive likelihood at every \(u\in\Omega\), so comparison predictions are available on true histories. By Section 3 the preceding comparison posterior has curvature at least \(c't/s_{j-1}^2\). The linear tilt variance bound of YM-R343 (20) yields
\[
          \log\mathbb E_Q(e^{\langle z,Z_j\rangle}\mid Y_{<j})
            \le \tfrac12 |z|^2+
               \frac{\|\mathcal M_{s_j}^*z\|^2}
                    {2\sigma_j^2(c't/s_{j-1}^2)}
            \le C |z|^2 .
\]
The ratio \(s_{j-1}/s_j\) is at most two. Integrate the exponential bound against \(z=\sqrt{2a}\,G\) with independent standard Gaussian \(G\) in \(d_j\) coordinates, for small fixed \(a>0\). This gives \(\mathbb E_Q(e^{a|Z_j|^2}\mid Y_{<j})\le e^{C'd_j}\). Iterate from the last stage backward, then use the entropy inequality for \(P\) relative to \(Q\), giving
\[
               \mathbb E_P\sum_{j\ge1}|Z_j|^2
                            \le C\left(-\log P_d+\sum_{j\ge1} d_j\right).
\]
At each refinement compare the true Gaussian channel given \(u\) with the Gaussian of the predicted mean and the **same** covariance. The averaged conditional label information is at most half of \(\mathbb E_P|Z_j|^2-d_j\), by independence of the fresh noise and the divergence comparison in YM-R343 Section 4. The initial outputs enter this step only in the previous posterior. Thus the divergence in (20) is paid once. Averaging over the caps and records costs at most \(H(D\mid\mathcal C_b)\) for that term. Together with (7), (18)–(19) this gives
\[
               I(A:Y\mid\mathcal C_b,D)
                              \le C\left(\log t+V_{\rm sp}b/r^4\right).
                                                                         \tag{21}
\]

The final comparison posterior has curvature at least \(c't/r^2\). Let \(l_y(u)\) be the joint output likelihood relative to counting measure in the discrete indices of (15) and Lebesgue measure in the Gaussian outputs. For fixed caps and \(d,y\), the reference law is proportional to \(l_y\gamma_d\), and the actual law for label \(a\) is proportional to \(p_d\widehat f_a l_y\gamma_d\). Interior gauge variables have the same Haar law in both, since all sampled functions and the integrated likelihood are invariant under these gauges. Applying the convex-domain log-Sobolev estimate of YM-R343 (23) gives
\[
              I(A:\mathcal I\mid\mathcal C_b,D,Y)
                     \le C\frac{r^2}{t}
                         \left(\bar E+
                             \int\sum_d|d_{\mathcal I}s_d|^2d\mu\right).
                                                                         \tag{22}
\]
In the information, \(\mathcal I\) denotes the free field. To see the cancellation, bound the conditional mutual information by the label-weighted divergences to the reference. For each label the square root of the density ratio is proportional to \(s_d\sqrt{\widehat f_a}\). The prefactors in its gradient square cancel against the actual joint output and label weights \(\pi_a\int p_d\widehat f_a l_y\,d\gamma_d\) and reference normalization. Integrating \(l_y(u)\) over all outputs yields one. Return to the free metric via the bounded differential of \(q(u_i)V_i\) at the fixed representative, and sum using \(\sum_a\pi_a\widehat f_a=1\), \(\sum_d s_d^2=1\) and strict coverage as in YM-R335 (19)–(20). At a zero of the smooth nonnegative amplitude its derivative vanishes. There is no derivative charge for the nonlinear likelihood in (15), which is present in both measures throughout this argument.

Since \(X_0\) is in the free field in original labels, first adjoin \(\mathcal C_b\) to the label for an upper bound and then adjoin \(D,Y\) to the conditioned free field. The resulting chain rule gives
\[
     I(A:X_0)\le I(X_0:\mathcal C_b)+H(D\mid\mathcal C_b)
                    +I(A:Y\mid\mathcal C_b,D)
                    +I(A:\mathcal I\mid\mathcal C_b,D,Y).
\]
Equations (7), (21), (22) and \(b^{-3}\le b/r^4\) prove (2).

### 6. The cap term and admissible energy parameter

Use \(K(b;m,t)=2g(b,2m,2m,2m)-g(2b,2m,2m,2m)\) with \(g\) the log of the ordinary Wilson integral at the same coupling. YM-R318 (22) and YM-R370 (4) give
\[
               I(X_0:\mathcal C_b)\le2K(b;m,t)
                                \le C(\log t+V_{\rm sp}/b^3).
\]
The slab in (1) fits the ring, and the short-box hypotheses are taken at the required scales, including \(4b\) for YM-R381. Substitution in (2) proves (3) because the coefficient on \(\bar E\) after subtraction is nonpositive whenever \(\theta\ge C_1 r^2/t\).

To see (4) take
\[
       d_*=\min\{c_0\sqrt t,\sqrt{\theta t/C_1},m/(100 L_0)\},
                      \qquad b=r=\lfloor d_*\rfloor .
\]
In the range displayed in (4), \(d_*\ge2\sqrt{\log t}\) for all sufficiently large \(t\). Thus \(b\ge d_*/2\) satisfies (1) and \(C_1 b^2/t\le\theta\). Since \(V_{\rm sp}/m^3=8\), the circumferential contribution to \(V_{\rm sp}/b^3\) costs at most a fixed constant, absorbed in \(\log t\). The other two terms give \(C V_{\rm sp}[t\min\{\theta,1\}]^{-3/2}\). This proves (4).

## Not done / not checked

GAP: Independent review is needed for the prediction law of YM-R381, its stationary comparison and pressure inputs, the underlying slab construction and the curvature estimate (14)–(17). The new saving concerns the first observation's entropy at fixed energy scale. There is still a single log price, and at physical mesh growth the total upper bound can diverge. This gives neither a bound on the larger compressed heat log return nor a physical seed, continuum construction or mass gap.

## Resume here

Check (8) with the inverse top change and the original cap frames, then the use of just one good spatial patch in (12). Check both derivatives of the lattice likelihood including the normalization and the choice of \(\delta\) after \(K\). Finally verify that the actual estimate is used only after dropping the success indicator in (19) and that the same output channel is retained through (22).
