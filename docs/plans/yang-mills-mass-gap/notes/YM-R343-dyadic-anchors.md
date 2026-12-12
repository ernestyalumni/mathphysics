# YM-R343 | Predicting the anchors and refining the slab observations

## Result

Use the ordinary fundamental \(SU(2)\) Wilson probability \(\mu\), coupling \(t\), even time period \(m\), spatial periods \(2m\), and volume \(V_{\rm sp}=(2m)^3\). Write \(X_j\) for the spatial field at time \(j\) and \(\mathcal C_b=(X_{-b},X_b)\). Let \(A\) be a finite label with positive priors \(\pi_a\) and smooth positive gauge-invariant likelihoods \(f_a\) of unit integral and pointwise mean \(\sum_a\pi_a f_a=1\). Use nats and the original unit round metric on all links, with
\[
     \bar E=\sum_a\pi_a\int |d\sqrt{f_a}|^2d\mu,\qquad
     \Gamma(\theta)=\sup\{I(A:X_0)-\theta\bar E\}.
\]

For integer scales \(2\le r\le b\le R\), take
\[
                  m\ge100 L R,\qquad t\ge A_0 R^3\log(2R)             \tag{1}
\]
with sufficiently large absolute constants, \(L\) fixed first as in YM-R336. The proposed bound is
\[
 \boxed{\displaystyle
     I(A:X_0)\le I(X_0:\mathcal C_b)+
       C V_{\rm sp}\left(\frac{\log t}{R^3}+\frac b{r^4}\right)
                                      +C\frac{r^2}{t}\bar E .}         \tag{2}
\]
The time radius is \(b\), the spatial patch scale is \(R\), and the finest observation scale is \(r\). Two useful choices follow.

* With \(r=b,\ R=\lceil b(\log t)^{1/3}\rceil\) under (1),
\[
           I(A:X_0)\le I(X_0:\mathcal C_b)
                               +C V_{\rm sp}/b^3+C(b^2/t)\bar E.      \tag{3}
\]
For this choice the temperature requirement in (1) follows from \(t\ge A_1 b^3(\log t)^2\) at large \(t\), for sufficiently large \(A_1\). The circumference still has to accommodate \(R\). This removes the entropy logarithm from the conditional cost for every fixed \(b=\lfloor t^a\rfloor,\ 0<a<1/3\), subject to that circumference.

* Taking \(R=b\) and \(r=\lfloor b/(\log t)^{1/4}\rfloor\ge2\), the same order of total cost as YM-R335 (3) applies with the following energy coefficient
\[
         \Gamma(\theta)\le2K(b;m,t)+C V_{\rm sp}\log t/b^3,
               \qquad\theta\ge C_0 b^2/(t\sqrt{\log t}) .            \tag{4}
\]
Here \(K(b;m,t)\) is twice the log periodic Wilson partition function at time \(b\) less the log at \(2b\), both with the original spatial periods and the same coupling. Conditional on YM-R327 (2) one can take \(b=\lfloor t^a\rfloor,\ 0<a<1/3\) fixed, to obtain \(\Gamma(\theta)/V_{\rm sp}\le C_a t^{-3a}\log t\) at \(\theta\ge C_0 t^{2a-1}/\sqrt{\log t}\) for large \(t\) under the circumference condition.

The cap price \(I(X_0:\mathcal C_b)\) remains in (3). That equation alone gives no improvement in a separately supplied upper bound for the cap price.

## Labels

**conjectured**. Paper extension using the rectangle tail YM-R330 (1), the chart and price calculation YM-R336, and the record and posterior comparison YM-R335. Section 1 changes the boundary estimate needed for a patch wider than the time slab. Section 2 predicts neighboring anchors with cap paths. Sections 3–4 use a single change-of-law cost for the entire list of noisy outputs. No simulation or formal replay.

## Evidence

### 1. A common convex chart for all observation scales

Use \(H=2b\) time crossings and the free slab \(\mathcal B\) of YM-R335 including all interior spatial links and all temporal links between the two fixed caps. The definitions of \(D_V,\mathscr L_V\), the chart \(q(u_i)V_i\), and the gauges identity at both caps are those of YM-R336. Here \(V_i\) is a link background, distinct from the spatial volume. Replace the scalar norm in YM-R336 (1) by
\[
      N_R(\phi)=\sum_{i=(x,y)\ {\rm free}}|\phi_x-\phi_y|^2
                                  +R^{-2}\sum_x|\phi_x|^2 .
\]
Use the corresponding convex domain \(\Omega\subset\mathscr L_V\) with
\[
                    \sum_i |u_i|^2(\phi_x^2+\phi_y^2)
                             \le\epsilon^2 N_R(\phi)                 \tag{5}
\]
for every scalar \(\phi\) with unrestricted endpoint values. Take \(R\eta\le c_*\), decreasing \(c_*,\epsilon\) as necessary. The chart, injectivity and Jacobian Hessian bound apply since \(N_R\le N_b\). The coverage also applies. Indeed the weighted test in YM-R336 Section 3.2 gives, **before** the last comparison to its scalar norm,
\[
 \sum_i |u_i|^2(\phi_x^2+\phi_y^2)
       \le C(b\eta)^2\|d\phi\|^2+C\eta^2\|\phi\|^2
       \le C(R\eta)^2 N_R(\phi).
\]
The first inequality uses the gauge estimate at the actual height \(H\). Thus a representative within \(2\eta\) on all free links is covered strictly inside (5), as before.

Use the spatial patches, weights \(\chi_P\), exceptions \(\mathcal F\) and cap test of YM-R336 Section 4 at spacings in \([L R,2 L R]\). The number of time levels remains unchanged. The good-patch frames \(\omega^P\) obey its (11) with threshold \(\eta\). Write \(\alpha^P\) for the corresponding rotated and localized variation and \(E_*=\sum_{P\ {\rm good}}\mathcal E(\alpha^P)\), with \(\mathcal E\) the sum of all squared first differences described in YM-R336 Section 5.

For this geometry the localized estimate preceding the use of any means is
\[
 \begin{aligned}
       \nabla^2 S_V(u)[\alpha,\alpha]\ \ge\
           c E_* - C\|\alpha_{\mathcal F}\|^2
          - C R^{-2}(\epsilon+R\eta+R^2\eta^2+L^{-2})\|\alpha\|^2.
 \end{aligned}                                                       \tag{6}
\]
To verify this, keep the exact slab identity YM-R336 (13) with height \(H\). The divergence and partition errors of (15) and (19) there use spatial slopes \(C/(LR)\). The weighted estimate of its (17) now uses \(C(\epsilon+R\eta)^2(\mathcal E(a)+R^{-2}\|a\|^2)\) on any localized test \(a\). Indeed apply (5) to the scalar component lengths, extending the temporal component by copying its last value to the top as before. The interior summation by parts in the price Hessian is unchanged, with the new scalar norm. The replacements at exceptional edges and the contribution of failed patches cost \(C\|\alpha_{\mathcal F}\|^2\) by bounded incidence and the partition of squares.

One change is necessary at the two time boundaries. In YM-R336 (18) the endpoint term on a temporal square has a fixed spatial link coefficient of size at most \(C\eta\) in the rotated comparison. Its factor \(\mathcal B_f(a,a)\) is the second variation at the identity of that face product. The spatial variation on one side of the face is zero at the cap. If the other spatial variation vanishes and the two temporal variations coincide, the varying product is identity, by \(q(s z)q(s z)^{-1}=1\) up to orientation. Thus the quadratic expression vanishes on that linear subspace. Subtracting the value there and using its bounded bilinear coefficients gives
\[
          |\mathcal B_f(a,a)|\le C\left(\sum_{i\in f}|a_i|\right)
             \left(|a_{{\rm sp},j+1}-a_{{\rm sp},j}|
                        +|a_{{\rm time},x}-a_{{\rm time},y}|\right),
\]
where the second difference is across the spatial edge at the same crossing. A cap value in the first difference is zero. Summing the two boundary contributions therefore costs
\[
      C\eta\|a\|\sqrt{\mathcal E(a)}
             \le C R\eta\,(\mathcal E(a)+R^{-2}\|a\|^2).
\]
This avoids the factor \(R/b\) that a direct use of the earlier time trace estimate would introduce. The stated replacements in YM-R336 (20) now prove (6).

#### 1.1. Means at each scale

For each integer \(s\in[r,R]\), partition the spatial circles into intervals with lengths in \([s,2s]\). For each orientation \(\mu\) partition its time levels into consecutive intervals with counts in \([s,2s]\), using one interval when fewer than \(s\) levels are present. The temporal orientation has \(H\) levels. Each spatial orientation has \(H+1\), with both caps padded by zero variation. Let \(B\) run over the resulting spacetime boxes for that orientation. Record the linear map
\[
           (\mathcal M_s\alpha)_{P,\mu,B}
                    =|B|^{-1/2}\sum_{x\in B}\alpha^P_{\mu,x}          \tag{7}
\]
for each good patch meeting the spatial part of \(B\) in the nonzero support of its weight. Include all three real components. Here the only use of a given \(s\) is to define a family of means on the **same** chart. Neither the background nor the exceptional set changes with \(s\).

Then \(\|\mathcal M_s\|\le1\), by Cauchy, disjoint boxes and the partition of squares. The row count \(d_s\) and the variance bounds are
\[
 \begin{aligned}
     d_s&\le C V_{\rm sp}s^{-3}(1+b/s),\\
     \|\alpha\|^2
        &\le C s^2 E_*+\|\mathcal M_s\alpha\|^2+\|\alpha_{\mathcal F}\|^2 .
 \end{aligned}                                                       \tag{8}
\]
The spatial box count is \(O(V_{\rm sp}/s^3)\), with each box meeting at most a bounded number of patch supports since \(s\le R\). The time interval count is \(O(1+b/s)\). For the second inequality apply the ordinary product variance bound on these boxes of side counts at most \(2s\), retaining their normalized means. It follows from the one-dimensional bound by summation along intervals and variance tensorization. The omitted squares of the failed patches are in the last term.

Use (8) in (6) and take the small constants so \(C(\epsilon+R\eta+R^2\eta^2+L^{-2})\) can be absorbed even for \(s=R\). Since \(s\le R\), this gives for each scale
\[
     \nabla^2 S_V[\alpha,\alpha]\ge
       c s^{-2}\|\alpha\|^2-C\|\alpha_{\mathcal F}\|^2
                                 -C s^{-2}\|\mathcal M_s\alpha\|^2 . \tag{9}
\]
All constants are independent of the scale and of the number of levels used.

### 2. Predicting the fine-grid anchor symbols

Use the same two-stage finite record \(D\) as in YM-R335 Sections 1–2 with anchor spacings in \([b,2b]\). In place of its (7) set
\[
          \eta=\epsilon_0/R,\qquad
                 \rho=\lambda\eta,\qquad \delta=\lambda b\eta .      \tag{10}
\]
First take \(\epsilon_0\) sufficiently small for Section 1, then \(\lambda>0\) small. In each group partition use the separated chord nets of YM-R335 (8) and their smooth nonnegative amplitudes. The anchor at \(p\) samples a center \(c_p\) within chord \(\delta\) of its true full temporal product \(g_p\). The cap interpolation from the coarse values \(c_p\) and the smooth cutoff of the residual log are held as in that paper. On each free link use the default repeated-bottom background or an exceptional center within \(\eta\), with the transition from default beginning at chord \(\eta\) and ending at \(2\eta\). Thus a record of positive conditional probability still has a representative within \(2\eta\) of its background.

For any specified link or coarse patch take the deterministic list of YM-R335 Section 3.1 in a spatial box of maximum radius \(16 L R\) about its base or coarse vertex, through the time slab. This list contains width-one vertical rectangles of lengths through \(2b\) and spatial cap rectangles of lengths through \(6 L R\), with at most \(C_L R^4\) entries. Their lengths are within their respective periods by (1). With \(A_0\) sufficiently large their chords are all at most \(\rho\) except on a set of stationary probability at most \(C t^{-30}\), by YM-R330 (1). Indeed \(t\rho^2/(8\ell)\ge c_{\lambda,\epsilon_0,L} t/R^3\) for each length \(\ell\), and \(t/(R^3\log t)\) is uniformly as large as required by increasing \(A_0\) in (1), using the monotonicity of \(t/\log t\).

The geometry of YM-R335 (10) uses anchor slopes \(C/b\), anchor path lengths \(C b\) and height \(2b\). All three still agree. Hence the transformed default link error is at most \(C(\rho+\delta/b)\le\eta\) on each witness, uniformly over the supported anchor choices. The top error has the same bound. The coarse lower-cap test uses ordered paths on boxes of side at most \(5 L R\), and needs at most two signed straight cap rectangles to sort the final step. Thus it also succeeds on its respective witness. Failed patches have volume at most \(C_L R^3 b\) and number at most \(C V_{\rm sp}/(L R)^3\). The exception count and the entropy of the second-stage symbols are consequently bounded by
\[
  \mathbb E|\mathcal F|\le C V_{\rm sp} b t^{-30},\qquad
  H(D_{\rm links}\mid \mathcal C_b,D_{\rm anchors})
                          \le C V_{\rm sp} b t^{-30}\log t .         \tag{11}
\]
The second inequality uses the binary entropy bound for each rare nondefault outcome plus its probability times the log of an alphabet of size \(O(\eta^{-3})\).

The key cost reduction for the first stage uses the anchor alphabet **conditionally**. Order the anchor grid by a deterministic rooted spanning tree with nearest grid neighbors as parent and child. For a new anchor \(p\) and its parent \(p'\) let \(U^\pm_{p'p}\) be the two straight cap products between them. Predict \(c_p\) by
\[
                          z_p=(U^-_{p'p})^{-1} c_{p'} U^+_{p'p}.
\]
The predictor is a function of the caps and the previously disclosed symbols. On the relevant local witness for this deterministic neighbor pair, each single-step transport error of the true endpoint product is at most \(\rho\) by a vertical rectangle. There are at most \(2b\) steps. Thus
\[
                      |c_p-z_p|\le 2\delta+2b\rho=4\delta .          \tag{12}
\]
This event holds except on a set of unconditional probability at most \(Ct^{-30}\) per pair. Given any predicted point, the number of net centers within \(4\delta\) is bounded absolutely by separation \(\delta/4\) and the three-dimensional small-ball volumes. Introduce the indicator of (12) only as an auxiliary variable for this entropy bound. The record \(D\), its probabilities \(p_d\) and their smooth amplitudes \(s_d\) are unchanged. Account for the single bit, then on success use this bounded list and on failure the full alphabet of size \(O(\delta^{-3})\). Conditional entropy of each new symbol averaged over the history is at most \(C+C t^{-30}\log t\). In particular no uniform success probability after observing the history is assumed. The root alone costs \(C(1+\log(R/b))\), bounded by \(C V_{\rm sp}/b^3\) since \(m\ge100 L R\). Combining with (11) gives
\[
                          H(D\mid\mathcal C_b)\le C V_{\rm sp}/b^3 .
                                                                         \tag{13}
\]

Write \(p_d\) for each record probability given the stationary field and \(s_d=\sqrt{p_d}\) for the smooth nonnegative amplitude. The original free-link derivative estimate YM-R335 (12) gives
\[
      \int\sum_d|d_{\mathcal B}s_d|^2 d\mu
        \le C\frac{V_{\rm sp}}{b^3}\frac{b}{\delta^2}
                           + C V_{\rm sp} b\,\frac{b}{\eta^2}t^{-30}.
\]
The derivative counts normalized squared amplitudes. Predicting the symbols changes only their entropy estimate, leaving the draw kernel unchanged. With (10), \(r\le b\le R\), (1) and \(r^2R^2/(bt)\le R^3/t\), we conclude
\[
             \frac{r^2}{t}\int\sum_d|d_{\mathcal B}s_d|^2d\mu
                                       \le C V_{\rm sp}/b^3 .       \tag{14}
\]

### 3. The prediction law and the observations

At fixed caps and discrete record \(d\), use the unweighted prior chart measure \(\gamma_d\) of YM-R335 Section 6. It is the original slab probability given the caps, restricted to the chart built for \(d\), expressed in \(u\) with the gauge variable integrated out. Its mass \(m_d\) is at most one. Put \(P_d=\Pr(D=d\mid\mathcal C_b)\), so that \(P_d=\gamma_d(p_d)\) by coverage from Section 1. For each record of positive conditional probability, before any Gaussian observations let
\[
                    \nu=\frac{p_d\gamma_d}{P_d},\qquad
                    \omega=\frac{\gamma_d}{m_d}.
\]
These are respectively the true and the comparison laws of the chart coordinate. By \(0\le p_d\le1\) and \(P_d\le m_d\le1\),
\[
         D_{\rm KL}(\nu\Vert\omega)
             =\mathbb E_\nu\log(p_d m_d/P_d)
                               \le -\log P_d .                      \tag{15}
\]
Here and below the comparison law for each \(d\) is built at its own fixed caps and background. It need not be the posterior of that record in any other model.

Choose \(s_0=R\), and until reaching \(r\) set \(s_{j+1}=\max(r,\lceil s_j/2\rceil)\). Stop at \(s_J=r\). Adjacent ratios satisfy \(s_{j-1}/s_j\le2\), and
\[
                  \sum_{j=0}^J d_{s_j}
                         \le C V_{\rm sp}(r^{-3}+b/r^4)
                         \le C V_{\rm sp} b/r^4                     \tag{16}
\]
by (8) and the geometric sum (the last step may be shorter). Define
\[
 \begin{aligned}
         Y_{\mathcal F}&=u_{\mathcal F}+(K_0t)^{-1/2}N_{\mathcal F},\\
         Y_j&=\mathcal M_{s_j}u+\sigma_j N_j,\qquad
                         \sigma_j=s_j/\sqrt{K_0t}\quad(0\le j\le J).
 \end{aligned}                                                       \tag{17}
\]
Use independent standard real noises and a fixed sufficiently large \(K_0\). Conditional on caps and record the dimensions and matrices are deterministic. Both laws use this same channel. Conditional on \(u\) and the earlier outputs, each new noise still has covariance \(\sigma_j^2 I\) and is independent of \(u\) and the label. At each stage under either law the output covariance given the past is at least \(\sigma_j^2 I\succeq r^2/(K_0t)I\), since the covariance of the conditional signal adds a positive semidefinite matrix. The exceptional output uses the separate lower bound \(I/(K_0t)\). The whole list given \(u\) has block-diagonal noise covariance. Repeated or dependent linear rows cause no degeneracy of the output densities.

Under the **actual** law, the initial group \(Y_{\mathcal F},Y_0\) costs
\[
       I(A:Y_{\mathcal F},Y_0\mid\mathcal C_b,D)
                            \le C V_{\rm sp} R^{-3}\log t .          \tag{18}
\]
Indeed the input coordinates are uniformly bounded on (5), and the normalized box means at scale \(R\) are at most \(C R^2\) in absolute value by their row lengths. With noise variance \(R^2/(K_0t)\), the per-row information is at most \(\tfrac12\log(1+C K_0tR^2)=O(\log t)\) by (1). The exceptional coordinates likewise cost \(O(\log t)\) per row, with their count averaged over the actual record. Apply the scalar Gaussian information bound using the stated noise variances, subadditivity and the first count in (11) as in YM-R335 (17). Every scalar costs at most \(C\log t\) and \(d_R\le C V_{\rm sp}/R^3\).

Under the **comparison** law, after these initial observations and any further observations through level \(j\), the posterior potential, up to a constant, is
\[
 t S_V(u)-\log J_V(u)+\tfrac12 K_0 t \|u_{\mathcal F}-y_{\mathcal F}\|^2
                   +\sum_{k=0}^j
                            \frac{\|\mathcal M_{s_k}u-y_k\|^2}{2\sigma_k^2}
                                                             \quad(u\in\Omega).
\]
The terms from the exceptional observation and the most recent level restore curvature \(c t/s_j^2\) by (9) and the bounded Jacobian Hessian of YM-R336 (3). Here \(t\ge A R^2\) follows from (1). The other squares are convex. The bound holds at **every** output history. It makes no assertion about the curvature of the true posterior, which includes the extra factor \(p_d\).

### 4. One comparison cost for all finer outputs

Keep the caps and positive-probability record fixed. Write \(P,Q\) for the laws of the whole observation list \(Y=(Y_{\mathcal F},Y_0,\ldots,Y_J)\) induced by \(\nu,\omega\) respectively. By data processing and (15),
\[
                             D_{\rm KL}(P\Vert Q)\le-\log P_d .      \tag{19}
\]
For \(j\ge1\) let \(Y_{<j}=(Y_{\mathcal F},Y_0,\ldots,Y_{j-1})\) and use the comparison predictor
\[
    \bar u_j(Y_{<j})=\mathbb E_\omega[u\mid Y_{<j}],\qquad
              Z_j=\sigma_j^{-1}(Y_j-\mathcal M_{s_j}\bar u_j(Y_{<j})).
\]
Each \(Z_j\) is a function of the outputs through step \(j\), even on a history generated from the true law. The reference observation densities are positive.

For a comparison posterior with potential curvature \(\kappa I\) on \(\Omega\), any centered linear form has log moment generating function bounded by the squared norm of its coefficient divided by \(2\kappa\). Indeed every linear tilt has the same curvature, so the second derivative of the log integral is bounded by the Neumann variance inequality. Integrate twice after centering. The convex-domain variance inequality applies by smooth convex approximation as in YM-R318 (20). In particular for every deterministic vector \(z\) of the output dimension,
\[
 \begin{aligned}
    \log\mathbb E_Q[e^{\langle z,Z_j\rangle}\mid Y_{<j}]
       &\le \tfrac12\|z\|^2+
              \frac{\|\mathcal M_{s_j}^*z\|^2}
                   {2\sigma_j^2(c t/s_{j-1}^2)}
        \le C_1\|z\|^2 .                                              \tag{20}
 \end{aligned}
\]
The first term is from the new independent Gaussian noise. The other term uses the previous curvature, \(\|\mathcal M_{s_j}\|\le1\) and \(s_{j-1}/s_j\le2\). In particular the right side does not increase with the number of stages.

Average (20) in exponential form over \(z=\sqrt{2a}\,G\) with \(G\) a standard Gaussian of dimension \(d_{s_j}\) independent of the observations. For fixed sufficiently small \(a>0\),
\[
        \mathbb E_Q[e^{a\|Z_j\|^2}\mid Y_{<j}]
              \le(1-4a C_1)^{-d_{s_j}/2}\le e^{C_2 d_{s_j}} .
\]
Each exponent here depends only on the **outputs** up to its stage. This permits iteration. Conditioning successively from the last stage backward gives
\[
               \log\mathbb E_Q\exp\!\left(a\sum_{j=1}^J\|Z_j\|^2\right)
                                      \le C_2\sum_{j=1}^J d_{s_j}.
\]
Apply the entropy inequality \(\mathbb E_P h\le D_{\rm KL}(P\Vert Q)+\log\mathbb E_Q e^h\), which follows by Jensen with the likelihood ratio. By (19),
\[
                \mathbb E_P\sum_{j=1}^J\|Z_j\|^2
                   \le C\left(-\log P_d+\sum_{j=1}^J d_{s_j}\right).  \tag{21}
\]
There is one cost for the record and no product of that cost by \(J\).

For the true information at stage \(j\) condition on the true output history. By the independent noise construction this label information is at most that of \(u\). Upper-bound the latter by the mean divergence of the Gaussian channel given \(u\) to the Gaussian of mean \(\mathcal M_{s_j}\bar u_j(Y_{<j})\) and the **same noise covariance** \(\sigma_j^2 I\). This comparison holds for any chosen predictor because subtracting the divergence of the true output law to that predictor gives the exact input information. The mean upper bound, after averaging the history, is
\[
         \frac1{2\sigma_j^2}\mathbb E_\nu
                 \|\mathcal M_{s_j}(u-\bar u_j(Y_{<j}))\|^2
                   =\tfrac12\big(\mathbb E_P\|Z_j\|^2-d_{s_j}\big).
\]
The equality uses independence of the fresh noise, even though the reference predictor need not be the actual posterior mean. Sum by the chain rule and average (21) over the true caps and record. By (13) and (16),
\[
       I(A:Y_1,\ldots,Y_J\mid\mathcal C_b,D,Y_{\mathcal F},Y_0)
                                      \le C V_{\rm sp} b/r^4 .       \tag{22}
\]
For \(J=0\) the refinement term is zero. Neither independence of the successive \(Z_j\)'s nor Gaussianity of the underlying field was used.

### 5. Residual information and the capacity

After all observations the comparison posterior has Hessian bounded below by \(ct/r^2\). At fixed caps, record and observations, the true label-conditioned likelihood relative to that posterior is proportional to \(s_d^2\widehat f_a\), with \(\widehat f_a\) the exterior average in YM-R335 (5). Applying the same convex-domain log-Sobolev and posterior integration as in YM-R335 (19)–(20) yields
\[
 \begin{aligned}
     I(A:\mathcal B\mid\mathcal C_b,D,Y)
        &\le C\frac{r^2}{t}\left(
                   \bar E+\int\sum_d|d_{\mathcal B}s_d|^2d\mu\right)\\
        &\le C\frac{r^2}{t}\bar E+C V_{\rm sp}/b^3 .                 \tag{23}
 \end{aligned}
\]
To verify the dependence, write \(l_y(u)\) for the normalized joint noise density in (17) given \(u\). The posterior reference is \(l_y\gamma_d\) normalized and the actual density of the specified \(d,y\) at fixed caps is \(\int s_d^2 l_y\,d\gamma_d\). The label posterior weights are proportional to \(\pi_a\int s_d^2\widehat f_a l_y\,d\gamma_d\). Averaging the label divergences to the reference and applying the log-Sobolev inequality cancels these normalizations against the observation density. The gradients act only on \(s_d\sqrt{\widehat f_a}\). Integrating out \(l_y\) gives one, and returning to the original free-link metric costs a constant by YM-R335 (15). Sum over the record with \(\sum_d s_d^2=1\) and over the label with \(\sum_a\pi_a\widehat f_a=1\), then use (14). This argument pays a single energy at the finest scale. The output likelihoods used as the reference penalties are present in the true law at all levels.

Insert (13), (18), (22) and (23) into the chain rule YM-R335 (6). Since \(r\le b\), one has \(b^{-3}\le b/r^4\), proving (2). The two choices in the Result give (3) and (4), using \(I(X_0:\mathcal C_b)\le2 K(b;m,t)\) from YM-R318 (22) for the latter. For (3), \(R^3\le C b^3\log t\) and \(\log(2R)\le C\log t\) under the displayed sufficient condition. For (4), the stated integer lower cutoff gives \(r\ge b/(2(\log t)^{1/4})\).

## Not done / not checked

GAP: This draft and its slab and rectangle inputs require independent review. The prediction argument reduces the information cost of the auxiliary observations. It does not prove that the unchanged cap term in (3) is \(O(V_{\rm sp}/b^3)\). The separate periodic comparison in (4) remains conditional. No bound on the larger compressed heat log return, no small total information estimate at physical scales, and no continuum seed or mass gap follow.

## Resume here

Check the cancellation in the endpoint quadratic in Section 1, the history-dependent predictor in (12), and the use of the single output divergence in (19)–(21). The corner case \(r=b=R\) has just the initial group, and (2) then retains its original logarithmic cost. Lower energy with \(r\ll b\) still costs the number of spacetime boxes in (16). Further reducing that cost would require a comparison specialized to the central observation.
