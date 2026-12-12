# YM-R232 | Removing the selected spins from the entropy test at running coupling

## Result

Integrate the parity matching of the four-dimensional Wilson field directly in the maximizing ensembles of YM-R227. At the required separations the optimizing likelihoods change by a factor of at most two along any single link with all other links fixed, even at \(t\sim a\log M\). Thus ordinary one-spin variance estimates suffice for the conditional entropy. Differentiating the integration still costs energy. We give a residual form with explicit local coefficients and no additive entropy charge for the eliminated spins.

The result is an absolute strip test using one **residual** law and a weighted energy on its remaining links. A residual coordinate has weight at least \(1/(1+108t^2)\) everywhere and at least \(1/69\) unless a neighboring staple sum is small. For any given set of residual links the probability that all their weights fall below \(1/69\) is bounded by an exponentially small factor per link as \(t\) grows on the specified tori. The bound (6) is below one for nonempty sets when \(3\gamma t>6C+18\log 6\). The estimate uses the original Wilson distribution. A probability bound alone does not remove the weights in the required functional estimate.

## Labels

**conjectured**. Paper calculation. The main inputs are the pointwise occurrence and score bound of YM-R216 Section 6, the exact-mean optimization and transfer comparison of YM-R227, the matching and tilted covariance of YM-R190, the growing one-spin gap of YM-R201, and the joint exponential moment of YM-R174. The earlier matching and one-spin results are discussed in YM-R211. The mean-constrained entropy quantity is defined below independently of the dual characterization in YM-R233. No measurements or formal replay.

## Evidence

### 1. Residual field and energy

Use periodic sides \(m,2m,2m,2m\) with \(m\ge8\) even and the usual normalized Haar law on \(SU(2)\) links weighted by \(\exp(-t\sum_p c_p)\), \(c_p=1-\operatorname{ReTr}U_p/2\), \(t>0\). Call this probability \(\mu\). Use the perfect matching of the binary cube in YM-R190 Section 3. Select a positive link if it projects onto one of its matched edges. Every plaquette contains one selected link. Write \(x\) for all residual links, \(y_e\) for the selected links, \(\rho\) for the marginal of \(x\), and \(\nu_x\) for the conditional law of the selected variables. Thus
\[
 \begin{split}
    d\nu_x&=\prod_e e^{t y_e\cdot w_e(x)}\,d\sigma(y_e)/j(r_e),
    & d\rho&\ \propto\prod_e j(r_e)\prod_a d\sigma(x_a),\\
    w_e&=\sum_{i=1}^6 p_{e,i},\qquad r_e=t|w_e|,\qquad
    & j(r)&=\int_{S^3}e^{r y_1}d\sigma(y).
 \end{split}
\]
Here \(\sigma\) is probability Haar on the unit round three-sphere, and \(p_{e,i}\) are the six oriented three-link transports across the faces containing \(e\). All calculations use the original site gauges. No periodic line is fixed to identity.

For \(r>0\) let \(s(r)=(\log j)'(r)/r\), \(s(0)=1/4\), and set
\[
           g_0(r)=\sqrt{1+r^2/2},\qquad
           A_e=2t^2 s(r_e)/g_0(r_e).
\]
Both are smooth as functions of the vector tilt, including at zero. By YM-R190 Section 3 the covariance matrix of a tilted spin is bounded by \(s(r)I\), with \(s(r)\le1/4\) and \(s(r)\le1/r\) for \(r>0\). By YM-R201 (5)–(6) its positive gap is at least \(g_0(r)\), since \(g_0(r)\le1+r/\sqrt2\le5/4+\sqrt{35}\,r/8\). We use this convenient smooth lower bound also at small \(r\).

Define a positive operator \(W\) and scalars \(B_a\) on residual coordinates by
\[
          W=\left(I+2\sum_e A_e (dw_e)^*dw_e\right)^{-1},\qquad
          B_a=\left(1+36\sum_{e:\,a\in\mathcal R_e} A_e\right)^{-1}, \tag{1}
\]
where \(\mathcal R_e\) is the set of 18 residual links in the six routes at \(e\). The derivative \(dw_e\) maps residual tangent vectors to the ambient real quaternion space. The positive forms are
\[
       E_W(f)=\int\langle df,Wdf\rangle d\rho,\qquad
       E_B(f)=\int\sum_a B_a|\nabla_a f|^2d\rho .
\]
We identify tangent and cotangent by the product metric. For each \(e\), \(|dw_e[v]|^2\le18\sum_{a\in\mathcal R_e}|v_a|^2\) by the product rule and Cauchy–Schwarz, also for reversed links. Thus \(E_B\le E_W\) by inversion. Both forms are invariant, since each route transforms by the same two endpoint rotations as its selected link.

For \(\theta>0\) let \(\Gamma_{\rho,W}(\theta)\) be the supremum of
\[
          \sum_i\pi_i\big[\operatorname{Ent}_\rho(g_i)
                                    -\theta E_W(\sqrt{g_i})\big]      \tag{2}
\]
over finite positive priors of sum one and smooth positive invariant densities \(g_i\) of \(\rho\)-mean one with \(\sum_i\pi_i g_i=1\) pointwise. Define \(\Gamma_{\rho,B}\) analogously. The entropy of a density \(g\) is \(\int g\log g\) against the indicated reference. We have \(\Gamma_{\rho,W}\le\Gamma_{\rho,B}\). For either form the corresponding mean log heat diagonal bounds its cost, by the trace and multiplier proof of YM-R227 Section 2. Indeed both forms are smooth and uniformly elliptic at each fixed \(t,m\), symmetric with respect to \(\rho\), with constants of energy zero. For \(P=W\) or \(P=\operatorname{diag}(B_a)\) the operator before restriction is \(-w_\rho^{-1}\operatorname{div}(w_\rho P\nabla)\), \(w_\rho\) the density against product Haar. The group average commutes with the heat, and the positive-time kernel projected at one end is relative to \(\rho\). This is exactly the setting of the multiplier proof with the corresponding energy. No volume-independent ellipticity is needed for this comparison.

### 2. Conditional entropy of a weakly varying likelihood

Let \(h=h(x,y)>0\) be smooth, invariant and normalized against \(\mu\). Assume its log oscillation on each individual selected spin at fixed values of all other variables is at most \(\log 2\). Set \(g(x)=\int h\,d\nu_x\). It is invariant under the residual site action by equivariance of the conditional law. Write \(\mathbb E_e\) for the conditional expectation in one spin at fixed remaining variables. Then \(\sup_{y_e}h\le2\mathbb E_e h\). With homogeneous entropy on unnormalized inputs,
\[
 \operatorname{Ent}_e(h)
    \le\frac{\operatorname{Var}_e h}{\mathbb E_e h}
    \le\frac{\mathbb E_e|\nabla_e h|^2}{g_0(r_e)\mathbb E_e h}
    \le\frac{8}{g_0(r_e)}\,\mathbb E_e|\nabla_e\sqrt h|^2 .
\]
The first step uses \(\log z\le z-1\) at \(h/\mathbb E_e h\). Conditional on \(x\) the spins are independent. For a product law the entropy of \(h\) is bounded by the sum of the averaged single-coordinate entropies. This follows by iterating the two-factor entropy chain rule and convexity of the homogeneous entropy under averaging the other variable. The full chain rule therefore gives
\[
       \operatorname{Ent}_\mu(h)\le
                 \operatorname{Ent}_\rho(g)+8\int |d_y\sqrt h|^2d\mu.
                                                                    \tag{3}
\]
This argument uses the uniform spin oscillation only in one coordinate at a time. The full oscillation can grow with volume.

### 3. Differentiating the conditional mean

Write \(\mathbb E_x\) for expectation against \(\nu_x\) with \(x\) fixed. In a residual tangent direction \(v\),
\[
       d\sqrt g[v]=
       \frac{\mathbb E_x(\sqrt h\,d_x\sqrt h[v])}{\sqrt g}
       +\frac{t}{2\sqrt g}\sum_e
            \operatorname{Cov}_{\nu_x}(h,y_e\cdot dw_e[v]).
\]
At fixed values of the other spins and for \(b\in\mathbb R^4\), the one-spin calculation gives
\[
 |\operatorname{Cov}_e(h,y_e\cdot b)|
 \le |b|\sqrt{\frac{8s(r_e)}{g_0(r_e)}
              (\mathbb E_e h)(\mathbb E_e|\nabla_e\sqrt h|^2)} .
\]
The mean of \(y_e\) given \(x\) is independent of the other spins. Averaging this covariance bound over them and applying Cauchy–Schwarz replaces both expectations on the right by \(\mathbb E_x\). Consequently
\[
 |d\sqrt g[v]|\le
 |v|(\mathbb E_x|d_x\sqrt h|^2)^{1/2}
     +\sum_e\sqrt{A_e}|dw_e[v]|(\mathbb E_x|\nabla_e\sqrt h|^2)^{1/2}.
\]
By Cauchy–Schwarz with a factor of two in the tangent cost, its square is at most
\[
    \langle v,W^{-1}v\rangle
       \left(\mathbb E_x|d_x\sqrt h|^2+
                          \tfrac12\mathbb E_x|d_y\sqrt h|^2\right).
\]
Take the supremum over \(v\) of the quotient by \(\langle v,W^{-1}v\rangle\) and integrate to obtain
\[
        E_W(\sqrt g)\le\int(|d_x\sqrt h|^2+\tfrac12|d_y\sqrt h|^2)d\mu.
                                                                    \tag{4}
\]
For an ensemble of such \(h_i\) with \(\sum_i\pi_i h_i=1\), the \(g_i=\mathbb E_x h_i\) have the required mean for (2). Combining (3)–(4) gives, for \(\theta\ge16\),
\[
       \sum_i\pi_i\operatorname{Ent}_\mu(h_i)
            \le \theta\sum_i\pi_i\mathcal E_\mu(\sqrt{h_i})
                                      +\Gamma_{\rho,W}(\theta).     \tag{5}
\]
The factor two in (1) reserves enough selected-spin energy for (3). A uniform gradient estimate independent of the staple sum would lose the improved coefficients in the next section.

### 4. Joint control of small coefficients

Each residual link belongs to exactly six lists \(\mathcal R_e\). Indeed it lies on six plaquettes with one selected neighbor each. The routes at any one selected link use distinct residual links. Since \(A_e\le t^2/2\), we have \(B_a\ge1/(1+108t^2)\) everywhere. When \(|w_e|\ge3\), we have \(A_e\le2\sqrt2/9\) using \(s(r_e)\le1/r_e\) and \(g_0(r_e)\ge r_e/\sqrt2\). If this holds for all six neighbors,
\[
                         B_a\ge (1+48\sqrt2)^{-1}>1/69.
\]

Suppose \(t\ge1,\ (\log t)/m\le D\). Fix \(0<\gamma<1\) and let \(C=C_{\gamma,D}\) be the uniform constant in YM-R174 (4). We import \(\mathbb E_\mu e^{\gamma t\sum_{p\in F}c_p}\le e^{C|F|}\) for every set \(F\) of distinct positive faces of the original unfixed periodic, untwisted field. That result allows unequal periods at least three, with \(t\ge1\) and \((\log t)/m\le D\) for one side \(m\). It is used in (6), independently of the derivation of (7). For any set \(S\) of residual links and \(3\gamma t\ge6C\),
\[
          \rho\{B_a<1/69\text{ for all }a\in S\}
                     \le \left[6e^{-(3\gamma t-6C)/18}\right]^{|S|}.
                                                                    \tag{6}
\]
To see this, if \(|w_e|<3\) then \(\sum_{p\ni e}c_p=6-y_e\cdot w_e>3\) for every value of the selected spin. The sets of six faces at distinct selected links are disjoint. Therefore for \(k\) specified links of this kind the probability is at most \(e^{-(3\gamma t-6C)k}\) by the joint moment bound on \(6k\) faces under \(\mu\). The event in the residual variables has the same probability under the marginal. A choice of one offending neighbor per \(a\in S\) has at most \(6^{|S|}\) possibilities and at least \(|S|/18\) distinct neighbors. This proves (6). In particular for a single \(a\) the stronger estimate \(6e^{-(3\gamma t-6C)}\) is available. No independence of the residual variables is used.

For example \(\sup_a \int B_a^{-p}d\rho\) stays bounded for every fixed \(p>0\) in this regime as \(t\) increases, since it is at most \(69^p+(1+108t^2)^p6e^{-(3\gamma t-6C)}\). This controls the coefficients averaged under \(\rho\). The gradients of arbitrary normalized tests can be concentrated on exceptional sets. Replacing \(B_a\) by a constant in an upper bound for (2) would require a further argument.

### 5. The maximizing ensemble and an absolute strip test

Let \(I_j=I(X;C_j)\) for the spatial field at time zero and the two spatial fields at times \(\pm j\) on the \(m=2l\) ring, with a single field at \(l\). For \(1\le u<v\le l\), \(d=v-u\), \(0<q<1\), set
\[
                  \alpha=qd,\qquad \theta=\frac{q^2d^2}{32t}.
\]
Then
\[
       \boxed{\displaystyle
       qd\ge400(t+\sqrt t)\quad\Longrightarrow\quad
       I_v\le q I_u+2(1-q)\Gamma_{\rho,W}(\theta).}                 \tag{7}
\]
In particular the right side may use the larger cost \(\Gamma_{\rho,B}\).

Here are the details for this application of YM-R227. Use the bounded observation weight \(w=1/2\) on \([-1,1]\), zero elsewhere. Then \(Q_w=4\sinh2<16\). In (6) of that note the optimizer has \(h_i=e^{F_i/\alpha+a_i}/\sum_j\pi_j e^{F_j/\alpha+a_j}\). The derivative of \(F_i\) on each link has norm at most \(36t\), by the estimate of YM-R216 Section 6. Indeed at amplitude \(s\) the log output likelihood has derivative of norm at most \(2(a_s+b_s)\) in one quaternion block, from the two posterior means of unit links with multipliers \(a_s=\sqrt t e^s,\ b_s=\sqrt t e^{-s}\). The integral of \(2a_s(a_s+b_s)\) against the weight is \(t(2+\sinh 2)<6t\), and likewise for the other multiplier. A spatial link enters at most twice, once per adjacent time step in the stretch. At the merger the last field occurs twice as a new field, with no further outgoing step. A temporal link occurs at only one cut and acts on six incident spatial links. These are different coordinates. Hence the largest pointwise count for one link is six. In the integrated squared estimate \(2e^{2s}+14e^{-2s}\), the 14 adds two for the spatial occurrences to twelve for the two temporal endpoints of each transported link after squaring. It is not the number of occurrences at a single link. The derivative of the normalizing log sum is the weighted average of the individual derivatives divided by \(\alpha\). Hence \(\sup|\nabla_e\log h_i|\le72t/\alpha\) for all links. Along any one spin the oscillation is at most \(72\pi t/\alpha<\log2\) under (7). This is the reason for keeping the observation amplitudes bounded.

At this maximizer YM-R227 Section 3 gives \(\bar E\le tQ_w\bar D/\alpha^2\), where \(\bar D,\bar E\) are the mean entropy and square-root energy on the full field. Since \(\theta\ge16\) and \(\theta tQ_w/\alpha^2\le1/2\), (5) gives \(\bar D\le2\Gamma_{\rho,W}(\theta)\). The maximized output sum minus \(\alpha\bar D\) is at most \((d-\alpha)\bar D\) by projection. Restarting with the true finite label laws and then refining their time-zero partitions as in YM-R227 Section 4 proves (7). The true input likelihoods themselves need no derivative or oscillation bound.

Use \(q=1/64,\ J=\lceil\log_2\log_2 m\rceil,\ N=2^J,\ d_j=\lfloor m/(8\cdot2^j)\rfloor\) as in YM-R227 (9). If \(m\ge16N\) and \(q d_J\ge400(t+\sqrt t)\), that inequality holds with every \(H(\theta_j)\) replaced by \(\Gamma_{\rho,W}(q^2d_j^2/(32t))\), or with \(B\) in place of \(W\). The initial term \(24tV q^{N+J}\), \(V=(2m)^3\), and the geometric weights are unchanged. This follows by using (7) at each of the indicated distances. The additional size condition holds eventually at \(m=LM\) for each fixed \(L\) and \(t\sim a\log M\), \(a>0\), because \(d_J\) grows at least as a constant times \(m/\log m\).

For clarity a sufficient remaining hypothesis, for common \(A<\infty\) and bounded nonnegative \(\phi\) tending to zero at infinity, is
\[
   \Gamma_{\rho,W}(\theta_j)\le A(m/\sqrt{t\theta_j})^4
                                    \phi(t\theta_j/M^2),\qquad
                   \theta_j=q^2d_j^2/(32t).                        \tag{8}
\]
Require this for the whole list simultaneously on arbitrarily fine hits at each of arbitrarily large fixed \(L\), with even \(m\) and the running just stated. The weighted summation of YM-R227 applies with \(c=q^2/8192\) since \(t\theta_j\ge c\,4^{-j}m^2\). It gives \(K_m<1/20<\log(53/50)\) on arbitrarily fine hits of some fixed multiplier. This is a change of the analytic problem. We have derived the conditional selected-spin bound and (6) for the Wilson field, while the residual law still has interacting loop terms and many degrees of freedom. Even an absolute bound on the cost of eliminating every selected spin would leave (8) open.

## Not done / not checked

GAP: no estimate (8) is known here. A second elimination would require new information on the conditional weights produced by the first. Using the six original plaquettes again as though the residual law were a Wilson plaquette law would be invalid. No continuum theory, uniqueness statement, physical seed or mass gap is concluded.

## Resume here

Try to compare the entropy cost in (2) to the same cost on a coarser gauge field. Keep the inverse metric in (1) or charge the gradient energy on the exceptional neighborhoods in (6). An unweighted mean energy alone need not measure concentration there.
