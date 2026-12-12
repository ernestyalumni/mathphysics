# YM-R216 | Separated relative entropy on one periodic Wilson field

## Result

A logarithmic Sobolev inequality on **one unconditioned Wilson ring** gives exponential contraction of relative entropy between separated sets of links. At coupling \(t>0\) and coefficient \(C\) for the product of unit round metrics, the length in lattice steps is \(O(1+\sqrt{tC})\). The prefactor is independent of the number of links in either set. No condition on the derivatives of the input likelihood is needed.

In YM-R209 this allows the information on the screening pair to be contracted directly. A bound at the scale \(C=A M^2/t\), together with one bounded physical reference cost, suffices under the simultaneous mesh conditions in Section 6. There is a weaker version testing only invariant densities above a fixed entropy threshold. Their log densities are sums over neighboring pairs of layers and have per-link gradients at most \(6\sqrt{t/C}\).

## Labels

**conjectured**. Paper argument developed in parallel with the stationary entropy estimate of YM-R215. We give the Gaussian and variational steps on the finite circle, including its splitting and joining layers. The Gaussian crossing is related to YM-R180. For the Gaussian relative entropy calculation and the duality used with output entropies see the references in YM-R215. The physical application uses the comparison in YM-R165 and the endpoint bounds in YM-R173 and YM-R209. No numerical measurements or formal replay.

## Evidence

### 1. Coordinates, distance and the assertion

Use the fundamental \(SU(2)\) Wilson law \(\mu\) in four dimensions with normalized Haar and plaquette factors \(\exp[-t(1-\operatorname{ReTr}U_p/2)]\). Use periodic sides of lengths at least four. Identify each link with a unit quaternion, with its round metric. For a probability \(\nu\) on the whole field write
\[
  \mathcal D(\nu)=D_{\rm KL}(\nu\Vert\mu),\qquad
  H_\nu(W)=D_{\rm KL}(\nu_W\Vert\mu_W)
\]
in nats. An observation kernel defining \(W\) is always the same under both laws.

Let \(A_0,A_1\) be two nonempty groups of link coordinates. For each group use the set of integer times of all incident sites, taking both times of every temporal link. Write \(d\) for the minimum circular distance between these sets. For spatial links only this is the usual slice distance. With midpoint times for temporal links, \(d\) is at least the minimum midpoint distance minus one.

Suppose
\[
    \operatorname{Ent}_\mu(F^2)\le 2C\int|dF|^2\,d\mu,\qquad
    \operatorname{Ent}_\mu h=\int h\log h\,d\mu
                       -\left(\int h\,d\mu\right)\log\int h\,d\mu
                                                                    \tag{1}
\]
for smooth tests, \(C>0\). It is enough to use tests invariant under all site gauges, including their action on temporal links. Put
\[
   B=\sqrt{(8\sqrt{28}/\pi)t C},\qquad
   \eta_B(d)=\min\{1,\ e(1+1/B)^{-d}\}.
\]
For every probability density \(h(A_0)\) of finite entropy,
\[
 \boxed{\displaystyle
   H_{h\mu}(A_1)=\operatorname{Ent}_\mu\big(\mathbb E_\mu[h\mid A_1]\big)
                 \le \eta_B(d)\operatorname{Ent}_\mu h .}           \tag{2}
\]
In particular \(\eta_B(d)\le\min\{1,e\exp[-d/(1+B)]\}\). The full test version works also with any fixed values of other links outside the two data sets, provided (1) holds on that one remaining conditional space. Fixed coordinates contribute no derivatives. The restart then uses the conditional level chain, with no further pinning. The gauge-only sufficiency below is for the unpinned law.

### 2. A chain of levels and an exact cut

Assume \(d>0\), since the bound at zero follows by projection. Assign each time its integer distance from the times of \(A_0\). The levels run from 0 to some \(N\ge d\). Consecutive times have levels differing by at most one. Write \(C_j\) for the spatial fields at level \(j\) together with every temporal link having both ends at that level. Write \(g_j\) for the temporal links going between levels \(j\) and \(j+1\), oriented from lower to higher level, inverting a link when needed. Each such time edge gives one site rotation at every spatial site. Then \(A_0\) is contained in \(C_0\), and \(A_1\) is in the part starting with \(C_d\).

For cut \(j\), make lists \(x=x_j(C_j)\) and \(y=y_j(g_j,C_{j+1})\). For each time edge going out of \(j\) list the old spatial links in \(x\) and the corresponding new spatial links transported by that edge in \(y\). A transported link has the form \(g_v u_{v,k}g_{v+k}^{-1}\). A spatial link can occur twice in a list when two time edges meet at its slice. The quaternion scalar product of an old and a transported link is the real normalized trace of the intervening plaquette. Reversing the time orientation does not change its price. Hence the only cross-level factor, up to a constant, is
\[
                              e^{t x\cdot y}.
\]
The other factors are either internal to a level or belong to a different crossing. This gives the reference Markov factorization with successive data \(C_0,g_0,C_1,\ldots,g_{N-1},C_N\). For example, given the past through \(C_j\), the law of \((g_j,C_{j+1})\) depends only on \(C_j\), by integrating the future. The corresponding reversed statement holds as well.

For a real \(s\) put
\[
      a_s=\sqrt t\,e^s,\qquad b_s=\sqrt t\,e^{-s},\qquad
      Z_{j,s}=a_s x+b_s y+G,
\]
where \(G\) is a fresh standard Gaussian on the list of real quaternion coordinates. Use one observation at a time. Under \(\mu\), given \(Z_{j,s}=z\), the entire left bank through \(C_j\) and the entire right bank **starting with \(g_j\)** are independent. Indeed the Gaussian density cancels \(e^{t x\cdot y}\) by \(a_s b_s=t\), and the remaining dependence on the field is
\[
  \exp(a_s z\cdot x-a_s^2 |x|^2/2)\,
  \exp(b_s z\cdot y-b_s^2 |y|^2/2)
\]
times separate bank factors. This cancellation is in the original coordinates. In particular the two copies of a spatial field at a merging layer need not be independent, and no independence of \(g_j\) from the transported list is being assumed.

### 3. An entropy cost for both directions

Let \(\nu\) be any law with \(\mathcal D=\mathcal D(\nu)<\infty\). Its density can depend on every original link. For the output of a crossing write
\[
     r_{j,s}=\frac{d\nu_{Z_{j,s}}}{d\mu_{Z_{j,s}}},\qquad
     J_{j,s}=\mathbb E_\nu|\nabla_z\log r_{j,s}(Z_{j,s})|^2 .
\]
For any consecutive stretch of cuts \(u\le j<v\),
\[
 \sum_{j=u}^{v-1}\int_{\mathbb R}J_{j,s}\,ds
         \le 2\big(2\mathcal D-H_\nu(C_u)-H_\nu(C_v)\big)
         \le 4\mathcal D .                                          \tag{3}
\]

To see the channel calculation, take two input distributions \(Q,P\) of a bounded vector \(W\) and compare their laws \(Q_a,P_a\) of \(aW+G\). For \(a>0\) let \(m_Q,m_P\) be the two posterior means. With \(q,p\) the observation densities,
\[
  \partial_{\log a} q=-\operatorname{div}(a q m_Q),\qquad
  \nabla\log(q/p)=a(m_Q-m_P).
\]
The corresponding first equation for \(p\), followed by integration by parts in the entropy derivative, gives
\[
     \frac{d}{d\log a}D_{\rm KL}(Q_a\Vert P_a)
                          =a^2\int|m_Q-m_P|^2\,dQ_a .
\]
On compact positive amplitude intervals the translates have bounded shifts, polynomial times Gaussian bounds on their derivatives and log ratios of at most linear growth. These bounds justify the calculation. Integration over all log amplitudes costs at most \(D_{\rm KL}(Q\Vert P)\) by nonnegativity and data processing on each finite interval.

At the cut omit indices and write \(Z=Z_{j,s}\). The output score is the sum of
\[
   a_s(\mathbb E_\nu[x\mid Z]-\mathbb E_\mu[x\mid Z]),\qquad
   b_s(\mathbb E_\nu[y\mid Z]-\mathbb E_\mu[y\mid Z]).
\]
In the first summand condition further on \(W_j=(g_j,C_{j+1})\) and apply Jensen under \(\nu\). The reference mean is unchanged by this conditioning, by Section 2. At fixed \(W_j\) subtract the known shift \(b_s y\) before comparing the channels. The integrated squared first summand is bounded by
\[
       \mathbb E_{\nu_{W_j}}
          D_{\rm KL}(\nu_{C_j\mid W_j}\Vert\mu_{C_j\mid W_j}),
\]
using the channel calculation with \(d\log a_s=ds\) and projection to \(x\). This is at most the conditional cost of \((C_j,g_j)\) given \(C_{j+1}\), by the chain rule. In the second summand condition further on \(C_j\), subtract \(a_s x\) and use \(d\log b_s=-ds\) with reversed endpoints. This gives at most the conditional cost of \(W_j\) given \(C_j\). All shifts were removed at each fixed \(s\) before integrating the squared differences.

The first conditional costs after enlargement sum to at most \(\mathcal D-H_\nu(C_v)\) by applying the reversed entropy chain rule on the stretch. The second sum is at most \(\mathcal D-H_\nu(C_u)\) by the forward rule. In each direction conditioning on the additional history can only increase the integrated cost, by convexity and the reference Markov property. The stretch itself is a projection of the whole field. These steps allow a non-Markov \(\nu\). The squared norm of a sum is at most twice the sum of the squares, proving (3).

### 4. A variational estimate on the original field

Fix a compactly supported bounded nonnegative weight \(w\) of integral one on the real line. Write
\[
 \begin{split}
    L(s)&=2e^{2s}+14e^{-2s},\qquad
    Q_w=\int_{\mathbb R}w(s)^2 L(s)\,ds,\\
    \Phi_w(\nu)&=\sum_{j=u}^{v-1}\int w(s)H_\nu(Z_{j,s})\,ds .
 \end{split}
\]
We claim under (1) that
\[
                   \Phi_w(\nu)\le\sqrt{2 C t Q_w}\,\mathcal D(\nu).
                                                                    \tag{4}
\]
In the invariant version first restrict \(\nu\) to gauge-invariant laws.

Maximize \(\Phi_w(\nu)-\alpha\mathcal D(\nu)\) for fixed \(\alpha>0\) on the original compact field space, over all probabilities or over the invariant ones. Both classes are weakly compact. The observation densities converge pointwise under weak convergence of inputs. On the weight support the shifts are uniformly bounded at fixed volume. The minimum and maximum of the possible Gaussian translates bound each density, giving a common linear-growth bound on the log ratios and a common integrable majorant on the entropy integrands. Thus \(\Phi_w\) is continuous and bounded. Relative entropy is lower semicontinuous by its supremum formula over continuous tests on a compact space. In that formula bounded measurable tests can be approximated in the two laws by uniformly bounded continuous tests. The maximum exists and is nonnegative by taking \(\nu=\mu\), so each maximizer has finite entropy.

At a maximizer \(\nu\), use its fixed log ratios \(b_{j,s}^*=\log r_{j,s}\) to form
\[
     F_\nu=\sum_{j=u}^{v-1}\int w(s)\,
               \mathbb E_G b_{j,s}^*(a_s x_j+b_s y_j+G)\,ds .
\]
This function is smooth by Gaussian convolution. In the invariant version it is invariant term by term. Under a site gauge transformation, \(x_j\) and \(y_j\) transform together by the orthogonal action at each old slice, with repeated entries transformed consistently. The rotations at the new ends cancel in the transports. Thus the Gaussian channel is equivariant and the output log ratio is invariant. For every competitor \(\zeta\),
\[
     \Phi_w(\zeta)\ge\int F_\nu\,d\zeta,\qquad
     \Phi_w(\nu)=\int F_\nu\,d\nu .
\]
The difference is the weighted sum of the divergences from the new output laws to the maximizing output laws. Hence \(\nu\) also maximizes \(\int F_\nu\,d\zeta-\alpha\mathcal D(\zeta)\). The unique maximizer, admissible also in the invariant case, has density
\[
                h_\nu=\frac{e^{F_\nu/\alpha}}
                                {\int e^{F_\nu/\alpha}\,d\mu} .     \tag{5}
\]
Indeed the deficit for any competitor is \(\alpha\) times its divergence to this law.

For the derivative estimate fix \(s\) and write
\[
 E_{j,s}=\mathbb E_G|\nabla b_{j,s}^*(a_s x_j+b_s y_j+G)|^2 .
\]
In the sum over \(j\), a spatial link enters at most twice, since there are only two adjacent times. Treat its occurrences separately before adding the derivatives. Within each observation block the old and transported terms share one observation gradient, with respective spatial multipliers \(a_s,b_s\). After squaring and summing, this costs at most \(2(a_s^2+b_s^2)\sum_j E_{j,s}\) by Cauchy–Schwarz, Jensen, and the isometries of quaternion multiplication. For a temporal link only one cut contributes. Its derivative is a sum over six incident spatial links on its transported slice, each with multiplier of norm at most \(b_s\). Squaring costs a factor six, and every transported link has two endpoints. Thus the total temporal cost is at most \(12 b_s^2\sum_j E_{j,s}\). The combined pointwise bound for the squared gradient of the sum at fixed \(s\) is \(t L(s)\sum_j E_{j,s}\). It counts split and duplicate occurrences without requiring independent gauge rotations on duplicated fields.

Cauchy–Schwarz in \(s\) with factors \(w\sqrt{L}\) and \(1/\sqrt{L}\), followed by (3), gives
\[
       \int|dF_\nu|^2d\nu\le t Q_w\sum_{j=u}^{v-1}\int J_{j,s}\,ds
                              \le 4t Q_w\mathcal D(\nu).           \tag{6}
\]
Applying (1) to \(\sqrt{h_\nu}\) yields
\[
           \mathcal D(\nu)\le
           \frac{C}{2\alpha^2}\int|dF_\nu|^2d\nu
                  \le \frac{2Ct Q_w}{\alpha^2}\mathcal D(\nu).
\]
The maximizer therefore has zero entropy if \(\alpha>\sqrt{2CtQ_w}\). The maximum is zero. Decreasing \(\alpha\) to that threshold proves (4).

### 5. Restarting at a layer

Let \(\nu=h(A_0)\mu\) and write \(h_j=H_\nu(C_j)\). These numbers decrease by the chain rule or data processing, and \(h_0=\operatorname{Ent}_\mu h\). For the invariant proof one may first average the input likelihood over the site rotations at the times incident to \(A_0\). These rotations fix \(A_1\) since \(d>0\). The average is invariant under every site gauge, has no larger entropy, and gives the same law on \(A_1\).

Restart at \(u\) with the new full-field density \(d\nu_{C_u}/d\mu_{C_u}\) evaluated at \(C_u\). By the Markov property this preserves the law on the segment starting at \(C_u\). Its entropy is \(h_u\), and it retains invariance when required. For \(j\ge u\) the tilted density is measurable on the left bank of cut \(j\). By conditional independence the reference channel from \(Z_{j,s}\) to \(C_{j+1}\) is unchanged by this tilt, so the restarted observation entropy is at least \(h_{j+1}\). By (4),
\[
                 \sum_{j=u+1}^{v}h_j\le\sqrt{2Ct Q_w}\,h_u .
\]
Take \(w\) proportional to \(1/L\) on \([-R,R]\) and zero outside. Then \(Q_w=(\int_{-R}^R ds/L(s))^{-1}\). Substituting \(x=e^{2s}\) gives
\[
    \int_{\mathbb R}\frac{ds}{L(s)}
                 =\frac14\int_0^\infty\frac{dx}{x^2+7}
                 =\frac{\pi}{4\sqrt{28}} .
\]
Taking the limit yields \(\sum_{j=u+1}^{v} h_j\le B h_u\), with \(B\) as in (2). No maximizing probability at infinite amplitude was needed.

For the exponent set \(T_u=\sum_{j=u}^d h_j\). Then \(T_1\le B h_0\) and \(T_{u+1}\le B T_u/(1+B)\) for \(0\le u<d\). For any integer \(1\le q\le d\),
\[
        q h_d\le T_{d-q+1}\le B (1+1/B)^{-(d-q)}h_0 .
\]
Use \(q=\lceil B\rceil\) when \(d\ge\lceil B\rceil\). The factor \(B(1+1/B)^q/q\) is at most \(e\), since for \(q-1<B\le q\) it increases with \(B\) and at \(B=q\) it is \((1+1/q)^q\). When \(d<\lceil B\rceil\), the unit bound already suffices since \(d<B\). The channel from \(C_d\) to the remaining coordinates of \(A_1\) is unchanged under the tilt, giving (2).

### 6. A restricted test and a physical reference

For this section take temporal period \(m=2l\ge8\), spatial sides \(2m\), and \(X,Y\) the spatial slices at zero and \(l\). Take the distance levels from time zero, so \(C_j\) for \(0<j<l\) consists of the two spatial fields at \(j,-j\). The sole endpoint slices are \(C_0=X\) and \(C_l=Y\). Fix \(1\le r<l\).

Here is a weaker sufficient test on the unpinned ring. For arbitrary fixed \(\delta\ge0\), require
\[
        \operatorname{Ent}_\mu h\le
                  \frac C2\int |d\log h|^2 h\,d\mu                  \tag{7}
\]
only for smooth positive normalized invariant densities \(h\) with all the following properties.

* \(\operatorname{Ent}_\mu h>\delta\).
* Up to a constant, \(\log h\) is a sum over a consecutive stretch of cuts in \(r\le j<l\) of invariant functions of \(C_j,g_j,C_{j+1}\).
* At every link \(e\), \(\sup|\nabla_e\log h|\le6\sqrt{t/C}\).

The summands may couple the two arms and the entire spatial cross section. The bound on each link alone gives no uniform bound on the total oscillation.

Take \(w=1/2\) on \([-1,1]\) and zero elsewhere, so \(Q_w=4\sinh2<16\). Set \(\alpha=6\sqrt{tC}\). For every quaternion block of the output, the gradient of \(b_{j,s}^*\) has length at most \(2(a_s+b_s)\) by the two posterior means in Section 3. For an old or new spatial occurrence, or one incident transported link in a temporal derivative, its contribution after integration in \(s\) has length at most
\[
        \int w(s)\,2a_s(a_s+b_s)\,ds
                  =2t(1+\sinh(2)/2)<6t ,
\]
with the same value for \(b_s\) in place of the leading \(a_s\). There are at most six contributions for any link. Thus the invariant maximizing density (5) has \(\sup|\nabla_e\log h_\nu|\le36t/\alpha=6\sqrt{t/C}\). Its log density has the required additive form. If its entropy exceeded \(\delta\), (7) and (6) would force zero entropy since \(2Ct Q_w<\alpha^2\). Consequently the maximum of \(\Phi_w-\alpha\mathcal D\) is at most \((v-u)\delta\), by data processing at that maximizer.

Start with any invariant density of \(C_r\) and put \(h_j=H_\nu(C_j)\) for \(j\ge r\). Restarting as before gives
\[
      (v-u)h_v\le \sum_{j=u+1}^v h_j
                  \le 6\sqrt{tC}\,h_u+(v-u)\delta .
\]
Using full blocks of length \(k=\lceil12\sqrt{tC}\rceil\) and monotonicity for the remainder proves
\[
        h_l\le 2^{-\lfloor(l-r)/k\rfloor}h_r+2\delta .             \tag{8}
\]

Apply this to the density of \(C_r\) conditional on \(X=x\) relative to its marginal. Site rotations at the screening pair leave \(X\) fixed, so these densities are invariant. The reference chain gives \(X\to C_r\to Y\), and the tilted output on \(Y\) is its actual conditional law given \(X=x\). Averaging (8) gives the corresponding inequality for \(I(X;Y)\) in terms of \(I(X;C_r)\). Under (1) use (2) directly instead.

Write \(S_j=\operatorname{Tr}(T/\lambda_0)^j\) for the projected Wilson transfer in this spatial volume, normalized by its top eigenvalue. The real exponential kernel before gauge projection is positive semidefinite by its tensor-power series, including multiplication by spatial half-weights on the two sides. The site projection commutes with it, hence each positive power of the projected operator is positive semidefinite. Put \(K(j;m)=2\log S_j-\log S_{2j}\) and \(K_m=K(m;m)\). Thus \(K_r\) uses spatial sides \(2r\) and the same coupling. For clarity the two information comparisons are
\[
          K_m\le 2I(X;Y),\qquad
          I(X;C_r)\le 2\log S_r-\log S_m\le2(2m/r-1)^3 K_r .
\]
Indeed the opposite-slice density is \(T^l(x,y)^2/\operatorname{Tr}T^m\) relative to slice Haar. Its affinity with the product of its marginals is at least \(e^{-I(X;Y)/2}\) by Jensen and at most \(S_m^{-1/2}\) by the operator norm. This yields the first comparison since \(S_{2m}\ge1\). For the second, the density on \(X,C_r\) is proportional to
\(T^r(x,c_+)T^r(x,c_-)T^{m-2r}(c_+,c_-)\). Bound each of the first two factors by the geometric mean of its diagonal values by positivity of the operator. This gives a product majorant of integral at most \(S_r^2/S_m\) by the operator norm on the remaining factor. Relative entropy to the normalized majorant dominates mutual information and is at most the logarithm of that upper bound. Finally \(\log S_r\le K(r;m)\) by \(1\le S_{2r}\le S_r\), and the comparison of spatial sizes is YM-R165 (1).

We have proved the two alternatives
\[
 \begin{array}{ll}
 \text{under (1)},&
      K_m\le 4\eta_B(l-r)(2m/r-1)^3 K_r,\\[2mm]
 \text{under (7)},&
      K_m\le 4\cdot 2^{-\lfloor(l-r)/k\rfloor}(2m/r-1)^3 K_r+4\delta .
 \end{array}                                                       \tag{9}
\]
For \(t\sim a_0\log M\), \(a_0>0\), choose \(r=bM\), \(m=LM\) even and \(L>2b\) with positive integer multipliers. Fix \(A>0\) and \(B_0<\infty\). At the same hits require \(K_r\le B_0\) on the reference torus and either test on the larger torus with \(C=A M^2/t\). For (7) take \(\delta=1/160\). It is the hypothesis on \(tC/M^2\) that controls the two decay scales. Logarithmic running alone supplies no such control. Suppose arbitrarily large fixed \(L\) admit these joint hits at arbitrarily fine meshes, with common \(A,B_0,b\). For each fixed \(L\), \(B/M=\sqrt{8\sqrt{28} A/\pi}\) and \(k/M\to12\sqrt A\). The first term on either right side of (9) consequently has limsup bounded by a cubic polynomial in \(L\) times an exponential decreasing in \(L\), using \(\lfloor z\rfloor\ge z-1\) in the second alternative. Choose one fixed \(L\) making that limsup less than \(1/40\). Eventually at these hits \(K_m<1/20<\log(53/50)\), sufficient for the six-percent strip test. Under (7) the allowed per-link gradient is \(6t/(\sqrt A M)\) at this scale. The test is on the original law, including its temporal links, and requires neither a stationary limit nor individual posterior estimates.

## Not done / not checked

GAP: neither the reference bound nor the physical entropy inequality, even in the restricted class (7), is proved. A volume-dependent entropy threshold could overwhelm the last term of (9). A Poincaré estimate alone gives the covariance control in YM-R198. The argument here uses the entropy of the maximizing density itself. A comparison with smooth non-Wilson interactions is considered in YM-R219. The Gaussian cancellation also uses the actual bilinear interaction after temporal transport, beyond a mixed Hessian row bound. This conditional finite-volume reduction establishes no continuum construction or mass gap.

## Resume here

For the additive log densities in (7), test whether an entropy estimate can exploit both the small gradient at each link and the sum of the squared gradients charged by (6). A reference estimate must still count all modes at one physical width.
