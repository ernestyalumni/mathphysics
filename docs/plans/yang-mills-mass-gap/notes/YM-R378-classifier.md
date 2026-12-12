# YM-R378 | Classifying opposite rows in a heat comparison

## Result

Consider the fundamental \(SU(2)\) Wilson rings of YM-R366 at one fixed spatial geometry and coupling. Their time periods \(h\) are even. For a ring of period \(h=2r\), let \(\rho_h\) be the law of a spatial field \(X\), and \(Q_h(x,dy)\) the **actual** ring law of the opposite field \(Y\) given \(X=x\). With \(T\) the positive projected transfer define
\[
      F_h(x,x')=\frac{T^h(x,x')}{\sqrt{T^h(x,x)T^h(x',x')}} .
\]
For the unconditioned stationary Wilson heat on all links let \(\Omega=(X^0,X^1)\) be the two time-zero spatial observations before and after stochastic duration \(s\). At \(s=\infty\) use two independent draws from \(\rho_h\). Write
\[
              a_h(s)=\mathbb E F_h(X^0,X^1),\qquad
                        \Phi_h(s)=-\log a_h(s).
\]

Choose a fair bit \(B\) independent of \(\Omega\). Given \(\Omega,B\), draw a **fresh** \(Y_*\) from \(Q_h(X^B,\cdot)\). Let \(e_s^*\) be the minimum probability of a wrong bit using \(\Omega,Y_*\). Then
\[
       \boxed{\qquad 2e_s^*\le a_h(s)\le
                        2\sqrt{e_s^*(1-e_s^*)}.\qquad}              \tag{1}
\]
Thus a certified small error of a specified classifier using any allowed observation gives an **upper** bound on \(a_h(s)\), useful at finite \(s\). A classifier with high error gives no lower bound on \(a_h(\infty)\). For this second estimate, Section 3 gives a certificate from unnormalized successful tag masses, along with coupling and reconstruction alternatives.

As one use, suppose \(0<L_h\le a_h(\infty)\) and \(a_h(s)\le U_h\le1\). A sufficient test with slack \(d_*<1/40\), \(d_*\ge0\), at a step of size \(2k<h\) is
\[
                  \boxed{\quad U_h\le e^{\eta d_*} L_h^\eta,
                            \qquad 0<\eta\le1 .\quad}              \tag{2}
\]
At \(s=k^2/(1440 t\sinh 2)\) this gives a contraction toward \(d_*\) in (8) below. A finite list can certify \(K_m<1/20\) under the transfer shift of YM-R366. The test avoids dividing by a possibly tiny equilibrium logarithm.

## Labels

**conjectured**. Paper comparison for the actual row law and the independent-anchor reference of YM-R352, YM-R364 and YM-R366. The optional successful-tag application uses the dominance hypothesis in YM-R352 (8). No classifier was trained or tested, and no measurements, formal checks or physical mass-gap claim are made.

## Evidence

### 1. The binary experiment and the direction of data processing

Use probability Haar \(d\sigma\) on spatial links. Integrating temporal links in the Wilson ring gives
\[
       \rho_h(dx)=\frac{T^h(x,x)}{{\rm Tr}\,T^h}\,d\sigma(x),\qquad
       Q_h(x,dy)=\frac{T^r(x,y)^2}{T^h(x,x)}\,d\sigma(y).
\]
The magnetic half weights are included in \(T\). The conditional density is strictly positive and continuous. Common site averaging in each step gives invariance under independent spatial site rotations, without any choice of a center sector. Taking hidden endpoint site gauges out of the observations does not change the conditional likelihood ratio.

Let \(P_b\) be the probability of \((\Omega,Y_*)\) given bit \(b\). Both use the same law of the anchors. The affinity of probabilities is \(\mathcal A(P,Q)=\int\sqrt{dP\,dQ}\) in a common reference. Composing the two powers of \(T^r\) shows
\[
 \mathcal A(P_0,P_1)
   =\mathbb E_\Omega \int
        \sqrt{Q_h(X^0,dy)\,Q_h(X^1,dy)}
   =a_h(s).
\]
This calculation uses conditional independence of the new observation from the other anchor given the selected one and the bit. One valid construction draws the heat pair first, then an independent Wilson bridge from the selected field back to itself in \(h\) steps and reads its midpoint. A second construction draws an ordinary initial ring and reads \(X,Y\), independently regenerates the rest of the field **given \(X\)** for starting the heat, and puts \(X\) first or second according to the bit. Reversibility of the heat gives the same law of ordered anchors for each bit. The independent regeneration is a feature of that second construction.

Write \(p_b=dP_b/d\lambda\) in any common reference. The smaller density at each output is the cost-minimizing error contribution, giving \(2e_s^*=\int\min(p_0,p_1)\,d\lambda\). It is at most the affinity. For the other direction use Cauchy on the square roots of the minimum and maximum densities. Their integrals before taking roots are \(2e_s^*\) and \(2-2e_s^*\). This proves (1).

Any common randomization or coarsening of the observation can only increase affinity, by conditional Cauchy. This includes a label drawn from a kernel depending on the two anchors and \(Y_*\), provided it uses the same rule at both bit values. A deterministic list of Wilson observables of \(Y_*\) is one example. A bit-dependent augmentation requires its own justification. For a binary decision with false-positive and false-negative probabilities \(\alpha,\beta\), in that order, the affinity after the decision gives
\[
       a_h(s)\le \sqrt{(1-\alpha)\beta}+\sqrt{\alpha(1-\beta)}
                       \le2\sqrt{e(1-e)},\qquad e=(\alpha+\beta)/2 .
                                                                    \tag{3}
\]
The second inequality follows by Cauchy on \((\sqrt{1-\alpha},\sqrt{1-\beta})\) and \((\sqrt\beta,\sqrt\alpha)\). With a certified bound \(e\le\bar e\le1/2\), the last expression at \(\bar e\) is valid by monotonicity. If the classifier has extra independent randomization, use its mean error. A decision rule chosen from separate data can be conditioned on for this calculation.

### 2. A positive loss and an exact clipping bound

Any real statistic \(g\) of the allowed observations gives
\[
  a_h(s)\le\mathcal R(g)=\tfrac12
           \big(\mathbb E_{P_0} e^g+\mathbb E_{P_1}e^{-g}\big).
                                                                    \tag{4}
\]
This is the arithmetic mean bound for each output, or its randomized version after adding the random seed to the experiment. With the full observation the pointwise minimizer is \(g_*=\frac12\log(p_1/p_0)\), attaining equality. On the Wilson law the density ratio is well-defined on the common support even if the anchor distribution is singular.

For \(H>0\), restricting the output to \([-H,H]\) changes this optimal value by at most \(e^{-H}\). On \(g_*>H\) the excess of the clipped integrand is
\[
       \tfrac12(\sqrt{p_1 e^{-H}}-\sqrt{p_0 e^H})^2
                                      \le \tfrac12 p_1 e^{-H}.
\]
On \(g_*<-H\) interchange the densities. The two different tail integrals can each be near one. Summing the bounds gives
\[
           0\le \inf_{|g|\le H}\mathcal R(g)-a_h(s)\le e^{-H}.        \tag{5}
\]
The full-observation minimizer in (4) can require computing two transfer kernels. For an arbitrary supplied statistic there is no approximation premise in the upper bound. Coarsening can leave a permanent excess even as \(H\) grows.

### 3. Lower certificates for the independent-anchor experiment

**Successful tags.** Let \(P_{XY}\) denote the actual opposite-pair probability. Assume nonnegative masses \(p_{ab},p_a\) on finite alphabets and probability kernels \(K_a,L_b\) on spatial fields satisfy
\[
          \sum_{a,b}p_{ab}K_a\otimes L_b\le P_{XY},\qquad
                          \sum_a p_a K_a\le\rho_h .
\]
One can always take \(p_a=\sum_b p_{ab}\) from the first premise. A larger certified marginal can give a stronger estimate. Then
\[
          \boxed{\qquad a_h(\infty)\ge
                     \sum_b\left(\sum_a\sqrt{p_a p_{ab}}\right)^2 .
                         \qquad}                                    \tag{6}
\]
All masses have their original normalization. This includes the two successful record tables of YM-R352 Section 4 if the screening hypotheses there hold. The first premise is a product-kernel statement about one actual opposite pair, independent of any stochastic heat.

To prove (6), discard unused labels and set \(k_a=dK_a/d\rho_h\), \(l_b=dL_b/d\rho_h\), using domination for each nonzero term. If \(q=dP_{XY}/d(\rho_h\otimes\rho_h)\), then
\[
  a_h(\infty)=\int\left(\int\sqrt{q(x,y)}\,d\rho_h(x)\right)^2
                                                  d\rho_h(y).
\]
At each \(x,y\) up to null sets, the square root of \(q\) bounds below
\[
 \sqrt{\left(\sum_a p_a k_a(x)\right)
        \left(\sum_{a,b}p_{ab}k_a(x)l_b(y)\right)}
        \ \ge\ \sum_a k_a(x)\sqrt{p_a\sum_b p_{ab}l_b(y)}.
\]
Integrate in \(x\). Upon squaring, use
\(\sqrt{\sum_b p_{ab}l_b\,\sum_b p_{a'b}l_b}
        \ge\sum_b\sqrt{p_{ab}p_{a'b}}\,l_b\)
and integrate in \(y\). This proves the result. Componentwise lower bounds on the masses of such a valid table also suffice, by monotonicity.

A tag contributing to (6) may contain extra collar information besides the spatial field \(Y\). Even if it permits exact reconstruction of a sample from a kernel \(L_b\), it need not itself be generated from \(Y\) by a common postprocessing in the two bit laws. A test on those extra variables can be too informative for (3).

**Couplings.** For each ordered pair of independent anchors, couple the two exact opposite laws. The average probability of equality of the coupled **full** outputs is at most \(2e_\infty^*\), hence at most \(a_h(\infty)\). Indeed the mass on equality projects to a common subprobability under the two laws. This gives a lower certificate without any estimate of a classifier's optimality. Equality only of coarse labels requires a further bound on the unresolved observations.

**Coarse labels with a reconstruction guarantee.** Let \(P_b^L\) be the two observation laws after a common channel. Suppose a common reconstruction kernel sends these to \(\widehat P_b\) with
\(H(P_b,\widehat P_b)\le\epsilon_b\), where
\(H(P,Q)=\|\sqrt{dP}-\sqrt{dQ}\|_2\) in a common dominating reference. Then for \(a_L=\mathcal A(P_0^L,P_1^L)\) one has
\[
 a_h(\infty)\ge
       1-\tfrac12\big(\sqrt{2(1-a_L)}+\epsilon_0+\epsilon_1\big)^2
\]
in the independent experiment. This follows by the triangle inequality and contraction of \(H\) under the reconstruction. It suffices to have a lower bound on \(a_L\).

One possible charge is the hidden bit information. In the balanced experiment let \(O=(\Omega,Y_*)\) and let \(L\) include all retained variables, including the anchors if used. Choose the reconstruction to be the law of \(O\) given \(L\) under the mixture of the two classes. Let \(d_b\) be the relative entropy between the true joint law of \(L,O\) given \(b\) and the joint law with the same \(L\) and this reconstruction. Then
\((d_0+d_1)/2=I(B:O\mid L)\) by the conditional entropy chain rule. By marginalization and \(H(P,Q)^2\le D(P\Vert Q)\), the reconstruction errors can be taken to be \(\epsilon_b=\sqrt{d_b}\). For the last inequality apply Jensen to the square-root ratio under \(P\) and use \(2(1-e^{-D/2})\le D\). Thus
\[
 \boxed{\qquad
  a_h(\infty)\ge 1-\left(\sqrt{1-a_L}
                          +\sqrt{2 I(B:O\mid L)}\right)^2 .
           \qquad}                                                  \tag{7}
\]
The hidden information is a separate input. A high measured error of a particular classifier on \(L\) does not bound it.

### 4. The finite comparison with slack

At fixed spatial geometry \(2m\) and \(t\), write \(z_h=\log{\rm Tr}(T/\|T\|)^h\). Use (2) and YM-R366 (1) at the indicated heat time. The directions are
\[
    11(z_{h-2k}-z_h)\ge\Phi_h(s)
                 \ge-\log U_h\ge\eta(-\log L_h-d_*)
                 \ge\eta(z_h-d_*) .
\]
In the last step use \(L_h\le a_h(\infty)\) and \(\Phi_h(\infty)\ge z_h\). Equivalently
\[
                z_h-d_*\le(1+\eta/11)^{-1}(z_{h-2k}-d_*).          \tag{8}
\]
The argument also works if \(s\) is smaller. If \(s\) is larger, the first coefficient must be changed to \(10+1440\sinh(2)\,ts/k^2\).

For a list \(h_0<h_1<\cdots<h_N=m\) of even periods with \(h_0\ge2\), use \(2k_i=h_i-h_{i-1}\) and (2) with \(\eta_i>0\) and one \(d_*\). If \(z_{h_0}\le Z_*\), it suffices that
\[
          d_*+(Z_*-d_*)\prod_{i=1}^N(1+\eta_i/11)^{-1}<1/40 .
\]
Iterate (8) and use \(K_m\le2z_m\). This version needs absolute certified inequalities throughout. It stays meaningful when \(-\log a_h(\infty)\) is tiny or zero. The use of the same transfer in the list is essential.

With (3) alone, writing \(R=e^{\eta d_*} L_h^\eta\), when \(0<R<1\) it suffices to certify
\[
                   \bar e\le \frac{1-\sqrt{1-R^2}}2 .
\]
This error threshold is asymptotic to \(R^2/4\) at small \(R\). When \(R\ge1\) the trivial upper bound one already suffices. For a certificate from (4), a bound on its positive loss by \(R\) is enough.

### 5. Where an apparent test can fail

**An unrefreshed opposite slice.** The endpoint \(X^1\) of full heat can depend on the original opposite field after conditioning on \(X^0\). For example take the scalar nearest-neighbor Gaussian ring of YM-R366 Section 9 with precision \(D=t(\Delta_{\rm lat}+\mu^2 I)\), \(\Delta_{\rm lat}\) the nonnegative circular Laplacian and \(\mu>0\). Write \(G=D^{-1}\). Under ordinary stationary gradient heat, the conditional covariance of the original \(Y\) and \(X(s)\) given \(X\) is
\[
       (G e^{-sD})_{r0}
            -\frac{G_{r0}}{G_{00}}(G e^{-sD})_{00}.
\]
It is zero at \(s=0\) but its derivative there is \(G_{r0}/G_{00}>0\). The strict positivity follows by expanding the inverse in powers of the nonnegative nearest-neighbor adjacency divided by \(2+\mu^2\), since the ring is connected. Thus the desired conditional independence can fail even with a reversible gradient heat and a positive transfer. The calculation does not assert a value of this covariance for the Wilson law.

For a more extreme finite control, take independent uniform states on a ring of any even length at least four, from the constant transfer one on \(n\) states with uniform reference. The correct experiment always has \(a_h(s)=1\). As a reversible stochastic evolution swap the time-zero and opposite coordinates at the events of a rate-one Poisson process. With probability \(p=(1-e^{-2s})/2\) the net permutation is a swap, by the odd-count probability. Now incorrectly take \(Y_*\) from the original opposite coordinate and order the two anchors by the fair bit. On the event of a swap and distinct values the anchor **different** from \(Y_*\) is the original one. At all ties guess fairly. This gives error \((1-p(1-1/n))/2<1/2\) when \(s>0,n>1\), contradicting (3) if the wrong protocol is passed off as the specified one. This reversible swap example illustrates data leakage in a finite control.

**A weak classifier or a constant label.** On \(n\) states with uniform reference use \(T=\Pi+\lambda(I-\Pi)\), where \(\Pi\) averages and \(0<\lambda<1\). It has strictly positive kernel and positive spectrum. At fixed \(h\), \(F_h\) has diagonal one and off-diagonal \((1-\lambda^h)/(1+(n-1)\lambda^h)\). The independent affinity tends to \(1/n\) as \(\lambda\uparrow1\). Yet the constant decision has error \(1/2\) and a constant output label makes the two observed bit laws identical. At \(\lambda=0\) the independent affinity is one, with the same constant decision and label results. A certified upper bound on a specific rule's error cannot be reversed into a lower bound on optimal error.

**Rare errors.** At an error threshold \(\delta\), even zero observed errors in \(N\) fresh independent binary trials occurs with probability \((1-\delta)^N\) at the threshold. For this outcome alone to reject error at least \(\delta\) at level \(\alpha\) by the zero-count test requires
\[
                      N\ge\frac{\log(1/\alpha)}{-\log(1-\delta)}.
\]
When \(R\) in Section 4 is exponentially small, the sufficient threshold from the hard decision can be exponentially small too. This is a limitation of that certificate. It gives no universal sample lower bound for all other possible estimators. Reusing training samples, correlated paths or selecting thresholds after inspection requires its own error analysis.

## Not done / not checked

GAP: No physical row classifier, successful-tag overlap estimate or certified reconstruction bound is supplied. The time comparison is conditional on YM-R366. These are implications about probability laws and require the specified directions of the error bounds. A favorable classification score on a different experiment or a small empirical error without uncertainty control does not establish a strip hit, continuum construction or physical mass gap.

## Resume here

Check that the observed field is conditionally regenerated in the bit experiment. Keep the finite-heat upper certificate and the independent lower certificate separate. For a proposed finite record, identify whether it is a postprocessing of the actual row, a product reconstruction of the ring pair, or both. Only then apply (2) on a fixed-geometry list.
