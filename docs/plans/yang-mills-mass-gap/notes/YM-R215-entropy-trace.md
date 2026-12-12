# YM-R215 | From an unconditioned entropy inequality to the entire transfer trace

## Result

Take the stationary Wilson chain at a fixed spatial torus and coupling \(t>0\). Suppose a logarithmic Sobolev inequality with coefficient \(C\) holds for invariant functions of a stretch of \(n\) crossings, including its temporal links, with the unit round metrics. A common such coefficient on the unconditioned four-dimensional law along arbitrarily long periods suffices. For the projected stationary transition \(P\) and its probability measure \(\pi\), put
\[
 I=\frac{\pi_{\rm circ}}{6\sqrt3},\qquad
 \ell=\sqrt{2Ct/I},\qquad S_j=\operatorname{Tr}(P^j)
\]
where \(\pi_{\rm circ}=3.14159\ldots\) is the circle constant. We obtain
\[
 \begin{split}
 \|P^n f\|_{1+1/\delta}&\le\|f\|_{1+\delta}
                           &&(\ell/n\le\delta<1),\\
 \log S_{2r+n}&\le\frac{2\delta}{1+\delta}\log S_{2r}
                           &&(r\ge1\ \text{integer}).
 \end{split}                                                       \tag{1}
\]
The norms are in the stationary measure. Iteration below uses even \(n\). The coefficient \(C\) can depend on \(n\). The estimate acts on the logarithm of the **whole thermal trace** and charges the number of modes. All results in (1) require only a single law at the stated coupling and spatial size.

As in YM-R209, a common finite bound on the cost at one fixed physical width is then enough together with a suitable relaxation estimate. Here that second input can be a logarithmic Sobolev inequality on an **unconditioned** block at a larger spatial size. We do not assume inequalities on any individually tilted or pinned law. The new ingredient is an entropy estimate for a family of Gaussian observations, proved by optimizing over changes of the path law and charging the two directions of each conditional relative entropy separately.

## Labels

**conjectured**. Paper proof, using the stationary transfer and Gaussian disintegration of YM-R193. The finite spatial comparison in the application is YM-R165 (1). Sections 2 and 4 use established information inequalities. For the Gaussian identity see S. Verdú, *Mismatched estimation and relative entropy*, IEEE Transactions on Information Theory 56 (2010), 3712–3720, DOI 10.1109/TIT.2010.2050800, with signal to noise ratio equal to the squared amplitude. For the entropy and product-norm duality see E. A. Carlen and D. Cordero-Erausquin, *Subadditivity of the entropy and its relation to Brascamp–Lieb type inequalities*, arXiv:0710.0870, Theorem 2.1. We give the needed arguments here and make no priority claim. The unconditioned entropy coefficient and the absolute reference bound at physical running are both open. No numerical measurement, kernel replay or claim of a mass gap.

## Evidence

### 1. Stationary law and observations

Take the fundamental \(SU(2)\) Wilson law with face factors \(\exp[-t(1-\operatorname{ReTr}U_p/2)]\), periodic spatial directions of even lengths at least four and \(V\) spatial sites. Identify spatial configurations with \(3V\) unit quaternions in \(\mathbb R^{12V}\). Take normalized Haar on all links. In the notation of YM-R193 (7), the probability law \(\mu\) on \(X_0,h_0,X_1,\ldots,h_{n-1},X_n\) is
\[
 \frac{\psi_0(x_0)\psi_0(x_n)}{\lambda_0^n}
       \prod_{i=0}^{n-1}D(x_i,h_i\cdot x_{i+1})\,
                        \prod_{j=0}^n dx_j\prod_{i=0}^{n-1}dh_i .
                                                                    \tag{2}
\]
Here \(h_i\) is the temporal link layer, a site rotation acting as \((h\cdot x)_{v,k}=h_v x_{v,k}h_{v+k}^{-1}\).
The spatial half-weight \(a(x)\) is the exponential of minus \(t/2\) times the sum of the spatial face prices. Put \(D(x,y)=a(x)e^{t(x\cdot y-3V)}a(y)\) and \(T(x,y)=\int D(x,h\cdot y)\,dh\). Write \(\lambda_0,\psi_0\) for their common top eigenvalue and normalized positive invariant eigenfunction. The reversible transition \(P\) is the ground transform of \(T\) with marginal \(\pi(dx)=\psi_0(x)^2 dx\). In particular its row density \(p(x,y)=T(x,y)/(\lambda_0\psi_0(x)\psi_0(y))\) against \(\pi\) is bounded, strictly positive and invariant under independent site rotations on either argument. The spectrum is nonnegative by the positive tensor series for \(D\) and commutation with gauge projection. In particular \(S_j\ge1\) and \(S_j\) decreases weakly in \(j\). The endpoint factors \(\psi_0\) in (2) are essential. An entropy estimate for a free-boundary Wilson block would require a separate argument to give (3). We write \(p_j\) for the corresponding density of \(P^j\).

For an invariant smooth test of the original path, assume
\[
 \operatorname{Ent}_\mu(F^2)\le 2 C\int |dF|^2\,d\mu,\qquad
 \operatorname{Ent}_\mu H=\int H\log H\,d\mu
                      -\left(\int H\,d\mu\right)\log\int H\,d\mu .
                                                                    \tag{3}
\]
Invariance means invariance under site gauges at every layer, rotating spatial links and acting from the two ends on temporal links. If the same inequality holds for invariant tests on periodic laws along an unbounded sequence of periods, apply it to the given block test first, then let the period grow at this fixed volume and coupling. The strictly positive kernel has simple top eigenvalue by the positive eigenfunction argument of YM-R193 Section 2. All other ratios are strictly smaller than one. Trace summability gives \(S_N\to1\) by dominated convergence as the time period \(N\) grows. The omitted transfer power, divided by its top power, tends to the ground projector in Hilbert–Schmidt norm by the same argument on squared ratios. The block kernel is bounded at fixed \(n\), and its gradient-energy and entropy integrands for a smooth test are bounded too. This gives (3) on (2). Directly assuming (3) needs no uniformity in the length of any longer chain.

On crossing \(i\) put \(X=X_i,\ Y=h_i\cdot X_{i+1}\) and use the channel
\[
              Z_{i,s}=A X+B Y+G,\qquad
        A=\sqrt t\,e^s,\quad B=\sqrt t\,e^{-s},
\]
with independent standard Gaussian noise. Only one channel at a time is required. Under (2), \(h_i\) is independent Haar in the pair coordinates \((X,Y)\), whose density is \(\psi_0(x)D(x,y)\psi_0(y)/\lambda_0\). Under the reference law, \(X,Y\) are conditionally independent given \(Z_{i,s}\) since \(AB=t\) cancels the pair interaction in the conditional density. The past through \(X_i\) and the future starting at \(X_{i+1}\) are therefore conditionally independent given \(Z_{i,s}\). Indeed after drawing \(X,Y\) given the observation, \(h_i\) stays independent, and \(X_{i+1}=h_i^{-1}\cdot Y\). The two exterior paths are drawn conditionally at their respective endpoints. In particular \(X_0,X_n\) are independent given every such observation in the reference law.

### 2. A Fisher budget for arbitrary changes of path law

Let \(\nu\ll\mu\), \(\mathcal D=D_{\rm KL}(\nu\|\mu)<\infty\), without assuming the new path is Markov. Always use the original channels with **fresh independent** Gaussian noise. Denote the observation laws by \(\nu_{i,s},\mu_{i,s}\), their density ratio by \(r_{i,s}\), and put
\[
      H_{i,s}=D_{\rm KL}(\nu_{i,s}\|\mu_{i,s}),\qquad
      J_{i,s}=\int|\nabla\log r_{i,s}|^2\,d\nu_{i,s}.
\]
Here and throughout Section 2 the gradient and divergence are in the **Euclidean observation variable** \(z\). The inputs can have singular distributions on a product of spheres, since the differentiated densities are those after addition of nondegenerate Gaussian noise. Tangent gradients only enter the field energy in Sections 1 and 3. Write \(H_j=D_{\rm KL}(\nu_{X_j}\|\pi)\). We claim
\[
       \sum_{i=0}^{n-1}\int_{\mathbb R} J_{i,s}\,ds
                    \le 2(2\mathcal D-H_0-H_n).                     \tag{4}
\]

First recall the elementary channel identity with two input distributions \(Q,R\) on a bounded subset of a Euclidean space. For \(a>0\) let \(Q_a,R_a\) be the laws of \(aX+G\), with posterior means \(m_Q,m_R\). Then
\[
  \frac{d}{d\log a}D_{\rm KL}(Q_a\|R_a)
             =a^2\int |m_Q-m_R|^2\,dQ_a .
\]
Indeed the two densities satisfy \(\partial_{\log a} q=-\operatorname{div}(a q m_Q)\) and the corresponding equation for \(r\), and \(\nabla\log(q/r)=a(m_Q-m_R)\). Differentiation and integration by parts yield the identity. On bounded positive amplitude intervals the shifts are bounded, the log ratios grow at most linearly and the tails are Gaussian. The integral of the right side over all log amplitudes is at most \(D_{\rm KL}(Q\|R)\) by nonnegativity and data processing. We only need the upper bound.

For the observation of a crossing the gradient of the log ratio is
\[
   A\big(\mathbb E_\nu[X\mid Z]-\mathbb E_\mu[X\mid Z]\big)
   +B\big(\mathbb E_\nu[Y\mid Z]-\mathbb E_\mu[Y\mid Z]\big).
\]
For the first squared difference, condition further on \(Y\) and use Jensen. The reference mean is unchanged by this extra conditioning, by conditional independence. At given \(Y=y\), subtract the known shift \(By\) from \(Z\), so the channel identity applies to \(X\mid Y=y\), with amplitude \(A\), and \(d\log A=ds\). The varying subtracted shift introduces no error since the comparison is made at each fixed \(s,y\) before integration. Thus the integral of the mean square of the first term is bounded by
\[
    \mathbb E_{\nu_Y}D_{\rm KL}(\nu_{X\mid Y}\|\mu_{X\mid Y}).
\]
Interchanging \(X,Y\) and using the opposite orientation of \(d\log B\) gives the other directional bound.

For the second term, the conditional cost of \(Y\mid X\) is at most that for \((h_i,X_{i+1})\mid X_i\) by data processing. Summed over crossings, the latter is at most \(\mathcal D-H_0\) by the forward chain rule and convexity, since the reference transition depends only on \(X_i\). For the first term, the reference law of \(X\mid Y,h_i\) depends only on \(Y\). Thus conditioning also on \(h_i\) can only increase the integrated conditional relative entropy by convexity. This gives the cost of \(X_i\mid h_i,X_{i+1}\), bounded by the cost of \((X_i,h_i)\mid X_{i+1}\) by the chain rule. The reversed path gives sum at most \(\mathcal D-H_n\). These arguments use the reference Markov property in both directions and do not assume independence under \(\nu\). Explicitly the two sums of conditional costs are bounded by \(K_\to\le\mathcal D-H_0\) and \(K_\leftarrow\le\mathcal D-H_n\), for the forward and reverse conditional laws respectively. The sum in (4) is at most \(2(K_\to+K_\leftarrow)\) by \(|u+v|^2\le2|u|^2+2|v|^2\). The site rotation derivative is not used in this step.

### 3. A path entropy bound from the invariant inequality

For \(s\in\mathbb R\) set
\[
       L(s)=(e^s+e^{-s})^2+12e^{-2|s|},\qquad w(s)=1/L(s).
\]
Then \(\int w\,ds=I\), by symmetry and \(x=e^{2s}\) on the positive half, giving \(\int_1^\infty dx/((x+1)^2+12)\). We prove for every **gauge-invariant** \(\nu\) of finite relative entropy
\[
        \Phi(\nu)=\sum_{i=0}^{n-1}\int_{\mathbb R}w(s) H_{i,s}\,ds
                 \le\sqrt{2CtI}\,\mathcal D .                      \tag{5}
\]
The proof uses a variational argument. Applying (3) to every observation likelihood one at a time would lose the square-root improvement.

First truncate all integrals to \([-R,R]\) with \(R>0\), writing \(\Phi_R\) for the truncated functional. Fix \(\alpha>\sqrt{2CtI}\). Maximize \(\Phi_R(\nu)-\alpha D_{\rm KL}(\nu\|\mu)\) over all gauge-invariant probabilities on the original path. A maximizer exists. Indeed this set is weakly compact on the compact path space, and relative entropy is lower semicontinuous by its variational formula with continuous tests. The observation laws have Gaussian densities with bounded shifts at fixed volume and \(R\), uniformly over input probabilities. The log ratios have a uniform bound by a constant times \(1+|z|\), since each marginal density is between the minimum and maximum of those Gaussian translates at \(z\). Thus \(\Phi_R\) is bounded and continuous by dominated convergence and weak continuity at each \(s,z\). The maximum is nonnegative since the original path attains zero. The maximizing measure has finite relative entropy.

At a maximizer \(\nu\), write \(b_{i,s}(z)=\log r_{i,s}(z)\) for the log ratios. For a path \(X_\bullet,h_\bullet\) define
\[
 B_\nu=\sum_i\int_{-R}^R w(s)\,
              \mathbb E_G b_{i,s}(A X_i+B h_i\cdot X_{i+1}+G)\,ds .
\]
This is a smooth invariant function of the path. Smoothness follows also by differentiating the Gaussian convolution of the linearly bounded log ratio. Invariance of both path probabilities makes \(b_{i,s}\) invariant under simultaneous site rotations in the observation space. The noise law and the maps at both ends of each crossing have the appropriate equivariance. For every other invariant input \(\eta\),
\[
     \Phi_R(\eta)\ge \int B_\nu\,d\eta,\qquad
     \Phi_R(\nu)=\int B_\nu\,d\nu .
\]
The difference is the integrated relative entropy of the new observation laws against the maximizing observation laws. Hence \(\nu\) also maximizes \(\int B_\nu\,d\eta-\alpha D_{\rm KL}(\eta\|\mu)\). The unique maximizer of this last problem is
\[
             \frac{d\nu}{d\mu}=
        \frac{e^{B_\nu/\alpha}}{\int e^{B_\nu/\alpha}\,d\mu},         \tag{6}
\]
since the right side defines an invariant probability and the deficit is \(\alpha\) times relative entropy to that probability.

Here is the gradient estimate with the tilted path itself in the integral. At fixed \(s\) denote the Gaussian average on crossing \(i\) by \(b_i^*\). Put \(e_i=\mathbb E_G|\nabla b_{i,s}(A X_i+B h_i\cdot X_{i+1}+G)|^2\), a function of the path. Orthogonal projection to the tangent spaces decreases lengths, and Jensen bounds the norm of the Gaussian average of the gradient by \(\sqrt{e_i}\). Old and new spatial derivatives therefore have lengths at most \(A\sqrt{e_i}\) and \(B\sqrt{e_i}\). The two lists separately have disjoint spatial layers. The squared spatial cost of the sum is at most \((A+B)^2\sum_i e_i\). For the temporal derivatives the site rotation on the new slice acts on six incident links, each action having differential of norm one in a unit direction. The sum of these squared derivative costs is at most twelve times the new spatial energy by Cauchy–Schwarz, counting both ends. By simultaneous rotation invariance of the Gaussian average, this same derivative can be calculated with the opposite sign on the old links. Thus the temporal cost is at most \(12\min(A^2,B^2)\sum_i e_i\). This proves pointwise
\[
              \left|d\sum_i b_i^*\right|^2\le t L(s)\sum_i e_i .
\]
Integrate \(w(s)d\sum_i b_i^*\) in \(s\) and apply Cauchy–Schwarz with measure \(w(s)ds\). Integrating now in \(\nu\), each \(e_i\) has integral \(J_{i,s}\), so by (4)
\[
  \int|dB_\nu|^2\,d\nu
       \le t I\sum_i\int_{-R}^R J_{i,s}\,ds
       \le 2t I(2\mathcal D-H_0-H_n)\le4t I\mathcal D .             \tag{7}
\]
Apply (3) to the square root of (6). It yields
\[
              \mathcal D\le \frac{C}{2\alpha^2}
                   \int|dB_\nu|^2d\nu
                      \le \frac{2CtI}{\alpha^2}\mathcal D .
\]
Thus the maximizer has zero relative entropy. The maximum is zero. First decrease \(\alpha\) to \(\sqrt{2CtI}\), then let \(R\to\infty\) by monotone convergence. This proves (5). We have used the unconditioned inequality only on smooth functions of the form in (6). A restricted inequality for those tests at all the required parameters is sufficient.

### 4. From observation entropies to the thermal sum

Conditional independence in (2) gives, for every \(i,s\),
\[
                    H_0+H_n\le\mathcal D+H_{i,s}.                  \tag{8}
\]
Indeed append \(Z_{i,s}\) with the original channel to both path laws. Their relative entropy stays \(\mathcal D\). After projecting onto the two ends and \(Z\), splitting first at \(Z\), the conditional reference distribution of the ends is a product. Conditional relative entropy dominates the sum of the two marginal conditional relative entropies. Therefore the sum of the divergences for \((X_0,Z)\) and \((X_n,Z)\) is at most \(\mathcal D+H_{i,s}\), and projection proves (8). Average (8) over \(i\) with weight \(1/n\) and over \(s\) with probability \(w(s)\,ds/I\). The extra term is \(\Phi(\nu)/(nI)\), so (5) gives
\[
               H_0+H_n\le(1+\ell/n)\mathcal D .                   \tag{9}
\]
Although (5) used invariance of the new law, this is sufficient. For positive bounded invariant slice functions \(f,h\) bounded away from zero, tilt the path by \(f(X_0)h(X_n)\). It is invariant. With \(p=1+\delta\), the Gibbs formula at the two endpoints gives
\[
 \begin{split}
     \log\langle f,P^n h\rangle_\pi
      &=\mathbb E_\nu(\log f(X_0)+\log h(X_n))-\mathcal D\\
      &\le\log\|f\|_p+\log\|h\|_p+(H_0+H_n)/p-\mathcal D\\
      &\le\log\|f\|_p+\log\|h\|_p .
 \end{split}
\]
Approximation, positivity and duality prove the first inequality of (1). Averaging each endpoint over its independent gauge orbit preserves the pairing and decreases the norms, so the same estimate holds on the whole slice space.

For every \(x\) apply this pairing bound with both functions equal to \(p_r(x,\cdot)\). It has integral one. Interpolation of the \(p\)-norm between the first and second norms gives
\[
        p_{2r+n}(x,x)\le\|p_r(x,\cdot)\|_{1+\delta}^2
                        \le p_{2r}(x,x)^{2\delta/(1+\delta)} .
\]
Integrate and use Jensen. The diagonal integral agrees with the trace by the Hilbert–Schmidt identities applied to the two outer factors \(P^r\). This proves (1). If \(n\) is even, iterate the trace estimate as many times as desired, using the same transition and the **same** length \(n\) in (3). Existence of longer blocks with that coefficient need not be assumed.

### 5. One bounded reference and a defect allowance

At physical running \(t\sim a_0\log M,\ a_0>0\), take spatial sides \(2m,\ m=LM\) even, and the reference width \(u=bM\) with positive integers \(L>b\). Write
\[
       K(j;m)=2\log S_j-\log S_{2j},\qquad K_j=K(j;j)
\]
at one common \(t\), with \(u\ge2\). Indeed the periodic integral with time length \(j\) is \(\lambda_0^j S_j\) in these conventions. The ground factor cancels from \(2\log Z_j-\log Z_{2j}\). For \(2r=2\lceil u/2\rceil\), YM-R165 (1) and monotonicity give
\[
       \log S_{2r}\le\log S_u\le K(u;m)
                                 \le (2L/b-1)^3 K_u .               \tag{10}
\]
At that same \(t\) assume \(K_u\le B<\infty\) at spatial sides \(2bM\) and \(C\le A_0 M^2/t\) in (3) at spatial sides \(2LM\) with
\[
 n=2\left\lceil M\sqrt{2 A_0/I}\right\rceil,\qquad
 k=\left\lfloor\frac{m-2r}{n}\right\rfloor .
\]
Here \(A_0>0\). With \(\delta=1/2\) we get
\[
                  K_m\le 2\log S_m
                       \le 2(2/3)^k (2L/b-1)^3 B .                \tag{11}
\]
We only need \(L\) large enough that \(k\ge0\). At fixed \(L\) the ratio before the floor tends to \((L-b)/(2\sqrt{2 A_0/I})\). For fixed \(A_0,B,b\), suppose there are arbitrarily large integers \(L\) such that for every mesh threshold some larger integer \(M\) satisfies these hypotheses simultaneously. A single such \(L\) yields arbitrarily fine hits with \(K_m<1/20<\log(53/50)\), because the geometric decay defeats the cubic prefactor. A common positive density of hits is unnecessary. The argument also applies to \(A_0=A_L\) if \(\sqrt{A_L}\log L/L\to0\), since then \(k/\log L\) grows without bound in the successive limits. For a finite test the actual values in (11) suffice.

One may even use
\[
       \operatorname{Ent}_\mu(F^2)
            \le 2C\int |dF|^2d\mu+\varepsilon\int F^2d\mu          \tag{12}
\]
with a fixed small absolute defect. Indeed take \(\alpha=2\sqrt{CtI}\) in Section 3. At a maximizing tilt, (7) now gives \(\mathcal D\le2\varepsilon\). By data processing \(\Phi_R\le nI\mathcal D\), so the maximum of \(\Phi_R-\alpha\mathcal D\) is at most \(2nI\varepsilon\). The resulting inequality for all invariant inputs is
\[
        H_0+H_n\le (1+2\sqrt{Ct/I}/n)\mathcal D+2\varepsilon .
\]
Take \(n=2\lceil2 M\sqrt{A_0/I}\rceil\) in the physical test. With \(p=3/2\), the logarithm of the endpoint pairing now has an additive \(4\varepsilon/3\). The trace logarithm has the same additive charge per step. The geometric sum of all charges is at most \(4\varepsilon\), so the right side of (11), with \(k\) computed at this new \(n\), increases by at most \(8\varepsilon\). Every fixed \(0\le\varepsilon<1/160\) permits a large enough fixed multiplier. The defect is for the whole test. An extensive defect would not give this conclusion.

### 6. Calibration and limits

For the elementary stationary real Gaussian chain with precision \(t(\Delta+\mu_0^2)\), \(\mu_0>0\), the covariance is proportional to \(e^{-\omega |j|}\) at separation \(j\), where \(\cosh\omega=1+\mu_0^2/2\). This follows from the precision recurrence away from the diagonal. A Gaussian block has logarithmic Sobolev coefficient bounded by its largest covariance eigenvalue, hence by \(1/(t\mu_0^2)\) by restriction of the infinite covariance. For the coefficient, the standard normal entropy inequality follows by differentiating entropy of a positive density under the Ornstein–Uhlenbeck flow. The derivative is minus Fisher information, which is bounded above at time \(s\) by its initial value times \(e^{-2s}\), by the Gaussian convolution formula, gradient commutation and Cauchy–Schwarz. Integrate to equilibrium and apply a linear transformation to the normal. The covariance norm bound follows by taking the reciprocal of the minimum Fourier symbol.

The conditional independence of the same crossing channel holds for the stationary Gaussian pair since the off-diagonal precision is \(-t\). As a separate check of the relevant time scale, the endpoint pairing estimate with \(p=1+\delta\) applied to the exponential of the same nonzero linear test at each end requires \(e^{-n\omega}\le\delta\), by the Gaussian moment formula. Hence \(n\) of order \(\sqrt{t C}\) for fixed \(\delta\) is consistent with this example when \(C=1/(t\mu_0^2)\) and \(\mu_0\) tends to zero. This is a scale check. Section 3 used compact path space.

For a product of \(V\) independent copies with \(\mu_0=c/M\), the full entropy coefficient stays at most \(M^2/(tc^2)\), but at \(m=LM\) the complete trace is \((1-e^{-m\omega})^{-V}\) by the Hermite expansion. Its logarithm diverges as \(V\) grows. This explains the importance of (10). The unconditioned inequality does not in this argument give its own absolute reference bound. The product lacks the Wilson spatial action.

## Not done / not checked

GAP: neither the required invariant entropy inequality nor the reference cost at the physical parameter has been established. The entropy coefficient is required for one block of the stationary law at a particular spatial size, or can be inherited from arbitrarily long unconditioned periods there. It is not obtained by applying the fixed small-coupling estimates at growing \(t\). The proof gives no continuum construction or mass gap.

## Resume here

Test the much smaller class of entropy inputs in (6)–(7), or estimate the entropy of these Gaussian-averaged scores directly. Investigate a corresponding inequality on a finite time circle, and whether repeated use of the observation estimate can improve the contraction in (1).
