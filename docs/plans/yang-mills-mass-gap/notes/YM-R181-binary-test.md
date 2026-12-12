# YM-R181 | A bounded binary posterior test for the physical strip

## Result

On the exact moving Gaussian cuts of YM-R180, use the posterior of a fair binary label. Its variance is at most one and its derivative in the log tilt is twice its mean squared gradient. An averaged Poincaré bound for **just this test**, allowing additive defect \(1/144\) and coefficient \(m/10\), suffices on a set of cuts of measure \(m/4\). There is no logarithmic factor in \(m\) or loss growing with the bare parameter. This is a one-strip criterion. Conversely a six-percent strip hit gives the test after a fixed enlargement. The measure is a particular mixture depending on the time-zero field. Establishing the bound for that mixture remains open.

## Labels

**conjectured**. Paper argument developed with a parallel Codex investigation. It applies YM-R180 to half the triangular discrimination. The divergence and its representation by a binary experiment are elementary and no novelty claim for them is intended. We use the opposite-slice comparison of YM-R13, the exact Wilson lift of YM-R173 and the finite comparisons of YM-R165 and YM-R170. No numerical or continuum inputs.

## Evidence

### 1. The experiment and its symmetry

Use the four-dimensional fundamental Wilson law, time \(m=2l\ge8\), spatial periods \(2m\), parameter \(t>0\) and physical transfer \(T\). Let \(K_m=2\log\operatorname{Tr}T^m-\log\operatorname{Tr}T^{2m}\). For each \(1\le n\le l-2\) use the separate lift in YM-R180 (1). With \(U\) the time-zero field, \(O\) the opposite field, and \(X,Y\) two successive pairs of cuts, the observation
\[
       Z(s)=\sqrt t\, (e^s X+e^{-s}Y)+G
\]
has independent standard Gaussian noise in the real quaternion coordinates. The conditional chain is \(U\to X\to Z(s)\to Y\to O\). Write \(\nu\) for the law of \(U\), \(\mu\) for the law of \(Z(s)\), and \(h_u=dP_{Z(s)\mid U=u}/d\mu\). Dependence on \(n,s\) in the laws is implicit.

Choose a reference \(u\) from \(\nu\) and an independent fair sign \(D_*\). Under \(+1\) draw the observation from the conditional law at \(U=u\). Under \(-1\) draw from the unconditioned law. Given the reference value, the mixture and posterior mean are
\[
        \mu_u(dz)=\frac{1+h_u(z)}2\mu(dz),\qquad
        g_u(z)=\mathbb E[D_*\mid u,z]=\frac{h_u(z)-1}{h_u(z)+1}.
\]
In particular \(\mu_u g_u=0\). These laws and functions are invariant under simultaneous site transformations of both ends of each crossing, independently on the two arms as in YM-R180. The gradient is taken on the **observed Euclidean field** with its original noise scaling. The site invariance does not remove the radial variables.

Set
\[
 H_n(s)=\int \operatorname{Var}_{\mu_u}(g_u)\,d\nu(u)
    =\frac12\iint\frac{(h_u-1)^2}{h_u+1}\,d\mu\,d\nu,\qquad
 E_n(s)=\iint|\nabla g_u|^2\,d\mu_u\,d\nu .
\]
The information \(H_n(s)\) lies in \([0,1]\) regardless of volume. For \(\Phi(h)=(h-1)^2/[2(h+1)]\), \(\Phi''(h)=4/(1+h)^3\), while
\[
            \frac{1+h}2\left|\nabla\frac{h-1}{h+1}\right|^2
                    =\frac{2|\nabla h|^2}{(1+h)^3}.
\]
Thus (3) and (4) of YM-R180 give
\[
  H_n'(s)=2E_n(s),\quad H_n(+\infty)=H_n,\quad
  H_n(-\infty)=H_{n+1},\qquad
  \sum_{n=1}^{l-2}\int_\mathbb R E_n(s)\,ds
                =(H_1-H_{l-1})/2\le1/2 .                       \tag{1}
\]
Here \(H_n\) without a real argument uses the true physical cut at distance \(n\). All endpoint limits in (1) are taken at each fixed box and coupling before any limit in scale.

### 2. A positive cost forces a lower bound at every cut

Let \(B_n(s)=\iint\sqrt{h_u}\,d\mu\,d\nu\) be the affinity with the product of marginals. Pointwise comparison of \((\sqrt h+1)^2/(1+h)\) with 1 and 2 gives
\[
       1-B_n(s)\le H_n(s)\le2(1-B_n(s))\le I(U;Z(s)).
\]
The last inequality is Jensen under the joint law, followed by \(1-e^{-x}\le x\). Affinity increases under a common Markov channel by Cauchy–Schwarz. The conditional channel from \(Z(s)\) to \(O\) maps the joint law to the physical \(U,O\) law and the product to its product. The affinity for \(U,O\) is at most \(e^{-K_m/4}\). Indeed for their common marginal density \(p\) and \(Z_m=\operatorname{Tr}T^m\), the affinity is
\(\langle\sqrt p,T^l\sqrt p\rangle/\sqrt{Z_m}\) by the opposite-slice density. Bound the fourth power by \(\|T\|^{2m}/Z_m^2\le\operatorname{Tr}T^{2m}/Z_m^2\). Therefore
\[
                     1-e^{-K_m/4}\le H_n(s)\le I(U;Z(s)).        \tag{2}
\]
These comparisons also hold at the endpoints. For \(K_m\ge\log(53/50)\), every cut has
\[
                H_n(s)\ge 1-(50/53)^{1/4}\ge3/212>1/72,          \tag{3}
\]
by the tangent bound at 1 for the concave fourth root. This step keeps information on all modes through the partition ratio.

### 3. The finite test

Use counting measure in \(n\) times Lebesgue measure in \(s\) in the window
\[
              \lceil m/4\rceil\le n\le l-2,\qquad |s|\le1.
\]
The test asks that a subset of measure at least \(m/4\) satisfy
\[
                     H_n(s)\le \frac1{144}+\frac m{10}E_n(s).    \tag{4}
\]
It is enough to bound the averaged variance for the specified functions, without a uniform inequality for arbitrary functions or for every \(u\). The window may be too small at the smallest periods. The implication below is conditional on the test being met.

Assume \(K_m\ge\log(53/50)\). Then \(H_n(s)-1/144>0\) everywhere, and on the subset where (4) holds
\[
             \partial_s\log(H_n(s)-1/144)\ge20/m .
\]
The same derivative is nonnegative elsewhere. Integrate successively along the cuts using (1). This gives
\[
          H_{l-1}-1/144\le e^{-5}(H_1-1/144)\le e^{-5}<1/144 .
\]
The last bound follows for instance by summing the series for \(e^5\) through degree ten. Thus \(H_{l-1}<1/72\), contradicting (3). We obtain the strict inequality \(K_m<\log(53/50)\), which implies Six at this same \(m\).

Conversely let Six hold at width \(m_0\ge512\) at this \(t\), and take \(m=4800m_0\). At each cut of the stated window, YM-R180 (7) gives
\[
             H_n(s)\le I(U;Z(s))\le
                         \frac{686}{1699/100}\,400^{-2}<1/144 .
\]
This uses the spatial comparison of YM-R165 and the rate from YM-R170 with the smaller width \(1200m_0\). The full window has measure at least \(m/4\), so (4) holds. At \(t=0\), for which Six holds, use the independent noise observation, giving \(H=E=0\). Hence on a schedule of nonnegative parameters and integer \(M_i\) tending to infinity on any filter, the following tests are equivalent:

* Some fixed positive integer \(L\) gives Six at \(LM_i\) frequently.
* Some fixed positive integer \(L'\) gives even \(m=L'M_i\) meeting (4) with the stated measure frequently.

The test may use a different measurable subset at each hit. The multiplier does not depend on the index.

### 4. What law would have to be controlled?

For clarity one can write the energy without the mixture:
\[
                 E_n(s)=8\iint|\nabla(1+h_u)^{-1/2}|^2\,d\mu\,d\nu.
\]
The corresponding variance in (4) is still the mixture variance of \(g_u\). A Poincaré inequality for \(\mu\) on \((1+h_u)^{-1/2}\) does not directly control this variance. For example let a single likelihood ratio be \(1-d\) off a set of probability \(p\) under \(\mu\) and \(1-d+d/p\) on that set, \(0<d<1\). Its integral is one. As \(p\to0\), the unconditioned variance of \((1+h)^{-1/2}\) tends to zero while \(\frac12\int(h-1)^2/(h+1)\,d\mu\to d/(2-d)\). An ensemble with the right average likelihood is obtained on a circle by translating the exceptional interval uniformly. This example addresses the algebraic change of measure alone. It is not a Wilson realization.

## Not done / not checked

GAP: the finite estimate (4) has not been proved for the actual posterior ensemble at a physically tuned sequence. A large likelihood ratio on a small part of the observation space can substantially affect the mixture. A finite cutoff or a center-sector restriction alone does not establish (4). The physical seed and continuum mass gap remain open.

## Resume here

Test a variance bound in the unmixed law with explicit likelihood-tail control. Seek a direct estimate in the mixture using the gauge-invariant posterior and its Euclidean gradient with the precise noise normalization.
