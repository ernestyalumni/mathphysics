# YM-R222 | Capped likelihoods and a quadratic reference budget

## Result

On one periodic Wilson field an ordinary unconditioned Poincaré inequality gives an entropy estimate for input densities bounded by \(e^R\). The length for a fixed contraction factor is \(O(1+\sqrt{(2+R)tC_P})\), where \(t\) is the coupling and \(C_P\) is the Poincaré coefficient. It suffices to test invariant functions.

For the actual screening pair of YM-R209 we control high likelihoods by conditioning on their survival to the next pair of layers. Each reduction of the log threshold by a factor two costs a distance proportional to the square root of the threshold. A geometric sum of these distances removes the logarithmic loss from applying one capped estimate to the whole input information.

In particular at time period \(m=LM\) and spatial sides \(2m\), an unconditioned \(C_P\le A M^2/t\) and a suitable upper bound on \(K(bM;m)\) suffice on the same ring. At fixed \(A,b\) the allowance for \(K(bM;m)\) grows quadratically in \(L\), with an explicit small coefficient. This is a condition in the **larger spatial volume**. The cubic spatial comparison from one bounded smaller reference alone does not supply it.

## Labels

**conjectured**. Paper argument using the Gaussian observations and Fisher bound of YM-R216, the conditional entropy comparison of YM-R215, and the product majorant in YM-R173 and YM-R209. No measurement or formal replay. Both physical bounds in the application remain open.

## Evidence

### 1. The setting and the finite test

Use the periodic fundamental \(SU(2)\) Wilson probability \(\mu\) with normalized Haar, product unit round metrics and plaquette weights \(e^{-t(1-\operatorname{ReTr}U_p/2)}\), \(t>0\). The time period is \(m=2l\ge8\), and all spatial sides are \(2m\). Let \(C_0=X\) and \(C_l=Y\) be the spatial fields at zero and at the opposite time. Let \(C_j\) for \(0<j<l\) be the pair of spatial fields at \(j,-j\). Assume
\[
           \operatorname{Var}_\mu F\le C_P\int|dF|^2d\mu             \tag{1}
\]
for smooth functions invariant under all site gauges, with \(C_P>0\). No tilted or pinned law is tested. Write
\[
           b_0=\sqrt{(8\sqrt{28}/\pi)t C_P},\qquad b_*=\max(1,b_0).
\]
For the projected transfer \(T\) with top eigenvalue \(\lambda_0\) at these spatial periods put
\[
   S_j=\operatorname{Tr}(T/\lambda_0)^j,\qquad
   K(j;m)=2\log S_j-\log S_{2j},\qquad K_m=K(m;m).
\]
Fix an integer \(1\le r<l\). Define
\[
       K_0=2\log S_r-\log S_m,\qquad R_0=\max\{1,4K_0\}.
\]
Here \(K_0\) is the logarithm of an upper bound on a product majorant's integral. It does not denote a strip at width zero. One finite sufficient test is
\[
 \boxed{\displaystyle
 l-r\ \ge\ \lceil42b_*\sqrt{R_0}\rceil+\lceil196b_*\rceil
       \quad\Longrightarrow\quad
       I(X;Y)<1/100,\qquad K_m<1/50 .}                             \tag{2}
\]
The numerical constants are conservative. We may replace \(K_0\) by any larger value, including \(2K(r;m)\).

### 2. A capped variational problem

For a field probability \(\nu\), write \(\mathcal D(\nu)=D_{\rm KL}(\nu\Vert\mu)\) and \(H_\nu(W)=D_{\rm KL}(\nu_W\Vert\mu_W)\), in nats. A density \(h=d\nu/d\mu\) is **capped at \(R\)** if \(h\le e^R\) almost everywhere. We use invariant densities, including densities with zeros.

For \(j\) from \(u\) to \(v-1\), \(1\le u<v\le l\), use the two-arm Gaussian cut \(Z_{j,s}\) of YM-R216 Sections 2–4. Briefly, list the two old spatial fields \(x_j\) and the two new ones \(y_j\) transported by the temporal links \(g_j\) outward across the cut. Duplicate the last spatial field before its two transports. The weight across the cut is proportional to \(e^{t x_j\cdot y_j}\), and
\[
         Z_{j,s}=\sqrt t\,e^s x_j+\sqrt t\,e^{-s}y_j+G
\]
uses fresh standard Gaussian noise in the real coordinates. Under the reference law the banks through \(C_j\) and starting with \(g_j,C_{j+1}\) are independent given \(Z_{j,s}\). This follows by exact cancellation of the bilinear term. The spatial layers are a Markov chain after integrating temporal links.

For a bounded compactly supported nonnegative weight \(w\) on the real line with integral one, put
\[
 \begin{split}
     Q_w&=\int w(s)^2(2e^{2s}+14e^{-2s})\,ds,\\
     \Phi_w(\nu)&=\sum_{j=u}^{v-1}\int w(s)H_\nu(Z_{j,s})\,ds .
 \end{split}
\]
We prove for every invariant \(\nu\) capped at \(R\ge0\) that
\[
             \Phi_w(\nu)\le
                  \sqrt{2t C_P(2+R)Q_w}\,\mathcal D(\nu).          \tag{3}
\]
At \(R=0\) the only such law is \(\mu\).

Here are the inputs from YM-R216, preceding any use there of a logarithmic Sobolev hypothesis. Given \(\nu\), let \(F_\nu\) be the sum over these cuts and the \(w(s)\,ds\) integral of
\[
     \mathbb E_G
          \log\frac{d\nu_{Z_{j,s}}}{d\mu_{Z_{j,s}}}
                   (\sqrt t\,e^s x_j+\sqrt t\,e^{-s}y_j+G) .
\]
It is smooth, bounded at fixed volume and weight support, and invariant for invariant \(\nu\). Under gauge transformations both lists transform by the same orthogonal actions on the old slices. For every competitor \(\zeta\),
\[
  \Phi_w(\zeta)\ge\int F_\nu\,d\zeta,\qquad
  \Phi_w(\nu)=\int F_\nu\,d\nu,\qquad
  \int|dF_\nu|^2d\nu\le4t Q_w\mathcal D(\nu).                       \tag{4}
\]
The first difference is a sum of relative entropies between output laws. The last inequality is YM-R216 (3) and (6). In particular it is valid for arbitrary finite-entropy inputs before optimization. The integrated squared output scores cost at most \(4\mathcal D(\nu)\) by conditioning on the right and left data separately and charging the reverse and forward conditional divergences. At fixed \(s\), each spatial coordinate enters at most twice and each temporal rotation acts on six links with each transported link counted at both ends. This gives the indicated weight in \(Q_w\) after Cauchy–Schwarz. There is no derivative of the original input density in (4).

For \(R>0\) maximize \(\Phi_w(\nu)-\alpha\mathcal D(\nu)\), \(\alpha>0\), over invariant probabilities capped at \(R\). The cap is weakly closed since domination by \(e^R\mu\) can be tested on nonnegative continuous functions. The space is compact and relative entropy is lower semicontinuous. The output entropies are continuous under weak convergence by the bounded shifts on the weight support, with a common Gaussian tail bound and at most linear growth of log ratios. Thus a maximizer exists. By (4), a maximizer \(\nu\) also maximizes \(\int F_\nu\,d\zeta-\alpha\mathcal D(\zeta)\) on this class. Its density is
\[
          h_\nu=\exp\!\left(\min\{R,F_\nu/\alpha-c\}\right).         \tag{5}
\]
Indeed choose \(c\) by continuity to make the integral one. The possible limiting integrals as \(c\) increases are \(e^R>1\) and zero. Pointwise optimization over \(0\le z\le e^R\) of
\(zF_\nu-\alpha z\log z-\alpha(c-1)z\) gives (5) uniquely, and the density is invariant. This argument does not assume differentiability of the minimum.

For every normalized \(0\le h\le e^R\),
\[
       \int h\log h\,d\mu\le (2+R)\int(\sqrt h-1)^2d\mu
                            \le 2(2+R)\operatorname{Var}_\mu\sqrt h .
\]
The function \(2x^2\log x-x^2+1\) and its first derivative vanish at one. Its second derivative \(4(1+\log x)\) is at most \(4+2R\) up to \(e^{R/2}\). Use Taylor's inequality and continuity at zero. The second bound follows by expanding both expressions and using \(\int h=1\).

Apply (1) at (5) by approximating \(\min(R,z)\) from below by
\(-\varepsilon\log(e^{-R/\varepsilon}+e^{-z/\varepsilon})\). Its derivative in \(z\) lies in \([0,1]\) and the error is at most \(\varepsilon\log2\). The exponentials of half the smooth approximations converge uniformly to \(\sqrt{h_\nu}\), and their squared gradients are bounded by \(h_\nu|dF_\nu|^2/(4\alpha^2)\). Therefore
\[
       \mathcal D(\nu)\le
        \frac{(2+R)C_P}{2\alpha^2}\int |dF_\nu|^2d\nu
          \le\frac{2(2+R)C_P t Q_w}{\alpha^2}\mathcal D(\nu).
\]
When the last coefficient is less than one the maximum is zero. Decreasing \(\alpha\) to the threshold proves (3). The square roots used in applying Poincaré concern only (5), even if the initial competitors vanish on large sets.

### 3. Consequences at two layers

Let
\[
              \beta_R=b_0\sqrt{2+R},\qquad
              \eta_R(d)=\min\{1,e(1+1/\beta_R)^{-d}\}.
\]
The weights proportional to \((2e^{2s}+14e^{-2s})^{-1}\) on growing symmetric bounded intervals have \(Q_w\to4\sqrt{28}/\pi\), by the substitution \(x=e^{2s}\). We only pass to this limit after using a lower bound on the output entropies valid for every \(s\).

First take a density \(h(C_u)\) capped at \(R>0\), with \(\nu=h\mu\). Write \(H_j=H_\nu(C_j)\) for \(j\ge u\). These decrease by data processing. At any \(k\ge u\) restart with the density \(\mathbb E_\mu[h\mid C_k]\). This preserves the subsequent marginal laws by the Markov property. The new density is still capped at \(R\) and invariant. For \(j\ge k\), the reference independence of the banks given \(Z_{j,s}\) implies that the channel from that observation to \(C_{j+1}\) is unchanged by this left-bank tilt. Thus the restarted observation entropy is at least \(H_{j+1}\). Inequality (3) gives
\[
       \sum_{j=k+1}^v H_j\le \beta_R H_k,\qquad
       H_v\le\eta_R(v-u) H_u .                                     \tag{6}
\]
For the second inequality, \(T_k=\sum_{j=k}^v H_j\) satisfies \(T_{k+1}\le \beta_R T_k/(1+\beta_R)\) and \(T_{u+1}\le \beta_R H_u\). If \(d=v-u\ge q=\lceil \beta_R\rceil\), then \(q H_v\le \beta_R(1+1/\beta_R)^{-(d-q)}H_u\). For \(q-1<\beta_R\le q\) the prefactor \(\beta_R(1+1/\beta_R)^q/q\) increases up to \((1+1/q)^q\le e\). When \(d<q\) the unit bound suffices. This recovers the restart argument of YM-R216 for a class preserved by conditioning.

Second, for **any** invariant field probability \(\zeta\) capped at \(R>0\), regardless of which layers its density uses,
\[
        (v-u)\big(H_\zeta(C_u)+H_\zeta(C_v)-\mathcal D(\zeta)\big)
                                        \le \beta_R\mathcal D(\zeta).   \tag{7}
\]
Append the original observation channel at one intervening cut to both field laws, preserving their divergence. Given the observation, under the reference the endpoint law is a product. The conditional divergence at the two ends dominates the sum of the two conditional marginal divergences. Splitting at the observation and projecting gives
\[
       H_\zeta(C_u)+H_\zeta(C_v)
                         \le \mathcal D(\zeta)+H_\zeta(Z_{j,s}).
\]
This is the endpoint comparison in YM-R215. Use it in (3) with the indicated weights to get (7). In particular one can use (7) **after conditioning on an output event**, where the one-bank argument of (6) need not apply.

### 4. The cost of a high output likelihood

For \(1\le u<v\le l\) take any invariant input density \(h(C_u)\) with \(\nu=h\mu\). Let \(g(C_v)=\mathbb E_\mu[h\mid C_v]\). The following tail estimate has no cap assumption on the whole input. For \(z\ge1\) and \(v-u\ge11b_0\sqrt z\),
\[
               \nu(\log g>z)\le\nu(\log h>2z)+e^{-z/2}.            \tag{8}
\]
To prove it take \(E=\{g>e^z\}\), \(F=\{h\le e^{2z}\}\) and \(p=\nu(E\cap F)\). Suppose \(p\ge e^{-z/2}\). Then \(\zeta=\nu(\cdot\mid E\cap F)\) is invariant and capped at \(R=5z/2\), so \(\mathcal D(\zeta)\le 5z/2\). The reference probability of \(E\) is at most \(e^{-z}\), since \(g\) has mean one. Hence \(H_\zeta(C_v)\ge z\). At the input end,
\[
          \mathcal D(\zeta)-H_\zeta(C_u)
                   \le D_{\rm KL}(\zeta\Vert\nu)=\log(1/p)\le z/2 .
\]
Indeed the conditional field law given \(C_u\) is the same for \(\nu\) and \(\mu\) on the support of \(\zeta\), and the input marginal contribution to \(D_{\rm KL}(\zeta\Vert\nu)\) is nonnegative. The parenthesis in (7) is therefore at least \(z/2\), giving
\[
          v-u\le5b_0\sqrt{2+5z/2}
                           \le 5\sqrt{9/2}\,b_0\sqrt z<11b_0\sqrt z .
\]
This contradicts the distance hypothesis and proves (8).

For any distance, including zero, projection alone gives
\[
                  \nu(\log g>z)\le\nu(\log h>z/2)+e^{-z/2}.        \tag{9}
\]
On \(\{g>e^z,\ h\le e^{z/2}\}\) integrate the input density against the reference and use \(\mu(g>e^z)\le e^{-z}\). Estimates (8) and (9) also hold after averaging different input densities with fixed weights.

### 5. Starting with the actual screening pair

Let \(P\) be the joint law of \(X,C_r\), \(P_X,P_r\) its marginals. Its density relative to slice Haar is
\[
   \frac{T^r(x,c_+)T^r(x,c_-)T^{m-2r}(c_+,c_-)}
        {\operatorname{Tr}T^m}.
\]
By the product majorant of YM-R173 and YM-R209 there are probabilities \(Q_X,Q_r\) with
\[
                         P\le e^{K_0} Q_X\otimes Q_r .
\]
Indeed bound each of the first two kernels by the geometric mean of its two diagonals, by operator positivity. The remaining pair factor has integral at most \(\lambda_0^{m-2r}\operatorname{Tr}T^r\) by the operator norm, and the \(x\) factor has integral \(\operatorname{Tr}T^r\), before the common normalizer. Normalize both factors. All densities here are strictly positive and continuous at fixed volume. In particular \(K_0\ge0\) and \(I(X;C_r)\le K_0\).

For \(r\le j\le l\) let \(h_{x,j}=dP_{C_j\mid X=x}/dP_{C_j}\), where all marginals refer to the actual ring. Define
\[
             \tau_j(z)=\Pr\{\log h_{X,j}(C_j)>z\}.
\]
These probabilities are under the actual joint law. At \(r\), the pointwise log likelihood is at most
\[
               K_0+\log\frac{dQ_X}{dP_X}(X)
                           +\log\frac{dQ_r}{dP_r}(C_r).
\]
Each density ratio on the right has mean one under its own true marginal, so
\[
                    \tau_r(z)\le 2e^{-(z-K_0)/2}
                                   \qquad(z\ge K_0).                \tag{10}
\]
This bound needs no independence of those ratios. For each \(x\), \(h_{x,j}\) is invariant under gauge transformations of its layer, since these fix \(X\). For \(v>u\ge r\) the tilted law \(h_{x,u}\mu\) has precisely \(h_{x,v}\) as output density at \(C_v\) by the reference Markov property. Thus (8) and (9) apply with averaging measure \(P_X\), with no change of source weights when restarting.

After a distance \(j-r\ge\lceil42 b_*\sqrt{R_0}\rceil\) we claim
\[
              \tau_j(z)\le5e^{-z/8}\quad(z\ge1),\qquad
                              I(X;C_j)\le41 .                     \tag{11}
\]
If \(z\ge R_0\), (9) and (10) give \(\tau_j(z)\le 2e^{-z/8}+e^{-z/2}\), since \(K_0\le z/4\). If \(1\le z<R_0\), take \(p\) minimal with \(2^p z\ge R_0\). Starting from \(r\), apply (8) successively at output levels \(2^{p-1}z,\ldots,2z,z\). The total required length is at most
\[
 \begin{split}
   \sum_{i=0}^{p-1}\lceil11 b_0\sqrt{2^i z}\rceil
      &\le12b_*\sqrt z\sum_{i=0}^{p-1}2^{i/2}\\
      &<\frac{12\sqrt2}{\sqrt2-1}\,b_*\sqrt{R_0}
          <42 b_*\sqrt{R_0}.
 \end{split}
\]
Assign any remaining distance to the first step. The subdivision may depend on \(z\) because the terminal marginal is fixed. By (10) the initial term is at most \(2e^{-3\cdot2^p z/8}\). The accumulated errors are at most
\(\sum_{i\ge0}e^{-2^i z/2}\le e^{-z/2}/(1-e^{-z/2})\le3e^{-z/2}\). This proves the tail in (11). Integrating it above one and using the unit bound below one gives the information bound by the positive part of the log likelihood.

### 6. A final capped contraction with the discarded probability restored

We give the truncation step for any \(r\le j<l\). Write \(h=h_{x,j}\) at fixed \(x\), \(\nu=h\mu\). Fix \(R\ge1\), let \(E=\{h>e^R\}\) and \(p_x=\nu(E)\). Restore the removed mass with a constant density by setting
\[
                       \widehat h=h\mathbf1_{E^c}+p_x .
\]
This normalized invariant density is bounded by \(e^R+1\le e^{R+\log2}\) for **every** \(x\). There is no division by a possibly tiny good probability in the cap.

Write \(D(h)=\int h\log h\,d\mu\) for normalized densities, and use the corresponding marginal convention for outputs. Let \(h_g,h_b\) be the normalized good and bad parts of \(h\). Terms of zero weight are omitted. Then \(h=(1-p_x)h_g+p_x h_b\) and \(\widehat h=(1-p_x)h_g+p_x\). Convexity gives
\[
 \begin{split}
    D(\widehat h)&\le(1-p_x)D(h_g)\\
        &=D(h)-\int_E h\log h\,d\mu
                      +(1-p_x)\log(1/(1-p_x))\le D(h),
 \end{split}
\]
using \(R\ge1\) and \((1-p_x)\log(1/(1-p_x))\le p_x\).

Let \(Q f=\mathbb E_\mu[f\mid Y]\). For a mixture of two laws, the average of their divergences to a reference minus the divergence of the mixture is the information about the binary mixing label, between zero and its entropy \(h_2(p_x)\). This is the divergence chain rule after appending the label. Applying it to the two output mixtures, using \(Q1=1\) and data processing for the bad part, gives
\[
 \begin{split}
     D(Qh)&\le (1-p_x)D(Qh_g)+p_xD(Qh_b)\\
           &\le D(Q\widehat h)+h_2(p_x)+p_x D(h_b)\\
           &\le \eta_{R+\log2}(l-j)D(h)
                                  +\int_E h\log h\,d\mu+2h_2(p_x).
 \end{split}
\]
Here \(p_xD(h_b)=\int_E h\log h\,d\mu+p_x\log(1/p_x)\). The final line uses (6). Endpoint cases \(p_x=0,1\) satisfy the same bounds by the zero-weight convention.

Average over \(P_X\) and use concavity of the binary entropy. Since \(\int p_x\,dP_X=\tau_j(R)\), the full inequality is
\[
   I(X;Y)\le \eta_{R+\log2}(l-j)I(X;C_j)
          +R\tau_j(R)+\int_R^\infty \tau_j(z)\,dz
          +2h_2(\tau_j(R)).                                         \tag{12}
\]
Every tail term is under the original source and screening law. This also gives a direct test without (10) when an independent bound on that tail is available.

In (2) choose \(j=r+\lceil42 b_*\sqrt{R_0}\rceil\). With (11) and \(R=160\), the two terms involving the tail before the binary entropy sum to at most \(5(160+8)e^{-20}\). For \(p\le5e^{-20}\), \(h_2(p)\le p(1+\log(1/p))\le5(1+20)e^{-20}\). Also
\(1+\beta_{160+\log2}\le14 b_*\), so \(\eta_{160+\log2}(l-j)\le e^{-13}\) by \(\log(1+1/\beta)\ge1/(1+\beta)\). Therefore
\[
                    I(X;Y)\le41e^{-13}+1050e^{-20}<1/100 .
\]
For the last inequality even \(e>2\) suffices. By YM-R173 (2), \(K_m\le2I(X;Y)\). Indeed the density of \(X,Y\) is \(T^l(x,y)^2/\operatorname{Tr}T^m\) against slice Haar. Its affinity with the product of its marginals is at least \(e^{-I(X;Y)/2}\) by Jensen and at most \(1/\sqrt{S_m}\) by the operator norm. Thus \(I(X;Y)\ge\log S_m\) and \(S_{2m}\ge1\) gives the comparison. This proves (2) and in particular \(K_m<\log(53/50)\).

As an additional rate after the first distance in (11), let \(x=(l-j)/b_*\to\infty\). Setting \(R=x^{2/3}\) in (12) gives \(I(X;Y)\le C\exp(-c x^{2/3})\) for numerical \(c,C>0\). Indeed \(1+\beta_{R+\log2}\le C b_*\sqrt R\) for \(R\ge1\), and the last three terms are \(O((1+R)e^{-R/8})\) for large \(R\). This concerns the screened information. It is not a uniform bound on entropy contraction for unrestricted input likelihoods.

### 7. Physical scales and comparison with the other tests

Let \(t\sim a\log M\) with \(a>0\), \(m=LM\) even, \(r=bM\), and \(L>2b\) positive integer multipliers. Take \(A>0\) fixed and \(c_A=\sqrt{8\sqrt{28} A/\pi}\). Under (1) with \(C_P\le A M^2/t\), \(b_*\le c_A M\) eventually. The distance test is monotone in this coefficient. Since \(1\le S_{2r}\le S_r\) and \(S_m\ge1\),
\[
                  K_0\le 2K(r;m).
\]
At any one fixed \(L\), a sufficient condition along arbitrarily fine common hits of (1) and \(K(r;m)\le D_L\) is
\[
         L/2-b> c_A\big(42\sqrt{\max(1,8D_L)}+196\big).             \tag{13}
\]
At fixed multiplier the strict margin absorbs both integer ceilings once the mesh is sufficiently fine. In particular it suffices to have such joint hits at each of arbitrarily large fixed \(L\), with common \(A,b\) and
\[
            \limsup_{L\to\infty}\frac{D_L}{(L/2-b)^2}
                         <\frac{1}{8\cdot42^2 c_A^2}
\]
along those multipliers. Then one fixed \(L\) gives arbitrarily fine six-percent hits. A subquadratic \(D_L=o(L^2)\) suffices without a logarithmic correction.

For comparison, a single use of (6) at cap of order \(D_L\), starting with information of order \(D_L\), would pay a factor of order \(D_L\) before exponential decay in \(L/\sqrt{D_L}\). The successive threshold argument (8)–(11) removes this initial factor at distance \(O(b_*\sqrt{1+K_0})\). A transfer gap \(\gamma\ge c/M\) used only through
\[
      S_m-1\le e^{-(m-r)\gamma}(S_r-1)
                    \le e^{-(m-r)\gamma}\big(e^{K(r;m)}-1\big)
\]
gives a linear allowance in \(L\) for the log cost. Here (1) concerns relaxation for the generator acting on the entire periodic field. In particular slow equilibration of even one gauge-invariant collective variable under this dynamics could make (1) expensive while leaving the cost of a single thermal mode small. These are comparisons of the sufficient estimates. They do not identify a Poincaré inequality on the original ring with a transfer gap.

YM-R165 and YM-R209 give \(K(r;m)\le(2m/r-1)^3 K_r\), with \(K_r\) at spatial sides \(2r\). For \(b\) fixed, one common finite upper bound on \(K_r\) gives a cubic allowance in \(L\). It does not imply (13) for large \(L\). YM-R209 instead uses posterior relaxation with an exceptional information charge, and YM-R216 uses unconditioned entropy control for the larger input range. The stationary entropy and pressure tests in YM-R215, YM-R217 and YM-R218 concern different laws or tests. Here (1) and all the likelihoods in the proof refer to a single periodic field. The exceptional events are accounted for by their actual probabilities and information, with no assumption on relaxation conditioned on those events.

## Not done / not checked

GAP: the unconditioned invariant Poincaré bound at this scale is open, as is the required log cost at the larger spatial size. Neither is inferred from the smooth comparison examples. The obstruction of YM-R220 to arbitrary bounded-divergence inputs is consistent with this argument. A bound on divergence alone does not give the product domination and starting tail in (10). There is no unconditional physical strip estimate or continuum mass gap here.

## Resume here

Seek a better estimate of the actual screening tail than the cubic spatial upper bound on the log majorant. Formula (12) permits direct control of discarded information, and (8) charges the cost of retaining a high threshold on each subinterval.
