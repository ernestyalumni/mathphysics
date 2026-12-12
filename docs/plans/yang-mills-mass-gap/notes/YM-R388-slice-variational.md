# YM-R388 | A stationary variational bound on one slice gives a transfer contraction

## Result

Use the same finite ordinary Wilson field as in YM-R386, of even time period \(m=2r\ge4\), spatial periods \(2n,2n,2n\), coupling \(t>0\) and law \(\mu\). Denote the spatial slice at Euclidean time zero by \(X\) with marginal \(\rho\), and the opposite slice by \(Y\). At these spatial periods let \(T\) be the projected positive transfer. Use
\[
 S_j={\rm Tr}(T/\|T\|)^j,\qquad z_j=\log S_j,\qquad
 K(j;n,t)=2 z_j-z_{2j},\qquad b=z_{m-2k}-z_m,\qquad 1\le k<r ,
\]
where \(k\) is integer. Put \(\ell_0(x,y)=d\mu_{Y\mid X=x}/d\rho(y)\). Define
\[
  \Phi_\infty=-\log\int\left(\int\sqrt{\ell_0(x,y)}\,d\rho(x)\right)^2d\rho(y).
\]
This is the negative log mean affinity between the two conditional laws given independent anchors of law \(\rho\). It satisfies \(z_m\le\Phi_\infty\le K(m;n,t)\) by YM-R366 Section 6.

For \(\theta\ge0\), take the variational quantity
\[
 \Gamma_m(\theta)=\sup\left\{I(B:X)-\theta\sum_i\pi_i
                \int|d\sqrt{f_i}|^2d\mu\right\}.
\]
Here \(B\) is a **finite** label, with joint distribution \(\pi_i f_i(U)\mu(dU)\) on label and full field. The priors are positive and sum to one, the smooth positive likelihoods are site-gauge-invariant with \(\int f_i\,d\mu=1\), and \(\sum_i\pi_i f_i(U)=1\) pointwise. Use all original links and unit round metrics in the energy. This is the single-observation variational quantity of YM-R300 and YM-R356, at the actual geometry. We propose
\[
 \boxed{\displaystyle
 z_m\le\Phi_\infty\le
       \Gamma_m(\theta)+\left(2+c_{\rm sh}\frac{t\theta}{k^2}\right)b ,
                   \qquad c_{\rm sh}=1440\sinh(2).}                  \tag{1}
\]
In particular at \(\theta=k^2/(c_{\rm sh}t)\),
\[
              z_m\le \tfrac34 z_{m-2k}+\tfrac14\Gamma_m(\theta).    \tag{2}
\]
Only the **projected** divergence and the energy of one specified trial are needed for the proof. They are estimated jointly. The use of a supremum is convenient for applying general entropy comparisons. By YM-R271 (1) one may use the mean log return \(H_X(\theta)\) instead of \(\Gamma_m(\theta)\) at positive time. This sharpens the constant in the direct return estimate of YM-R386 and permits a smaller input.

## Labels

**conjectured**. Paper deduction from the cut estimates in YM-R366 and the per-field normalization in YM-R386. No new measurement or formal replay. The last replacement of the input alone requires the heat estimate of YM-R271.

## Evidence

### 1. A root inequality with a free label marginal

Let \(P_0^{\rm obs}=\ell_0(x,y)\rho(dx)\rho(dy)\). If \(R^{\rm obs}\) is any law of the anchor and the label with first marginal \(\rho\), second marginal \(\xi\), and finite divergences below, then
\[
          \Phi_\infty\le
             D(R^{\rm obs}\Vert P_0^{\rm obs})+
             I_{R^{\rm obs}}(X:y).                                  \tag{3}
\]
Indeed the information on the right is the divergence against \(\rho\otimes\xi\). Jensen under \(R^{\rm obs}\) gives the lower bound on the sum by minus twice the log of the root affinity of the two reference laws. To see the direction, integrate the geometric mean of their densities divided by the trial density, on the support of the trial. Its expectation is at most the full affinity and the log of the expectation is at least the expectation of the log. The marginal \(\xi\) has a density relative to \(\rho\) by the finite divergence against \(P_0^{\rm obs}\). The affinity is
\[
 \int\left(\int\sqrt{\ell_0(x,y)}\,d\rho(x)\right)
                        \sqrt{d\xi/d\rho}(y)\,d\rho(y)
                       \le e^{-\Phi_\infty/2}
\]
by Cauchy. Thus (3) holds with **no** assumption that \(\xi=\rho\). By contrast the first marginal in (3) must be the true spatial marginal.

### 2. The trial and its loss after observation

Use the following input from YM-R386 Sections 1–2. On the full field and an external label \(y\), put \(P=\mu\otimes\rho,\ Q=\ell_k P\), where \(\ell_k\) is the conditional likelihood of the opposite slice given \((X_k,X_{-k})\). Under \(Q\), the marginal on \(X,y\) is \(P_0^{\rm obs}\). For cut \(0\le i<k\) and amplitude \(-1\le u\le1\), let \(Z_{i,u}\) denote the Gaussian cut observation of YM-R366 Section 2. Let \(r_{i,u}(y,Z_{i,u})\) be the likelihood ratio of \(Q\) to \(P\) on that label and output. Use the same independent noise channel from the field for all first laws. Put
\[
 \begin{aligned}
 F(U,y)&=\sum_i p_i\int w(u)\,\mathbb E_N\log r_{i,u}(y,Z_{i,u})\,du,\\
 h(U,y)&=\frac{e^{F(U,y)}}{\int e^{F(U,y')}\,d\rho(y')},\qquad R=hP,\\
 \Delta&=D(R\Vert P)-\mathbb E_R F,\qquad
 0\le\Delta\le I_\mu(Y:X_k,X_{-k}\mid X)\le 2b,\\
 \mathcal E(\sqrt h)&=\int |d_U\sqrt h|^2\,dP
                \le720\sinh(2)\frac{t}{k^2}\Delta .
 \end{aligned}                                                       \tag{4}
\]
The weights \(p_i\) and \(w\) are the two probability weights in YM-R386. The derivative is in the field with the external label kept fixed. The trial is smooth, positive and invariant under site gauges of the full field, and \(R_U=\mu\). Let \(R^{\rm obs}\) be the projection on \(X,y\).

For each cut we have the **individual** bound
\[
  D(R^{\rm obs}\Vert P_0^{\rm obs})
          \le D(R\Vert P)-\mathbb E_{R,N}\log r_{i,u}(y,Z_{i,u}).   \tag{5}
\]
The right side need not equal a divergence against \(Q\) on the whole field. To prove the bound, write \(Z=Z_{i,u}\). Under \(P\), given the output, the inner and outer fields are independent, with \(X\) on the inner side and the external label independent. Under \(Q\) the tilt only uses the outer pair and the external label. The outer pair is at or beyond the two outer ends of the cut even for \(i=k-1\). Thus the conditional law of \(X\) given \(y,Z\) is the same in both references. This is exactly the separation used in YM-R366 (5). Consequently the likelihood ratio on \(X,y,Z\) is just \(r_{i,u}\). Project the first divergence from the triple to \(X,y\) and the second from the whole field with its common noise to the triple:
\[
 \begin{aligned}
 D(R^{\rm obs}\Vert P_0^{\rm obs})
    &\le D(R_{X,y,Z}\Vert Q_{X,y,Z})\\
    &=D(R_{X,y,Z}\Vert P_{X,y,Z})-\mathbb E_{R,N}\log r_{i,u}\\
    &\le D(R\Vert P)-\mathbb E_{R,N}\log r_{i,u}.
 \end{aligned}
\]
Averaging (5) with the same weights as in \(F\) gives
\[
                       D(R^{\rm obs}\Vert P_0^{\rm obs})\le\Delta.   \tag{6}
\]
This is the step that reduces the coefficient 10. The full comparison of \(R\) with \(\ell_0 P\) from YM-R386 (4) is unnecessary.

### 3. Pass from the external label to finite ensembles

Take increasing finite Borel partitions of the compact spatial label space generating its Borel sigma algebra up to null sets. For a cell \(C_i\) with \(\rho(C_i)>0\) put
\[
       g_i(U)=\int_{C_i} h(U,y)d\rho(y),\qquad
       \pi_i=\int g_i d\mu,\qquad f_i=g_i/\pi_i.
\]
Omit null cells. The densities are smooth and strictly positive on the finite geometry, by the regularity in YM-R386. They are invariant in \(U\) even for cells that are not gauge invariant in the external label. Indeed independent gauge transformations in the field act on the two cut signals by orthogonal rotations at the inner endpoints. Both reference laws and the noise have the required covariance, and the tilt uses a projected transfer invariant in the outer spatial variables. Thus the Gaussian expectation defining \(F(U,y)\) is invariant for each fixed \(y\), as in YM-R366 Section 2. The normalization also has that invariance.

We have \(\sum_i\pi_i f_i(U)=1\). Cauchy in each cell gives
\[
 \sum_i \pi_i\int|d\sqrt{f_i}|^2d\mu
     =\tfrac14\sum_i\int |d g_i|^2/g_i\,d\mu
     \le\mathcal E(\sqrt h).
\]
By the finite-partition characterization of mutual information, \(I(B:X)\) increases to \(I_{R^{\rm obs}}(X:y)\). Equivalently apply conditional expectation convergence to the bounded likelihood relative to the product of the two marginals at this fixed geometry. Hence
\[
             I_{R^{\rm obs}}(X:y)\le
                       \Gamma_m(\theta)+\theta\mathcal E(\sqrt h).    \tag{7}
\]
Combining (3), (4), (6), (7) gives the more precise estimate
\[
     \Phi_\infty\le \Gamma_m(\theta)+
                    (1+720\sinh(2)t\theta/k^2)\Delta.               \tag{8}
\]
This proves (1) and (2). The same argument works if the cost bound is available only on the displayed nested finite ensembles. The entropy estimate must hold in their actual law. Approximating the label by unrelated fresh prior samples would change both its marginal and the information.

### Rectangular transverse periods

For (1)–(2) one can use **any** three integer spatial periods \(x_1,x_2,x_3\ge2\), holding all three fixed in the difference \(b\). Only \(m\) must be even. Here are the details of the extension of the imported steps.

* Put \(V=x_1x_2x_3\). Use the list of \(3V\) oriented positive spatial links, including both parallel edges when a period is two. The electric factor between successive slices is the site-Haar average of \(\exp(-t|x-G\cdot z|^2/2)\) on this quaternion list. Joint gauge invariance of the Gaussian kernel makes this averaging a commuting orthogonal projection. The half magnetic weights implement multiplication on the two sides, so the transfer is positive. Integrating out each time layer of temporal links gives its trace and every conditional ratio in YM-R366 (3). The splitting into arms uses time cuts only. The top eigenfunction and the integral of the three likelihood factors used there require compactness, strict kernel positivity, and composition of the powers on this same Haar space. These hold for the displayed kernel. The independent overlap uses the very same composition.
* On each cut the auxiliary Gaussian identity and the conditional score identities use Euclidean vectors of this fixed list size. Their estimates in YM-R366 Sections 2–5 use inner products and normalized conditional probabilities, so no factor involving a spatial length occurs. In detail the deterministic derivative test has one term for each spatial link on an arm. A shifted link has one spatial and two temporal factors. The squared derivative costs at most three times the sum of the squared input tangents. Each temporal link appears in six such terms, including multiplicities for parallel edges. A spatial link appears once in each list or twice at the duplicated zero layer. The largest coefficient remains 18. Thus the bound \(36t\sinh(2)\) and the energy coefficient \(720\sinh(2)\) are unchanged. The cumulative cut weights only involve \(k\).
* At a fixed geometry the Gaussian output mixtures with compactly supported means have the same smoothness and strict positivity used in YM-R386. The integrals over the external label, the pointwise normalization, loss under projection and finite partitions in Sections 1–3 are unchanged. This proves the extension from the same cut argument without spatial reflections or any estimate at a different transverse size.

### 4. Exact finite requirement and scale

Take even periods \(2\le h_0<\cdots<h_N\) with increments \(2k_i\) on a single transverse torus and at one fixed coupling. Choose \(\theta_i\ge0\) and let
\[
 d_i=2+c_{\rm sh}t\theta_i/k_i^2,\qquad
          \alpha_i=d_i/(1+d_i),\qquad
 A_i=\Gamma_{h_i}(\theta_i)
\]
or a certified upper bound. The heat or trial at different periods need not coincide. Iterating the rearrangement of (1) gives
\[
 z_{h_N}\le z_{h_0}\prod_{i=1}^N\alpha_i+
         \sum_{j=1}^N (1-\alpha_j)A_j\prod_{i=j+1}^N\alpha_i.       \tag{9}
\]
In particular if the right side is strictly below \(1/40\), then \(K(h_N;n,t)<1/20\) by \(K\le2z\). For \(A_i\) one needs an **absolute** bound, even if the first term of (9) already vanishes in a limit. For instance a bound of order \((2n)^3/t^{3/2}\) on every \(A_i\) leaves a divergent allowance on \(n\asymp M,\ t\asymp\log M\) once the product in (9) is small. The estimate \(A_i\ge0\) follows from the trivial label.

## Not done / not checked

GAP: The trial inputs of (4) come from the earlier finite cut analysis. No bound small enough at long distances is proved for the variational costs, even on this special family. No first physical seed, continuum existence or mass gap follows.

## Resume here

Test whether estimating only the particular calibrated labels and their conditional divergence can avoid an unrestricted bound on all stationary ensembles. Keep the heat times and the actual marginals on the same period in each step.
