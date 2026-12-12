# YM-R294 | A pinned bridge and a return to one spatial slice

## Result

Take the ordinary fundamental \(SU(2)\) Wilson law with spatial sides \(2m\), even time period \(m=2r\ge4\) and coupling \(t>0\). The spatial field at Euclidean time \(j\) is \(X_j\). For \(d=\lceil r/2\rceil\) define a **pinned** conditional mutual information in nats
\[
                 B=I(X_d:X_r\mid X_0).
\]
This is an average over the actual equilibrium pin. It uses three single spatial slices in one field. Write \(I_{\rm slice}(s)\) for the mutual information of the orbit of the spatial slice at time zero before and after stationary stochastic heat time \(s\), as in YM-R287. The heat here acts on the **entire unpinned ring**, with Dirichlet form \(\int |dF|^2d\mu\) in all unit round link metrics and stationary probability \(\mu\). The spatial orbit is a compact metrizable observation. Write \(Z_j={\rm Tr}\,T^j\) for the projected transfer at the same spatial geometry and coupling, and \(K_m=\log(Z_m^2/Z_{2m})\).

There is a sufficient condition at every such period.
\[
 \boxed{\quad
          B\le 1/2048,\qquad I_{\rm slice}(m^2/t)\le 1/50
                        \quad\Longrightarrow\quad K_m<1/20 .
       \quad}                                                       \tag{1}
\]
No bound on a ratio of partition functions is a premise. For \(s=\tau m^2/t,\ \tau>0\), put
\[
 c_\tau=4+252\tau/25,\quad L=c_\tau(1-e^{-2B}),\quad v=1-e^{-K_m}.
\]
For \(v>0\),
\[
 I_{\rm slice}(s)\ \ge\
    \max\left\{\frac{(v-L)_+^2}{v},\,
           {\rm kl}\big(1-\min(v,L),1-v\big)\right\}.
                                                                    \tag{2}
\]
Here \({\rm kl}\) denotes binary relative entropy. In particular
\[
 \begin{split}
     1-e^{-K_m}&\le I_{\rm slice}(s)+2L,\\
     (1-L)K_m&\le I_{\rm slice}(s)+h_2(L)\qquad (L\le1/2),
 \end{split}                                                        \tag{3}
\]
where \(h_2\) is binary entropy in nats. Thus on failures \(K_m\ge1/20\), if \((1+\tau)B\to0\), then \(\liminf I_{\rm slice}(s)/K_m\ge1\) without an upper bound on \(K_m\). The variables in (3) can be measured in different probability experiments with a common geometry and coupling.

## Labels

**conjectured**. Finite paper implication. Uses the projected transfer with probability Haar, the unpinned heat comparison of YM-R280 (3) and the observation argument of YM-R287 Section 1. The symmetry input is time reversal and translation of the ordinary ring. There is no measurement or formal verification.

## Evidence

### 1. A midpoint including a split temporal bond

Use the positive symmetric transfer with half spatial weights at both ends. Write \(U=X_0,\ W=X_r\). With spatial Haar \(dx\), their density is \(T^r(u,w)^2/Z_m\) and their common law is
\[
                 \rho(dx)=a(x)^2dx,\qquad a(x)^2=T^m(x,x)/Z_m .
\]
For the forward arc from \(U\) to \(W\) we can introduce a midpoint \(Y\) with a nonnegative kernel \(C\), reference \(dy\), and
\[
 CC^*=T^r,\qquad
 p(u,y,w)=C(u,y)C(w,y)T^r(u,w)/Z_m.                               \tag{4}
\]
For even \(r\) this is \(Y=X_{r/2},\, C=T^{r/2}\). For odd \(r=2j+1\), factor a **single** bond \(T=RR^*\) by a positive integral and use \(C=T^j R\).

Here is the single bond explicitly. Let \(n\) be the number of spatial links, regarded as unit quaternions, \(g\cdot x\) the spatial site gauge action and \(w(x)\) the full spatial weight. With \(dy\) standard Gaussian in \(\mathbb R^{4n}\), set
\[
 R(x,y)=c^{1/2}\sqrt{w(x)}
       \int \exp\big(\sqrt t\, (g\cdot x)\cdot y-tn/2\big)\,dg .
\]
All site measures are probability Haar. Integrating two copies over \(y\) leaves \(\exp(t(g\cdot x)\cdot(h\cdot x'))\) inside the two gauge integrals. Orthogonality reduces this to a single gauge average. Thus \(RR^*=T\), with \(c\) the entire factor multiplying the gauge average and the two spatial weights. For temporal price \(1-\operatorname{ReTr}(U_p)/2\) and no extra scalar, \(c=e^{-tn}\). Positive rescaling of the entire transfer leaves \(K_m,G,\rho,B\) unchanged. The insertion replaces one kernel factor by its integral and leaves the original spatial marginals unchanged. All integrations here are of nonnegative functions.

In either case the two quantities \(I(U:Y\mid W)\) and \(I(W:Y\mid U)\) are equal by (4), with common value \(B_*\le B\). In the even case there is equality. In the odd case condition on \(U\). Along the pinned path from \(U\) to \(W\) the inserted variable precedes \(X_{j+1}=X_d\). The other arc is a weight on \(W\) at fixed \(U\), so \(Y\) and \(W\) are independent given \(U,X_d\). Explicitly, the conditional density given \(U=u\) on \(Y,X_d,W\) is proportional to
\[
 C(u,y) R(x_d,y) T^{r-d}(x_d,w) T^r(w,u).
\]
Thus \(Y\perp X_r\mid X_0,X_d\). Conditional data processing proves the inequality for \(I(W:Y\mid U)\). The analogous reduction when conditioning on \(W\) uses \(X_j\) on the other side of the split. For the original spatial triples one can equivalently take their site orbits in \(B\). The joint density relative to product Haar depends only on the three separate orbits, so orbit maps are sufficient and the mutual informations coincide.

### 2. A pointwise overlap estimate

Define the normalized opposite row \(H\) and its Gram kernel \(G\) in \(L^2(\rho)\).
\[
 \begin{split}
 H(u)(x)&=\frac{T^r(u,x)}{\sqrt{Z_m}\,a(u)a(x)},\\
 G(u,w)&=\langle H(u),H(w)\rangle
        =\frac{T^m(u,w)}{\sqrt{T^m(u,u)T^m(w,w)}} .
 \end{split}
\]
These are invariant under independent endpoint gauges. The row has norm one and \(0<G\le1\). Let \(q_u\) be the law of \(Y\) given \(U=u\) and \(q_w\) the corresponding law given \(W=w\). From (4),
\[
              q_u(y)=\frac{C(u,y)(T^r C)(u,y)}{T^m(u,u)} .
\]
The affinity of these predictions satisfies
\[
       \int\sqrt{q_u q_w}\,dy \ \le\ G(u,w).                       \tag{5}
\]
Indeed pair \(C(u,y)(T^r C)(w,y)\) with \(C(w,y)(T^r C)(u,y)\) in Cauchy. Their integrals are \((CC^* T^r)(u,w)\) and \((T^r CC^*)(u,w)\), both \(T^m(u,w)\). Pairing at the same endpoint would give just the bound one.

Let \(p_{uw}\) be the conditional law of \(Y\) given both ends. The sum of its divergences from \(q_u,q_w\) equals twice its divergence from the normalized geometric mean minus twice the log affinity. Consequently
\[
        \mathbb E[-\log G(U,W)]\le B_*\le B,\qquad
        \mathbb E\,G(U,W)^2\ge e^{-2B}.                           \tag{6}
\]
These are expectations in the ordinary opposite joint law. Finiteness follows also from the data processing bound and positive continuous original slice densities.

### 3. Why two copies give the desired normalization

Use the unit Hilbert feature \(F(x)=H(x)\otimes H(x)\), whose inner product is \(G(x,y)^2\). For **independent** arguments its expected inner product is exactly
\[
 \|\mathbb E_\rho F\|^2
    =\iint G(x,y)^2\,d\rho(x)d\rho(y)
    =\frac{\iint T^m(x,y)^2 dx\,dy}{Z_m^2}
    =e^{-K_m}.                                                      \tag{7}
\]
The tensor notation uses one observed field and a deterministic feature of it. No auxiliary independent Wilson field is observed by the heat. Center \(F\) by subtracting its mean. Its variance is \(v\), and if \(M\) is its centered opposite pairing, (6) gives \(v-M\le1-e^{-2B}\).

For the centered stochastic pairing \(\mathcal U(s)\) of this same feature, YM-R280 (3) gives
\[
   0\le v-\mathcal U(s)\le (2+126\tau/25)\Delta,\qquad
   \Delta\le2(v-M).
\]
Indeed \(st(63/25)/(2r^2)=126\tau/25\). The feature is in the gauge-invariant and time-reflection-even subspace. It can be evaluated on the zero slice in place of the opposite slice by Euclidean translation. In particular \(v-\mathcal U(s)\le (4+252\tau/25)(v-M)\le L\). The stochastic pairing is nonnegative by the heat semigroup. Hence \(\mathcal U(s)\ge(v-L)_+\).

For clarity, sending the observed pair to a Bernoulli trial with success probability \(G^2\) gives
\(I_{\rm slice}(s)\ge{\rm kl}(1-v+\mathcal U(s),1-v)\).
This is increasing in \(\mathcal U(s)\ge0\). Also the feature image has diameter at most \(\sqrt2\), so the squared difference of two feature means is bounded by twice squared total variation and hence by relative entropy. Apply this to the conditional law of the first observed orbit given the second, versus its marginal. Average and use Cauchy against the centered feature of the second orbit to get \(\mathcal U(s)^2\le v I_{\rm slice}(s)\). This proves (2).

For (3) use \((v-L)_+^2/v\ge v-2L\). Writing \(p=v-\mathcal U(s)\), the divergence is \((1-p)K_m+p\log(1/v)-h_2(p)\). The actual Bernoulli failure probability \(p\) is at most \(L\), so at \(L\le1/2\) the binary entropy is at most \(h_2(L)\) and the success contribution to the cross entropy is at least \((1-L)K_m\). The case \(v=0\) is immediate. At \(\tau=1\) the hypotheses of (1) give
\[
       v\le 1/50+4(352/25)/2048=19/400<1/21<1-e^{-1/20},
\]
using \(e^{1/20}>1+1/20\). This proves (1).

## Not done / not checked

GAP: both a small pinned bridge information and a small unpinned stochastic return remain to be proved at the same fixed physical multiplier on the prescribed sequence. A fixed pin chosen for convenience does not establish the equilibrium average. A projected scalar return or one observed correlator alone gives no upper bound for the full slice information. The inequalities do not prove a Wilson seed, a continuum construction, uniqueness or a physical mass gap.

## Resume here

On the open conditional path estimate \(I(X_d:X_r\mid X_0)\) by one-sided information loss across its actual intervening slices. Keep the fixed boundary links out of any pinned gradient. For the second observation in (1) the true stationary generator on all the links remains essential.
