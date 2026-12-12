# YM-R295 | One pinned Wilson slice and restarts on the remaining path

## Result

Take the ordinary fundamental \(SU(2)\) Wilson ring with time length \(m=2r\ge4\), spatial sides \(2m\), \(V=(2m)^3\), and coupling \(t>0\). Let \(X_j\) be the entire spatial field at time \(j\). Write
\[
 a=\lceil r/2\rceil,\qquad b=r-a=\lfloor m/4\rfloor,\qquad
 B=I(X_a:X_r\mid X_0).
\]
For \(m=4b\) these indices are \(b,2b\). For \(m=4b+2\) they are \(b+1,2b+1\). Information is in nats.

Pin just \(X_0=x\). Write \(\mu_x\) for the resulting law, \(\rho\) for the marginal of the pin, \(I_i^x=I_{\mu_x}(X_a:X_i)\). Use heat on **all free links**, restricted to invariance under the interior site gauges. Let \(H_{x,j}(\theta)\) be the mean log diagonal of this heat compressed to the one observation \(X_j\), as in Section 2. There is no reflection projection.

For integers \(a+1\le u<v\le r,\ v-u=k\ell,\ k\ge2,\ \ell\ge1\), and \(1/k\le q<1\), put \(Q_0=63/25\). With the masses \(M_\ell\ge\ell^2/20\) of Section 4,
\[
 \boxed{\displaystyle I_v^x\le q I_u^x+
 \frac{1-q}{k-1}\sum_{h=1}^{k-1} H_{x,u+h\ell}(\theta),\qquad
 \theta=\frac{2q^2 k M_\ell}{(1-q)tQ_0}.}                           \tag{1}
\]
In particular \(q=1/k\) works. The proof keeps the sum of the **within-block** losses through the variational step. This removes the factor \((kq-1)/(k-1)\) in the time in YM-R283 (8) for this version. The gain is algebraic and uses no independence of the input law.

Write
\[
 \mathcal H(\theta)=\frac1b\sum_{i=a+1}^r\int H_{x,i}(\theta)\,d\rho(x),
 \qquad C(t,V)=\min\{3tV,6V\log(1+t)\}.
\]
One explicit choice \(q=1/16,\ k=16\) has
\[
 R=\lfloor m/8\rfloor,\qquad J=\max(\{0\}\cup\{n\ge1:k2^n\le R\}),
 \qquad \ell_j=\left\lfloor\frac{R}{k2^{j+1}}\right\rfloor
 \quad(0\le j<J).
\]
Use \(\theta_j\) from (1) with \(\ell=\ell_j\). Then
\[
 \boxed{\displaystyle
 B\le q^J C(t,V)+2(1-q)\sum_{j=0}^{J-1}q^j\mathcal H(\theta_j),
 \qquad t\theta_j\ge c_k m^2 4^{-j},\quad
 c_{16}=\frac1{378(64\cdot16)^2}.}                                   \tag{2}
\]
The same formulas work for \(k=32,\ q=1/16,\ c_{32}=1/[189(64\cdot32)^2]\). Section 6 also gives the more precise bound before averaging translates. A bounded Gaussian surface estimate times a vanishing factor would suffice for small \(B\) in the iterated large-box limit. That estimate is open for Wilson heat. Section 9 gives the weaker sufficient integral (A) with no prescribed polynomial growth.

## Labels

**conjectured**. Paper derivation. The ingredients are the entropy comparison of YM-R271, the adjusted tangent estimate of YM-R273 and the Gaussian score construction of YM-R283. The arguments needed here are included below. No measurement or formal replay.

## Evidence

### 1. Conditional reference and first crossing

Use probability Haar, unit quaternions, the round metric on each \(S^3\), and price \(1-\operatorname{ReTr}(U_p)/2\) per plaquette. Write \(P(X)\) for the sum of spatial plaquette prices. With \(G_j\) the site list of positive time links from \(j\) to \(j+1\), put
\[
 (G\cdot X)_{cd}=G_c X_{cd}G_d^{-1},\quad
 E_j=3V-X_j\cdot(G_j\cdot X_{j+1}),\quad
 S=\sum_{j=0}^{m-1}\left(E_j+\tfrac12P(X_j)+\tfrac12P(X_{j+1})\right).
\]
The dot between two link lists is Euclidean in \(\mathbb R^{12V}\). Setting \(X_m=X_0=x\) gives \(\mu_x\) by normalizing \(e^{-tS}\) against Haar on \(X_1,\ldots,X_{m-1},G_0,\ldots,G_{m-1}\). The two spatial half prices at \(x\) add to the constant \(P(x)\). The normalization \(Z(x)\) includes this constant and \(\rho(dx)=Z(x)\,dx/\int Z(y)\,dy\). Both incident time-link lists are integrated. This defines the conditional law for every \(x\).

The product of nearest-neighbor factors with deterministic endpoints gives an open Markov reference on single spatial levels with the connecting lists retained. In particular each separating level makes the segments to its left and right independent, and \(I_i^x\) is nonincreasing for \(i>a\). The site gauges equal to the identity at \(0=m\) act independently at levels \(1,\ldots,m-1\). All preserve \(\mu_x\).

Omit \(E_a\) alone and renormalize to \(\mu_x^\circ\). Its marginal on \(X_a,X_{a+1}\) is a product. Also \(G_a\) is independent Haar, so \(\mathbb E^\circ E_a=3V\) by the distinct endpoints of each spatial edge. Projecting divergence to these two fields and then minimizing over product marginals gives
\[
 I_{a+1}^x\le D(\mu_x\Vert\mu_x^\circ)
 =-t\mathbb E_{\mu_x}E_a-\log\mathbb E^\circ e^{-tE_a}\le3tV .
\]
Here \(E_a\ge0\) and Jensen applies.

There is a smaller bound at large \(t\). Add independent standard real Gaussian noise \(N\) of dimension \(n=12V\) to the signal \(Z=\sqrt t(X_a+G_a\cdot X_{a+1})+N\). Given \(Z\) the two sides are independent, with \(G_a\) on the right. Indeed the cross term of the normal density cancels \(t X_a\cdot(G_a\cdot X_{a+1})\) in the log reference. Thus \(I_{a+1}^x\) is at most the information between the triple \((X_a,G_a,X_{a+1})\) and \(Z\). Compare the conditional normal to \(N(0,(1+t)I_n)\). The mean divergence to this fixed law bounds the information from above and is at most \(n\log(1+t)/2\) since each list contains \(3V\) unit quaternions. In detail \(|X_a|^2=|G_a\cdot X_{a+1}|^2=3V=n/4\), so the squared signal length is at most \(4t(3V)=nt\). This proves \(I_{a+1}^x\le C(t,V)\) also for \(b=1\), when \(a+1=r\).

### 2. Return of one level with the pin held fixed

Suppress \(x\). On the \((4m-3)V\) free links use the nonnegative generator \(\mathcal L\) of \(\int |df|^2\,d\mu_x\). Let \(P_\theta\) be its heat followed by averaging over the interior gauges. These operations commute by invariance and isometry. For \(\theta>0\) the relative kernel \(k_\theta\) on \(L^2(\mu_x)\) is smooth, symmetric, strictly positive and separately invariant. These are the usual compact connected elliptic heat properties and group averaging. The functions below are measurable in \(x\). For example conjugating by the square root of the density reduces the generator to the free Laplacian plus a smooth bounded potential depending continuously on \(x\) at fixed volume. Its kernel perturbation series is dominated termwise by the free heat kernel times \((\theta\|\mathrm{potential}\|_\infty)^n/n!\), uniformly in \(x\).

For \(y=X_j\) disintegrate \(d\mu_x=d\rho_{x,j}(y)\,d\eta_y(z)\) with continuous conditional densities. Define
\[
 H_{x,j}(\theta)=\int\log\left[
 \iint k_\theta((y,z),(y,z'))\,d\eta_y(z)\,d\eta_y(z')\right]\,d\rho_{x,j}(y).
\]
Use a finite family of smooth positive invariant probability likelihoods \(h_i\), priors \(\pi_i>0\) summing to one, with \(\sum_i\pi_i h_i=1\) pointwise. Bars denote prior means. For one likelihood let \(D_j\) be its divergence on \(X_j\) and \(\mathcal E=\int |d\sqrt h|^2\,d\mu_x\). We use
\[
                 \overline{D_j}\le\theta\overline{\mathcal E}+H_{x,j}(\theta).
                                                                         \tag{3}
\]
Each \(H_{x,j}\) is nonnegative and nonincreasing.

Here is the comparison of YM-R271 in this setting. The map \(T_y f=(P_{\theta/2}f)(y,\cdot)\) into \(L^2(\eta_y)\) is bounded by smoothing. The kernel of \(K_y=T_yT_y^*\) is exactly the restricted \(k_\theta\) under the integrals. Their value is \(\|T_y^*1\|^2\ge1\) since \(T_y1=1\). Increasing \(\theta\) applies a further heat contraction to \(T_y^*1\). For \(W(y,\cdot)=K_y1\), kernel symmetry and positivity give \(K_y\preceq M_W\) by integrating half the squared pair difference. Here \(M\) denotes multiplication. Consequently \(\|M_{1/\sqrt W}T_y\|\le1\). Weight the squared bound by \(g(y)=\mathbb E_{\mu_x}(h\mid y)\) and integrate in \(y\). This gives
\[
       \|M_{\sqrt{g/W}}P_{\theta/2}\|\le1,\qquad P_\theta\preceq M_{W/g}
\]
by multiplying by the adjoint and conjugating. All multipliers are positive, bounded above and away from zero, and invariant by equivariance of the conditional measures. The invariant multipliers commute with gauge averaging. On the invariant subspace \(P_\theta=e^{-\theta\mathcal L}\) has zero kernel as an operator, and \(\sqrt h\) is smooth in the generator domain. Take logarithms there and test on \(\sqrt h\). Indeed one may first add \(\varepsilon I\) to both sides and use inverse order inside
\(\log x=\int_0^\infty[(1+s)^{-1}-(x+s)^{-1}]\,ds\).
Spectral monotone convergence after subtracting a fixed upper bound on the heat side, and uniform convergence on the multiplier side, give
\[
        D_j\le \theta\mathcal E+\int h\log W\,d\mu_x .
\]
The common \(W\) allows pointwise prior averaging. Jensen in \(z\) gives (3). Only the full projected heat has been composed.

### 3. Gaussian scores on a cut

Continue at fixed \(x\). For an arbitrary input \(\nu\) of finite divergence \(D=D(\nu\Vert\mu_x)\), use \(D_i\) on level \(X_i\), \(D_{[i]}\) on the triple \((X_i,G_i,X_{i+1})\). At a cut \(u\le i<v\) abbreviate
\[
 X=X_i,\quad Y=G_i\cdot X_{i+1},\qquad
 Z_{i,s}=\sqrt t(e^sX+e^{-s}Y)+N,\qquad
 L_i=D_{[i]}-D_i,\quad R_i=D_{[i]}-D_{i+1}.
\]
All divergences use corresponding reference marginals. Write \(r_{i,s}\) for the output likelihood, \(d_i(s)\) for the output divergence and
\(J_i(s)=\mathbb E_{\nu,N}|\nabla\log r_{i,s}(Z_{i,s})|^2\).
The Gaussian cross cancellation in Section 1 holds for every \(s\). Under the reference it separates the entire left and right conditional on this one output.

Let \(A(s)\) be the divergence on \((Z_{i,s},G_i,X_{i+1})\), \(C(s)\) that on \((Z_{i,s},X_i)\). We have
\[
 \begin{aligned}
 &d_i(s)\le A(s),C(s)\le D_{[i]},\qquad A(s)\ge D_{i+1},\quad C(s)\ge D_i,\\
 &A'\ge0,\quad C'\le0,\quad J_i(s)\le2(A'-C'),\qquad
                  \int_{\mathbb R} J_i(s)\,ds\le2(L_i+R_i).
 \end{aligned}                                                        \tag{4}
\]
The first line is data processing. The output score is the difference of the two posterior means of the signal. For the \(X\) contribution, condition further on \(G_i,X_{i+1}\). The reference posterior predictor of \(X\) stays unchanged by the separation. Jensen bounds the squared contribution by its further-conditioned version. Subtract the now known \(Y\) shift. In a channel \(cX+N\), \(c=\sqrt t e^s\), each density \(p\) satisfies
\(\partial_s p=-\operatorname{div}(pc\,\mathbb E[X\mid cX+N])\).
Integration by parts in relative entropy pairs the output score with the difference of these two velocity fields, which equals that score. The further-conditioned squared contribution thus averages to \(A'\), the extra marginal having constant divergence. The \(Y\) term conditioned further on \(X_i\) gives \(-C'\). Signals are bounded on compact amplitude intervals. Gaussian tails and the uniform linear growth bound on output log ratios there justify differentiation and integration, also for conditional inputs. The squared sum bound and integration over increasing finite intervals prove (4). No input Markov assumption occurs here.

Use an even probability density \(w\) of compact support specified in Section 4. Define
\[
 W(s)=\int_s^\infty w(r')\,dr'\quad(s\ge0),\qquad
 \psi(s)=2W(|s|)^2,\qquad w_e(s)=4W(|s|)w(s).
\]
This \(W\) is local to the amplitude estimate. Since \(|\psi'|=w_e\) almost everywhere and \(\psi(0)=1/2\), \(w_e\) has mass one. The multiplier \(w_e/w\) means \(4W(|s|)\) everywhere. Use
\[
 \int\psi A'=\int\psi'(D_{[i]}-A)
       \le\int_{s<0}w_e(s)(D_{[i]}-d_i(s))\,ds .
\]
For \(-C'\) the analogous bound uses \(s>0\). The two ranges are disjoint, so (4) gives
\[
 \int (w_e/w)^2J_i\,ds=8\int\psi J_i\,ds
               \le16\left(D_{[i]}-\int w_e(s)d_i(s)\,ds\right).       \tag{5}
\]

### 4. One tangent bound across all blocks

Partition \([u,v]\) into \(k\) consecutive blocks of \(\ell\) cuts. In each block count cuts \(n=1,\ldots,\ell\) in order. Give them probabilities
\[
 c_1=1/8,\quad S_n=\sum_{j=1}^n c_j,\quad c_{n+1}=\sqrt{S_n},\quad
 M_\ell=\sum_{n=1}^\ell c_{\min(n,\ell+1-n)},\qquad
 p_n=\frac{c_{\min(n,\ell+1-n)}}{M_\ell}.
\]
The recurrence gives \(S_n\ge n^2/10\) since \(n/\sqrt{10}\ge(2n+1)/10\) for \(n\ge1\). Thus \(M_{2n}=2S_n\), \(M_{2n+1}=2S_n+\sqrt{S_n}\) for \(n\ge1\), and \(M_1=1/8\) give \(M_\ell\ge\ell^2/20\).

Use \(w_i=w_e\) on the two ends of **each** block, once for a singleton, and \(w_i=w\) elsewhere. With \(n=n(i)\), set
\[
 \begin{aligned}
 \Phi_i&=\int w_i(s)d_i(s)\,ds,\quad
 \Phi^{(h)}=\sum_{i\in h}p_n\Phi_i,\qquad
 \Phi=k^{-1}\sum_{h=1}^k\Phi^{(h)},\\
 F_\nu&=\sum_i\frac{p_n}k\int w_i(s)\mathbb E_N\log r_{i,s}(Z_{i,s})\,ds,\\
 C_i&=\begin{cases}
       16(D_{[i]}-\Phi_i)&\text{end cut of its block},\\
       2(L_i+R_i)&\text{otherwise}.
       \end{cases}
 \end{aligned}
\]
The last line uses (4) and (5). We show for invariant input that
\[
         \int |dF_\nu|^2\,d\nu\le\frac{tQ_0}{k^2}\sum_i p_n^2 C_i.     \tag{6}
\]

Here are the metric details from YM-R273, with a single arm. In any fixed tangent let \(U,V'\) be the variations of \(X,Y\) due to the spatial links alone. For the variation of \(G_i\), use left generator \(\xi\), writing the corresponding infinitesimal site rotations of \(X,Y\) as \(p,q'\), respectively. The actual variations are \(U,V'+q'\). The term \(p\) arises only in the simultaneous gauge adjustment. Each of \(|p|^2,|q'|^2\) is at most \(12|\xi|^2\) by summing twice the endpoint squares over edges of degree six. Summed over **all** cuts, \(|U|^2+|V'|^2\) costs at most twice the squared spatial tangent norm, and \(|\xi|^2\) at most the squared time-link tangent norm.

The old frame \(i\) is interior, so its independent gauge action rotates \(X,Y\) together. The output likelihood under invariant input and reference is invariant under this orthogonal action. Thus in differentiating the **Gaussian-averaged** log likelihood we may add any multiple of the simultaneous rotation of the mean. For \(s>0\) put \(A=e^s,\ B'=e^{-s}\) and take multiples \(c,-(1+c)\) at \(s,-s\), respectively. The adjusted means' derivatives divided by \(\sqrt t\) are
\[
 A U+B'V'+Ac p+B'(1+c)q',\qquad
 B'U+AV'-B'(1+c)p-Ac q'.
\]
Their sum and difference divided by \(\sqrt2\) are
\[
 (A+B')U_+ +[B'-(A-B')c]P_+,\qquad
 (A-B')U_- +[B'+(A+B')c]P_- ,
\]
where \(U_\pm=(U\pm V')/\sqrt2,\ P_+=(q'-p)/\sqrt2,\ P_-=(q'+p)/\sqrt2\).

For \(z=\tanh s\) on \(s\ge0\) start with
\[
 f=(8+9z^2+5z^4)/24,\quad g=z(5-z^4)/11,\quad
 p_0=(1-z^2)f-zg,\quad w=(1-z^2)f,\quad
 c=\tfrac12(g/f-(1-z)).
\]
Extend \(w\) evenly, with \(2\int_0^1 f\,dz=1\). The squared adjusted derivatives divided by \(t\), integrated against \(w^2ds\), have the following two matrices on \((U_\pm/\sqrt2,P_\pm/\sqrt{24})\), component by component,
\[
 8\int_0^1 (f,\sqrt3p_0)^{\otimes2}dz,\qquad
 8\int_0^1 (zf,\sqrt3g)^{\otimes2}dz .
\]
Indeed \(A+B'=2/\sqrt{1-z^2}\), \(A-B'=2z/\sqrt{1-z^2}\) and \(ds=dz/(1-z^2)\). Using \(\int_0^1 z^n dz=1/(n+1)\), the two diagonals and squared off-diagonal have respective strict upper triples
\((2221,1398,324)/1000\) and \((1187,1389,1500)/1000\).
For example \(p_0=(88-109z^2-44z^4-31z^6)/264\). Both norms are below \(2519/1000\) by \(298\cdot1121>324000\) and \(1332\cdot1130>1500000\). Finally truncate to \(|s|\le10\) and renormalize \(w\) to get the promised compact density. The lost mass is at most \(4e^{-20}<1/200000\) by \(f\le1\), leaving the bounds below \(Q_0=63/25\) even after squared renormalization.

The input pairs' summed squared norm is bounded by the original squared tangent norm, from the spatial and temporal counts above. Thus the summed \(w^2\)-weighted squared adjusted derivatives of the means cost at most \(t Q_0\) in any unit tangent. Apply Cauchy across cuts and amplitudes, placing \(w\) on those derivatives and \(p_n w_i/(kw)\) on the expected scores. Jensen in the noise, integration in \(\nu\) and (4)–(5) give (6). The paired amplitudes involve no symmetry of the two output scores. There are no duplicated endpoint lists or gradients in the pinned field.

### 5. Keep the block losses through optimization

Let \(D^{(h)}\) be the divergence on block \(h\), including both endpoint levels, all intervening spatial levels and its \(\ell\) time-link lists. Set
\[
 \delta_h=D^{(h)}-\Phi^{(h)},\qquad \Delta=\sum_{h=1}^k\delta_h.
\]
For \(i\) in that block,
\[
       D^{(h)}-D_{[i]}\ge
        \sum_{j<i,\ j\in h}R_j+\sum_{j>i,\ j\in h}L_j .
\]
Reveal the triple first, then extend successively left and right. The reference conditional distribution of the next crossing and new level uses only the adjacent revealed level. The input conditional divergence decreases under averaging down to this level by convexity. Averaging the inequality in \(i\) with \(p_{n(i)}\) and adding the average \(D_{[i]}-\Phi_i\) gives a lower bound on \(\delta_h\). The coefficient of \(L_i\) is the cumulative probability strictly to the left and that of \(R_i\) strictly to the right. At interior cuts the smaller is \(M_\ell p_n^2\). At ends \(16p_n^2=2p_n/M_\ell\). Hence
\[
 \sum_{i\in h}p_n^2 C_i\le 2\delta_h/M_\ell,\qquad
           \int |dF_\nu|^2d\nu\le\frac{2tQ_0}{k^2 M_\ell}\Delta .     \tag{7}
\]

Fix any finite positive priors \(\pi_\lambda\). Maximize
\(B_*=\max(\bar\Phi-q\bar D)\)
over invariant input probability laws with prior mean \(\mu_x\). This family is weakly compact, with likelihoods bounded by reciprocal priors. The cost is lower semicontinuous. Output divergences are continuous by weak convergence of shifted Gaussian mixtures, the common Gaussian tails and at most linear growth of the log ratios on our compact amplitude support. In fact if the shifted means have norms at most \(\sigma\), each density divided by the standard Gaussian lies between \(e^{-\sigma|z|-\sigma^2/2}\) and \(e^{\sigma|z|}\). The bound \(2\sigma|z|+\sigma^2/2\) on the absolute log ratio is integrable against the common upper density. A maximizer exists.

For this maximizer set \(F_\lambda=F_{\nu_\lambda}\). For any competitor \(\zeta\) the difference \(\Phi(\zeta)-\int F_\lambda d\zeta\) is the mean output divergence relative to the outputs of \(\nu_\lambda\). It is nonnegative, with equality at \(\nu_\lambda\). Thus the maximizing family also maximizes the linearized benefit minus cost. Its likelihoods are
\[
 h_\lambda=\frac{\exp(F_\lambda/q+c_\lambda)}
                   {\sum_\gamma\pi_\gamma\exp(F_\gamma/q+c_\gamma)}.
\]
Indeed minimize the mean log denominator minus \(\sum\pi_\lambda c_\lambda\) over constants. On the zero-prior-mean hyperplane this is coercive by the largest constant, since the \(F_\lambda\) are bounded. Differentiation gives each normalization. The resulting family is invariant, smooth and positive by Gaussian smoothing of the output log ratios. Its linearized deficit against a competitor equals \(q\) times the competitor's mean divergence to this family, proving uniqueness for that problem. Differentiation of the likelihood formula subtracts the posterior mean gradient. Dropping its squared norm gives
\[
 \overline{\mathcal E}\le\frac1{4q^2}\sum_\lambda\pi_\lambda
                  \int |dF_\lambda|^2d\nu_\lambda
              \le\frac{tQ_0}{2q^2 k^2 M_\ell}\bar\Delta .             \tag{8}
\]

Now put \(\mathcal J=\{u+h\ell:1\le h<k\}\), \(D_{\mathcal J}=(k-1)^{-1}\sum_{j\in\mathcal J}D_j\). Revealing the blocks successively, with the same convexity at their shared levels, gives
\[
                \sum_h D^{(h)}\le D+(k-1)D_{\mathcal J}.
\]
Keep the actual \(\Delta\) from (7)–(8). Since \(k\Phi=\sum_hD^{(h)}-\Delta\),
\[
 \begin{aligned}
 B_*&\le(1-q)\overline{D_{\mathcal J}}
       -(q-1/k)(\bar D-\overline{D_{\mathcal J}})-\bar\Delta/k\\
    &\le(1-q)(\overline{D_{\mathcal J}}-\theta\overline{\mathcal E})
     \le\frac{1-q}{k-1}\sum_{j\in\mathcal J}H_{x,j}(\theta) .
 \end{aligned}                                                        \tag{9}
\]
The second line uses \(q\ge1/k,\ D_{\mathcal J}\le D\), (8) and then (3) separately at every level. This is where replacing \(\Delta\) by a larger full-field loss in the energy estimate would weaken the result.

For the lower bound on \(B_*\), take a finite label drawn from \(X_a\) with positive priors at this pin, dropping unused labels. Use the pullbacks of its likelihoods on \(X_u\) as the competing ensemble. They are invariant since \(u>a\) and an independent gauge at \(u\) leaves \(X_a\) alone. They have the required pointwise mean. By the open Markov reference their joint law with all the subsequent variables from \(u\) agrees with the original labeled law. At every cut the label is generated on the left and the target \(X_v\) lies on the right. Gaussian separation gives conditional independence given the output under this competing joint law. Thus each output information is at least \(I(\mathrm{label}:X_v)\), while the mean input divergence equals \(I(\mathrm{label}:X_u)\). Applying (9) and refining finite partitions of \(X_a\) proves (1) by convergence of relative entropy on generating partitions. All full two-level informations here are finite by compactness and strictly positive smooth densities at distinct levels. The upper bound is independent of the partition.

### 6. Restarts with spare distance for translation

There are exactly \(A=b-1\) cuts from \(a+1\) to \(r\). Choose any integer budget \(0\le R\le A\), and take \(J,\ell_j\) as in the Result. Each active \(\ell_j\ge1\). With \(d_j=k\ell_j\),
\[
 D_{\rm path}=\sum_{j=0}^{J-1}d_j\le R(1-2^{-J})\le A .
\]
For any integer \(0\le z\le A-D_{\rm path}\) apply the steps in **decreasing** order \(j=J-1,\ldots,0\), at
\[
       u_j=a+1+z+\sum_{i>j}d_i,\qquad v_j=u_j+d_j .
\]
These intervals are consecutive and contained in \([a+1,r]\). Every observed level lies between \(a+2\) and \(r-1\). Initial and terminal unused cuts use data processing. For every pin we get
\[
 I_r^x\le q^J C(t,V)+\frac{1-q}{k-1}
        \sum_{j=0}^{J-1}q^j\sum_{h=1}^{k-1}
                  H_{x,u_j+h\ell_j}(\theta_j).                       \tag{10}
\]
This includes the empty schedule \(J=0\). A minimum over the shifts can be taken separately at every pin before integration. In particular \(R=A\) is allowed for (10).

For (2) set \(R=\lceil A/2\rceil=\lfloor m/8\rfloor\). There are \(A-D_{\rm path}+1\ge b-R\ge b/2\) shifts. For each fixed \(j,h\) the levels under these shifts are distinct. By nonnegativity, averaging (10) over shifts and integrating in \(\rho\) costs at most \(2\mathcal H(\theta_j)\) at that pair of indices. This gives (2) without a scale-dependent translation cost.

For \(m\ge8\) we have \(R\ge m/16\), \(q^J\le(2k/R)^4\le(32k/m)^4\) at \(q=1/16\). For active \(j\),
\[
  \ell_j\ge R/(k2^{j+2})\ge m/(64k\,2^j),\qquad
  t\theta_j\ge\frac{q^2 k}{10(1-q)Q_0}\ell_j^2 .
\]
The last coefficient is \(1/378\) for \(k=16\), \(1/189\) for \(k=32\). These prove the stated time bounds and show \(q^J C(t,V)\le48(32k)^4\log(1+t)/m\). The smaller rings have \(J=0\) and use only Section 1.

### 7. What return estimate would suffice

Take integer scales \(M\to\infty\), even \(m=LM\) at fixed \(L\ge1\) along the intended meshes and \(\log(1+t)=o(m)\), in particular at \(t/\log M\to\alpha\in(0,\infty)\). For definiteness one may take positive even integers \(L\), then let \(L\to\infty\). The proof also allows sequences \(m/M\to L\) by decreasing the lower scale constant by a fixed factor for sufficiently large \(M\) at each \(L\).

Put \(s_j=t\theta_j\). One sufficient estimate is
\[
 \mathcal H(\theta_j)\le C (m/\sqrt{s_j})^3\,\varphi(s_j/M^2),
 \qquad 0\le\varphi\ \text{bounded},\qquad
             \lim_{y\to\infty}\varphi(y)=0 .                          \tag{11}
\]
Require common \(C,\varphi\) for all sufficiently large fixed \(L\), all sufficiently large \(M\) at that \(L\), and **every active \(j\)**. It is also sufficient to test (11) with \(s_j=c_k m^2 4^{-j}\) and \(\theta_j=s_j/t\) on its left by monotonicity. For exact \(m=LM\), (2) then gives
\[
 \limsup_{M\to\infty} B
 \le 2(1-q) C c_k^{-3/2}\sum_{j=0}^\infty
       (8q)^j\sup_{y\ge c_k4^{-j}L^2}\varphi(y).
\]
Since \(8q=1/2\), the right side tends to zero with \(L\). One can weaken (11) further. It suffices that \(\mathcal H(\theta_j)\le C 8^j\) simultaneously on all active indices with the same quantifiers, and that for every **fixed** \(j\) its iterated upper limit vanishes. Split the sum after any fixed number of terms and use the geometric tail. More generally the sole tail requirement is that the iterated upper limit of \(\sum_{j\ge n,\ j<J}q^j\mathcal H(\theta_j)\) tend to zero as \(n\to\infty\).

### 8. Massive and massless scalar controls

On the same lattice consider the real scalar nearest-neighbor quadratic energy with precision \(t(\Delta+\mu^2 I)\), with \(\Delta\) the nonnegative graph Laplacian. Fix the entire time-zero slice and use Euclidean gradient heat on the free sites. The conditional mean can be translated away. For \(\mu=0\) define the pinned probability directly by this Dirichlet energy at a deterministic pin. It is normalizable because the remaining temporal Laplacian has Dirichlet ends.

In an orthonormal real spatial eigenbasis the precision of a mode of eigenvalue \(\lambda\) is
\(Q=t(\Delta_{\rm time}^{D}+(\lambda+\mu^2)I)\) on \(1,\ldots,m-1\).
The stationary heat transition is Gaussian with centered conditional mean \(e^{-\theta Q}\) times the centered starting point, by diagonalizing \(Q\). Observing level \(i\) at heat times zero and \(\theta\) gives standardized correlation
\[
 d=\frac{(Q^{-1}e^{-\theta Q})_{ii}}{(Q^{-1})_{ii}},
 \qquad 0\le d\le e^{-s(\lambda+\mu^2)},\qquad s=t\theta .
\]
The compressed kernel is the joint observed density divided by its two marginals. On the standardized diagonal it equals
\((1-d^2)^{-1/2}\exp[d y^2/(1+d)]\).
Thus the mean log diagonal is the sum over modes of the increasing function
\(f(d)=-\tfrac12\log(1-d^2)+d/(1+d)\).

For \(\mu=1/M\) let \(y=s/M^2,\ T=m/\sqrt s\). As in YM-R271, the spatial frequencies satisfy
\(\lambda_p=4\sum_\nu\sin^2(\pi p_\nu/(2m))\ge4|p|^2/m^2\)
for signed representatives. Bounding each one-dimensional Gaussian sum by one plus its integral gives
\(\sum_p e^{-ns\lambda_p}\le C(1+T^3n^{-3/2})\) for \(n\ge1\).
Use \(f(e^{-z})\le e^{-z}+\frac12\sum_{n\ge1}e^{-2nz}/n\) to obtain
\[
 H_{x,i}(\theta)\le C\left[(1+T^3)e^{-y}
                      +\log\frac1{1-e^{-2y}}\right].
\]
For \(m\ge M\) this is bounded by \(C T^3\) times
\((1+y^{3/2})e^{-y}+y^{3/2}\log(1/(1-e^{-2y}))\),
bounded at zero and vanishing at infinity. The estimate is uniform in the pin and observed level.

For \(\mu=0\) the constant spatial mode has pinned covariance
\[
 t^{-1}(\Delta_{\rm time}^{D})^{-1}_{ij}
        =t^{-1}\frac{\min(i,j)(m-\max(i,j))}{m}
\]
by the piecewise linear Green function. Its squared correlation between \(a,r\) is \(a/(m-a)\ge1/3\), so each pinned mutual information is at least \(\tfrac12\log(3/2)\) by projection onto this mode. The same obstruction is visible in the return. Its lowest temporal eigenvector has squared entry \(2\sin^2(\pi i/m)/m\ge1/m\) at \(a+1\le i\le r\), and eigenvalue at most \(\pi^2/m^2\). Its share of the inverse diagonal, bounded in total by \(m/4\) before the factor \(1/t\), is therefore at least \(4/\pi^2\). Hence
\[
        d\ge(4/\pi^2)e^{-\pi^2s/m^2}.
\]
In particular if \(m\ge16k\), so \(J\ge1\), at the first backward scale \(j=0\) the active times of (2) satisfy \(c_k m^2\le s_0\le m^2\), using \(M_\ell\le\ell^2\) from \(c_n\le n\) by induction. The mean log return stays bounded below by \(f((4/\pi^2)e^{-\pi^2})>0\), precluding (11) in the massless control even after translation averaging. These examples concern Gaussian laws only.

### 9. Choosing lengths from the return curve

We can further choose the lengths in Section 6 from a single averaged return profile. This uses (1). It replaces the simultaneous Gaussian estimate (11) by an integral on a shrinking range of normalized distances. In particular, it only tests \(t\theta\) between constant multiples of \(m^2/(\log m)^2\) and \(m^2\).

Take \(q=1/16\), and either \(k=16,\ D=378\) or \(k=32,\ D=189\), so \(t\theta\ge\ell^2/D\) for a step of length \(k\ell\). For \(m\ge64k\) put
\[
 J=\left\lfloor\log_2\frac{m}{16k}\right\rfloor,\qquad
 h=\frac{1}{64 k\sqrt D},\qquad F(d)=\mathcal H(m^2d^2/t),\qquad
 A_m=\int_{h/J}^h\log(1+F(d))\,dd .
\]
The averaged return \(\mathcal H\) first averages over the pin and then over the single observed spatial level \(i=a+1,\ldots,r\). It already uses a log diagonal, as defined above. Write \(C(t,V)=\min\{3tV,6V\log(1+t)\}\). If \(m\ge64k\) and \(A_m\le h\log(2)/4\), then
\[
 \boxed{\displaystyle B\le q^J C(t,V)+\frac{10A_m}{h\log 2}.}           \tag{A}
\]
Thus \(\lim_{L\to\infty}\limsup_{M\to\infty} A_m=0\) along \(m=LM\) and \(\log(1+t)=o(m)\) suffices for the corresponding vanishing of \(B\). No uniform estimate is requested at distances below \(h m/J\).

#### 1. Arbitrary lengths

In (10) the decreasing index order works for **any** list of positive integers \(\ell_0,\ldots,\ell_{J-1}\) with \(k\sum_j\ell_j\le R=\lfloor m/8\rfloor\). Each start is \(a+1+z+\sum_{i>j}k\ell_i\). There are at least \(b/2\) valid common shifts \(z\), and the bound after translation averaging and pin integration is
\[
 B\le q^J C(t,V)+2(1-q)\sum_{j=0}^{J-1}
                    q^j F\left(\frac{\ell_j}{m\sqrt D}\right) .     \tag{B}
\]
This follows from (1) by monotonicity in heat time. The lengths can depend deterministically on the averaged curve \(F\), all before choosing the shifts. The bound does not require a single distinguished level to be good on all scales. As \(J\ge2\) and \(m\ge16k\,2^J\),
\[
 kJ\le m/32,\qquad q^J\le(32k/m)^4,\qquad R\ge m/16.
\]
The first inequality uses \(J\le2^{J-1}\).

#### 2. Invert the curve at geometric thresholds

Assume first \(0<A_m\le h\log(2)/4\). Let
\[
       \delta=\frac{4A_m}{h\log 2}\le1,\qquad
       d_j=\min\{d\in[h/J,h]: F(d)\le\delta 4^j\}.
\]
The function \(F\) is nonnegative, nonincreasing and continuous at positive distances by the compact heat kernel at fixed \(m,t\). Also \(F(h)\le\delta\). Otherwise
\(A_m\ge(h/2)\log(1+\delta)\ge(h/2)\delta\log 2=2A_m\),
a contradiction. All minima exist.

For \(d\in[h/J,h]\) let \(N(d)\) count the indices \(j\) such that \(F(d)>\delta4^j\). If \(N(d)=n\ge1\), then \(1+F(d)/\delta>1+4^{n-1}\ge2^n\). Consequently
\[
 N(d)\le\frac{\log(1+F(d)/\delta)}{\log 2}
       \le\frac{\log(1+F(d))}{\delta\log 2},
\]
using concavity of the logarithm. By integrating the threshold sets,
\[
 \sum_j d_j=h+\int_{h/J}^h N(d)\,dd
               \le h+\frac{A_m}{\delta\log 2}=\frac54 h .
\]
Choose \(\ell_j=\lceil m\sqrt D\, d_j\rceil\). These are positive and meet the budget including rounding,
\[
       k\sum_j\ell_j\le kJ+\frac54 km\sqrt D\, h
                      \le m/32+5m/256=13m/256\le R .
\]
Each term of (B) uses \(F(\ell_j/(m\sqrt D))\le F(d_j)\le\delta4^j\). Hence its sum with the prefactor costs at most
\(2(1-q)\delta/(1-4q)=5\delta/2\), proving (A).
If \(A_m=0\), \(F\) vanishes throughout the interval by continuity. Use every \(d_j=h/J\) directly.

#### 3. Sufficient envelopes and an optional trace comparison

For example suppose for each fixed \(d\in(0,h]\) that \(F(d)\) tends to zero in the iterated upper limit. On \(h/J\le d\le h\) it suffices to have
\[
         \log(1+F(d))\le G(d),\qquad \int_0^h G(d)\,dd<\infty,
\]
uniformly for all sufficiently large fixed \(L\) and sufficiently large \(M\) at each \(L\). Indeed the contribution below any \(\varepsilon>0\) is bounded by \(\int_0^\varepsilon G\), and the rest by \(h\log(1+F(\varepsilon))\). This allows every fixed polynomial envelope \(F(d)\le C(1+d^{-p})\) and even \(F(d)\le C\exp(Cd^{-\alpha})\) for \(0<\alpha<1\). The fixed-distance vanishing is an independent requirement. The massive scalar example in Section 8 satisfies both parts, and the pinned massless example has a positive lower bound on the entire interval.

There is also a sufficient ordinary-trace formulation. Let \(J_{x,i}\) pull an observed function of \(X_i\) back to the free field as an \(L^2\) isometry, and define
\[
 \mathcal T(\theta)=\frac1b\sum_{i=a+1}^r\int
        \operatorname{Tr}\!\big(J_{x,i}^*P_\theta^x J_{x,i}\big)\,d\rho(x).
\]
At fixed size the trace is the integral of the compressed diagonal, by factoring the heat at half time and using the squared Hilbert–Schmidt norm. Each trace is at least one by the constant function. Jensen over the observed field, pin and level gives
\(F(d)\le\log\mathcal T(m^2d^2/t)\).
Thus one can use \(\int_{h/J}^h\log(1+\log\mathcal T(m^2d^2/t))\,dd\) as an upper bound on \(A_m\). This version may lose substantially on rare pins. The direct averaged log-diagonal form of (A) remains available.

## Not done / not checked

GAP: The Wilson estimate (11), or even the weaker integral criterion of Section 9, is unproved. Independent cross-family review of this finite derivation is pending. Neither the scalar controls nor (1)–(2) establish a physical mass gap, uniqueness of a continuum limit or the existence of that limit.

## Resume here

Test upper estimates directly for the average over pins and translated interior levels. It suffices to isolate decay on each fixed backward scale and a uniform summable weighted tail over the other scales. Keep the heat on the free links and the observation on one spatial field.
