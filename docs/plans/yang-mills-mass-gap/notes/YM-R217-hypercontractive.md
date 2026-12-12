# YM-R217 | Transfer hypercontractivity from a stationary field logarithmic Sobolev inequality

## Result

The hypothesis is a logarithmic Sobolev inequality on gauge-invariant tests of stationary field blocks, with a common coefficient at the spatial size and coupling being considered. The argument uses a Gaussian observation of one crossing as in R193. The variational comparison over all field tilts is the argument of YM-R215. The additional step here repeats an endpoint-tilted block while charging the shared boundary entropy only once. It gives a one-step norm improvement and a product Hölder inequality for arbitrarily many separated slices.

## Labels

**conjectured**. Paper argument. Independent review required. No lattice measurements or formal calculations.

## Evidence

### 1. Statement and units

Use the stationary fundamental \(SU(2)\) transfer law in YM-R193 Sections 2–3. Write \(\mu_N\) for the stationary law of \(N\) consecutive crossings, including all their spatial and temporal links, \(\pi\) for a single slice and \(Q\) for the reversible, ground-state-normalized Markov operator. All norms on a slice below use \(\pi\) and site-gauge-invariant functions. On the full field use the unit round metric on each link, with unit imaginary quaternions as orthonormal generators. There are \(3V\) spatial links on \(V\) spatial sites, each a unit quaternion, so the squared Euclidean length of a spatial slice is \(3V\). Assume for all finite \(N\)
\[
 \operatorname{Ent}_{\mu_N}(f^2)\le 2C\int |df|^2\,d\mu_N
 \tag{1}
\]
for smooth invariant \(f\). A common bound along an unbounded sequence of even periodic time lengths gives (1) after first passing to stationarity at fixed spatial size, by the convergence in R193 (7) for bounded smooth block tests. The constant may depend on the coupling and spatial size. Put
\[
 L(s)=(e^s+e^{-s})^2+12e^{-2|s|},\qquad
 I=\int_{\mathbb R}\frac{ds}{L(s)}=\frac{\pi}{6\sqrt3},
 \qquad a=\sqrt{2tCI},\qquad b=a/I=\sqrt{2tC/I}.
 \tag{2}
\]
Here \(t>0\) multiplies the normalized fundamental plaquette trace. For each integer \(n\ge1\) the proposed conclusion is
\[
 \|Q^n f\|_{p_n'}\le\|f\|_{p_n},\qquad
 p_n=\frac{2(n+b)}{2n+b}=1+\frac{b}{2n+b}.
 \tag{3}
\]
In particular \(n\ge b\) gives the \(4/3\) to \(4\) contraction. For \(n=1\), let \(\gamma=1+2/b\). Iteration yields
\[
 \|Q^j f\|_{2\gamma^j}\le\|f\|_2 \quad(j=0,1,\ldots).
 \tag{4}
\]
When \(tC\) grows the time to reach any fixed larger exponent is \(O(\sqrt{tC})\). The norm has constant one and concerns all invariant inputs in the indicated space.

### 2. Entropies on a single moving cut

For a crossing let \(X,Y\) be the old and new spatial slices and \(h\) its temporal site field. In a common frame write \(Y'=h\cdot Y\). Under the stationary reference law the pair \((X,Y')\) has density equal to a product of separate positive factors times \(e^{tX\cdot Y'}\), and \(h\) is independent Haar in these coordinates. With an independent standard Gaussian of dimension \(12V\), set \(Z=A X+B Y'+G\), \(A=\sqrt t e^s,\ B=\sqrt t e^{-s}\). The quadratic cross term in the Gaussian cancels the interaction. Consequently \(X,Y'\) are independent given \(Z\). The reference past and future, ending at \(X\) and starting at \(Y\), are independent given \(Z\) as well. Indeed the left past is drawn given \(X\), and the right future given \(h^{-1}\cdot Y'\), with independent Haar \(h\). For invariant endpoint tests the change of frame leaves their conditional expectations unchanged.

For a normalized tilt by \(F(X_0)G_1(X_n)>0\) of an \(n\)-crossing path, let \(D\) be its relative entropy against \(\mu_n\), and \(H_0,H_n\) the relative entropies of its endpoint marginals against \(\pi\). Augment the path by drawing the observation from its original conditional Gaussian kernel. Write \(f_s=E_\mu[F(X_0)\mid Z]\), \(g_s=E_\mu[G_1(X_n)\mid Z]\), \(c=E_\mu[F(X_0)G_1(X_n)]\) and \(p_s\) for the reference observation density. Under the tilt the observation density is \(p_sf_sg_s/c\). On crossing \(i\) put
\[
 J_{F,i}(s)=E_\nu|\nabla\log f_s(Z)|^2,\qquad
 J_{G,i}(s)=E_\nu|\nabla\log g_s(Z)|^2 .
\]
For bounded smooth strictly positive invariant endpoint tests one has the following auxiliary budget identities. The argument below for general field tilts does not need (5).
\[
 \sum_{i=0}^{n-1}\int J_{F,i}(s)\,ds=D-H_n,\qquad
 \sum_{i=0}^{n-1}\int J_{G,i}(s)\,ds=D-H_0.
 \tag{5}
\]
To see the signs, let \(v=E_\mu[AX-BY'\mid Z]\). Differentiating the Gaussian density gives \(\partial_s p=-\operatorname{div}(pv)\). The continuity equations for \(pf_s,pg_s\) have respective fluxes \(pf_s v+p\nabla f_s\) and \(pg_sv-p\nabla g_s\). This follows from conditional independence and \(\nabla E_\mu[F\mid Z]=\operatorname{Cov}_\mu(F,AX+BY'\mid Z)\). The \(Y'\) covariance vanishes for a left test, and the \(X\) covariance vanishes for a right test. The tilted density therefore has velocity \(v+\nabla\log f_s-\nabla\log g_s\). Integration by parts gives \(\partial_s E_\nu\log f_s=J_{F,i}\) and \(\partial_s E_\nu\log g_s=-J_{G,i}\). The mixed score terms cancel. On a fixed bounded interval the signals are bounded, scores are bounded and Gaussian tails justify these integrations.

At \(s\to+\infty\) the left slice is observed, and at \(s\to-\infty\) the right slice is observed up to its independent rotation. For example at the positive end, estimation from \(Z/A\) recovers any continuous function of \(X\) in mean square. Given \(X\) the remaining right signal is observed at amplitude \(B\to0\), and its bounded conditional averages converge to their values given \(X\). This follows by writing the conditional tilt of the right signal as \(e^{B y\cdot(Z-AX)}\) times its conditional prior and using \(Z-AX=B Y'+G\). At the other end exchange the roles of the banks. The conditional ratios stay between the fixed positive minimum and maximum of their endpoint tests, permitting passage to the logarithm and the tilted expectation. The left conditional factor runs from \(Q^{i+1}F(X_{i+1})\) to \(Q^iF(X_i)\). The right factor runs in the opposite direction. Telescoping yields (5), since subtracting the last-slice entropy cancels the terminal factor from \(D\).

For any field tilt, write \(H_{i,s}=D(\nu_{Z_i(s)}\|\mu_{Z_i(s)})\). Conditional independence of the reference endpoints given the observation and two applications of marginalization give
\[
 H_{i,s}\ge H_0+H_n-D .
 \tag{6}
\]
In detail the KL of the augmented path is \(D\). Its marginal on the observation and both endpoints has KL at least \(D(\nu_{0,Z}\|\mu_{0,Z})+D(\nu_{Z,n}\|\mu_{Z,n})-H_{i,s}\), by conditional relative entropy against a product. Each marginal KL dominates its corresponding endpoint KL. The same inequality holds for every subinterval and its two endpoint slices, with \(D\) replaced by that subinterval's KL.

### 3. Checking the comparison over all invariant tilts

We give the steps needed from the variational argument of YM-R215 so that the constants in (3) can be checked. For every gauge-invariant tilt \(\nu\) of \(\mu_N\) with finite \(D=D(\nu\|\mu_N)\) one obtains
\[
 \mathcal J_N(\nu):=\sum_{i=0}^{N-1}\int_\mathbb R H_{i,s}\frac{ds}{L(s)}
 \le aD.
 \tag{7}
\]

**Fisher cost.** For each crossing use the augmented field law with the same Gaussian observation channel. The relative score of the observation is
\[
 A(E_\nu[X\mid Z]-E_\mu[X\mid Z])
 +B(E_\nu[Y'\mid Z]-E_\mu[Y'\mid Z]).
\]
Condition additionally on \(Y'\) in the first difference. Conditional independence under \(\mu\) leaves \(E_\mu[X\mid Z]\) unchanged, and conditional Jensen bounds its squared norm by the version with that extra conditioning, averaged under \(\nu\). After subtracting \(B Y'\) the observation has signal \(A X\) and standard Gaussian noise. At each fixed \(Y'\), integrating \(A^2\) times the mean squared difference of the two conditional estimators in \(s\) costs at most the relative entropy of the two priors for \(X\). Indeed rescale to \(X+\sqrt r\,G\), \(r=A^{-2}\). Both output densities satisfy the heat equation in \(r\) and their relative entropy has derivative minus one half of the relative Fisher information. The score difference is the difference of conditional means divided by \(r\), and \(dr/ds=-2r\). Integration and data processing give the claim, including finite-entropy priors by working first on bounded \(s\)-intervals. Use \(X\) as side information on the right and reverse \(s\).

Denote relative Fisher information of the full observation by \(\mathcal I_{i,s}\). The left sum of squared-score integrals is at most \(D-H_N\), and the right sum at most \(D-H_0\). For example the left summand is bounded by \(D(\nu_{X,Y'}\|\mu_{X,Y'})-D(\nu_{Y'}\|\mu_{Y'})\). Both one-slice marginals of \(Y\) and \(Y'\) are gauge invariant and have the same orbit law, so their relative entropies agree. The joint relative entropy only increases when all the crossing variables \((X,h,Y)\) are retained. The reverse Markov chain rule now bounds the sum by \(D-H_N\), including arbitrary correlations in \(\nu\). The forward chain rule gives the other direction. Hence Minkowski in the direct sum of the \(L^2(ds\,d\nu)\) spaces gives
\[
 \sum_i\int\mathcal I_{i,s}\,ds
 \le(\sqrt{D-H_N}+\sqrt{D-H_0})^2\le4D .
 \tag{8}
\]

**Extremization.** Truncate the \(s\)-integral in (7) to \([-S,S]\) and define \(I_S=\int_{-S}^S ds/L(s)\). Maximize \(\mathcal J_{N,S}(\nu)-kD\) over invariant probability laws for any \(k>\sqrt{2tCI_S}\). A maximum exists. The field is compact, KL is lower semicontinuous and the smoothed marginal entropy is continuous in the weak topology. For the last assertion all shifts are bounded by a fixed \(R\) at fixed size, \(S\). Relative to a standard Gaussian density each mixture has likelihood between \(e^{-R|z|-R^2/2}\) and \(e^{R|z|}\). Thus ratios have logs bounded by \(2R|z|+R^2/2\), and a Gaussian times \(e^{R|z|}(1+|z|)\) dominates the entropy integral. A maximum has finite KL since the reference has value zero.

At a maximizer set \(h_{i,s}=d\nu_Z/d\mu_Z\) and
\[
 \Phi=\sum_i\int_{-S}^S E_G\log h_{i,s}(A X_i+B h_i^{\rm time}\cdot X_{i+1}+G)
                          \,\frac{ds}{L(s)} .
\]
Here \(h_i^{\rm time}\) denotes a temporal link field, and the average varies only the added Gaussian. The function is smooth and invariant. The supporting affine inequality for each output KL gives \(\mathcal J(\sigma)-\mathcal J(\nu)\ge\int\Phi\,d(\sigma-\nu)\). Therefore the maximizer also maximizes the affine objective \(\int\Phi\,d\sigma-kD(\sigma\|\mu_N)\). Its maximizer is the invariant density proportional to \(e^{\Phi/k}\). This reasoning needs no lower bound assumed for the initial candidate density.

At fixed \(s\) the gradient of the sum over crossings of the Gaussian averages has squared \(L^2(\nu)\) norm bounded by \(tL(s)\sum_i\mathcal I_{i,s}\). To verify the metric, old-slice derivatives and new-slice derivatives separately have disjoint supports within each list. Orthogonal tangent projection and Jensen bound their norms by \(A\sqrt{\sum\mathcal I_{i,s}}\) and \(B\sqrt{\sum\mathcal I_{i,s}}\). A temporal site rotation acts on six incident links, each spatial link counted at both ends. Simultaneous invariance gives the opposite rotation on the old slice, so the temporal contribution is bounded by \(12\min(A^2,B^2)\sum\mathcal I_{i,s}\). These are derivative estimates under the tilted field, since Gaussian averaging uses its unchanged conditional noise kernel. Cauchy–Schwarz in \(s\), followed by (8), yields
\[
 \int |d\Phi|^2d\nu\le t I_S\sum_i\int_{-S}^S\mathcal I_{i,s}ds\le4tI_S D.
\]
Applying (1) to the square root of the maximizing density gives \(D\le C\int|d\Phi|^2d\nu/(2k^2)\). Thus \(D=0\) at the maximum. First let \(k\downarrow\sqrt{2tCI_S}\), then \(S\uparrow\infty\), using monotone convergence. This proves (7) under (1).

### 4. Repeating a bridge proves the one-step improvement

Start with bounded smooth \(F>0\) at both endpoints of a stationary block of length \(n\). Write \(\eta\) for either of the two tilted endpoint marginals, \(H=D(\eta\|\pi)\), and \(D\) for the whole tilted block KL. The endpoints have the same marginal by reversibility and equal weights. Starting at law \(\eta\), draw the first tilted block, then draw each next block from the same tilted conditional law given its starting slice. This makes an invariant law on \(kn\) crossings in which every block has the specified tilted marginal. Under the reference the conditional law of each new block also depends only on that slice. The chain rule gives exactly
\[
 D_{\rm repeated}=H+k(D-H).
\]
Explicitly the repeated density relative to the stationary reference is the product of the \(k\) block likelihoods divided by the \(k-1\) shared-slice likelihoods \((d\eta/d\pi)(X_{\ell n})\). All factors are invariant, and integrating each terminal block gives the asserted normalization. Every crossing of each block still has its original observation marginal. Each has entropy at least \(2H-D\) by (6). Using (7), dividing by \(k\), and letting \(k\to\infty\) gives
\[
 n I(2H-D)\le a(D-H),\qquad D\ge\frac{2n+b}{n+b}\,H=\frac2{p_n}H .
 \tag{9}
\]
This is useful even when \(n=1\). Treating a single tilted block in isolation would pay its initial marginal entropy separately and would lose this feature.

Let \(c=\langle F,Q^nF\rangle_\pi\). The tilt gives \(D=2E_\eta\log F-\log c\). Gibbs' entropy inequality gives \(p_nE_\eta\log F-H\le\log E_\pi F^{p_n}\). Thus (9) gives \(\langle F,Q^nF\rangle_\pi\le\|F\|_{p_n}^2\). The projected Wilson transfer is positive semidefinite by the quaternion exponential kernel and the commuting gauge projection in YM-R193 Section 2. Cauchy–Schwarz for its \(n\)-th power gives the bilinear estimate with two different functions. A positive kernel lets us take absolute values of both inputs. Approximation by smooth invariant functions, truncation and duality give (3) on the stated spaces. The usual formal extremizer condition \(Q^nF=cF^{p-1}\) for a normalized symmetric maximizing \(F\) follows by first variation. The bridge repetition needs neither attainment nor this nonlinear equation.

To derive (4), write \(p=p_1\). For \(r\ge p\), the Markov Jensen inequality \(|Qf|^{r/p}\le Q(|f|^{r/p})\) and (3) give \(\|Qf\|_{\gamma r}\le\|f\|_r\), with \(\gamma=p'/p=1+2/b\). Iterate from \(r=2\). The \(t=0\) transfer averages directly to the constant, so its norm assertion follows separately.

### 5. Many separated slices and rare events

Let \(0\le j_1<\cdots<j_k\) with gaps at least \(n\). For any invariant full path tilt of relative entropy \(D\), let \(H_j\) be the marginal KL of the selected slice and \(D_{\ell}\) the KL of the \(\ell\)-th intervening whole block. In an interval of length \(n_\ell\) the \(n_\ell\) observation entropies integrated with \(1/L\) pay at least \(nI(H_{j_\ell}+H_{j_{\ell+1}}-D_\ell)\). Indeed for a positive right-hand side, (6) supplies \(n_\ell I\) times the bracket. A nonpositive bracket gives the inequality by nonnegativity. The Markov entropy chain rule gives \(\sum_\ell D_\ell-\sum_{\ell=2}^{k-1}H_{j_\ell}\le D\). Summing the intervals and using (7) yields
\[
 \sum_{\ell=1}^k H_{j_\ell}\le(1+b/n)D .
\]
This argument concerns invariant tilts, which suffice by applying it to the product tilt of nonnegative invariant observables. The Gibbs variational formula equivalently gives
\[
 E_\mu\prod_{\ell=1}^k F_\ell(X_{j_\ell})
 \le\prod_{\ell=1}^k\|F_\ell\|_{1+b/n}.
 \tag{10}
\]
This is written for nonnegative tests. Taking absolute values gives the bound for general tests. The number of observations is unrestricted. For \(k=2\), (3) gives the smaller exponent \(1+b/(2n+b)\).

At large separation (4) improves the exponent. For \(m=\lfloor n/2\rfloor\ge1\) put \(q=2\gamma^m\). Reversibility and (4) give \(\|Q^d\|_{q'\to q}\le1\) whenever \(d\ge2m\), using the \(L^2\) contraction for any remaining steps. In a product of slice tests apply this bound from the last time backward. At each multiplication use \(1/q'=1/p+1/q\), and at the endpoints use \(\|F\|_{q'}\le\|F\|_p\). This gives (10) with
\[
 p=(1-\gamma^{-\lfloor n/2\rfloor})^{-1}.
 \tag{11}
\]
Either exponent may be used wherever defined. For invariant events \(A_\ell\), the bound is \(\mu(\bigcap_\ell \{X_{j_\ell}\in A_\ell\})\le\prod_\ell\pi(A_\ell)^{1/p}\). This includes events of arbitrarily small stationary probability in the stated geometry. These are stationary joint-probability bounds. They do not give a uniform conditional estimate for every exterior.

A check on the need for the variational step can be seen in a simple Markov example. Let \(\pi(1)=e^{-K}\), \(Q=r\,{\rm Id}+(1-r)\pi\) on two points, with \(r=e^{-\sqrt K}\). At fixed \(n\) condition both endpoints to be 1. Put \(u_j=\pi(1)+(1-\pi(1))r^j\). Then \(D=-\log(\pi(1)u_n)=K+n\sqrt K+o(1)\) and \(H_0=H_n=K\). The probability of 1 at slice \(i\) under this tilt is \(u_i u_{n-i}/u_n\to1\). Its relative entropy is \(K-o(1)\). Yet the normalized square roots of these marginal likelihoods, lifted to different slices of the reference path, have inner products tending to zero. Indeed each is \(L^2\)-close to \(\mathbf1_{\{X_i=1\}}/\sqrt{\pi(1)}\), and the inner product of the latter pair at separation \(d\ge1\) is \(u_d\to0\). Thus large marginal entropy at many cuts need not align their square-root likelihoods. This example tests that proposed averaging argument only. The tilted Wilson argument uses (1), (7) and shared-boundary entropy, so it needs no such alignment.

### 6. What the improvement gives on a whole energy band

Let \(E_{\le K}\) be the spectral projection of \(Q\) on \([e^{-K},1]\) and let \(f\) be any invariant vector in its range. The inverse of \(Q^j\) on this band is bounded in \(L^2(\pi)\) by \(e^{jK}\), including for a superposition of modes. Apply (4) to \(Q^{-j}f\). For \(u\ge2\), using \(j=\lceil\log(u/2)/\log\gamma\rceil\) gives
\[
 \|f\|_u\le e^K (u/2)^{K/\log\gamma}\|f\|_2,\qquad
 \|\mathbf1_A f\|_2^2\le
    \pi(A)^{\,1-2/u} e^{2K}(u/2)^{2K/\log\gamma}\|f\|_2^2 .
 \tag{12}
\]
For \(u>2\) this bounds concentration on a rare set for every vector of the band, uniformly in its dimension. It does not count modes. For example, arbitrarily many independent Gaussian linear coordinates span a space on which all normalized linear combinations have the same one-dimensional normal law. Uniform moment control of vectors alone is compatible with arbitrarily large rank.

Here is also a necessary size check for (1). If \(Qv=\lambda v\) with \(0<\lambda<1\) and real mean-zero invariant \(\|v\|_2=1\), then
\[
               C\ge\frac{2I\lambda^2}{t(1-\lambda)^2} .
\]
Indeed \(v\) is bounded at fixed spatial volume by the continuous strictly positive ground transform. In the quadratic form bound of (3) with \(n=1\), take \(F=1+s v\). The left side is \(1+\lambda s^2\), and \(\|F\|_{p_1}^2=1+(p_1-1)s^2+o(s^2)\) by Taylor expansion. Thus \(\lambda\le b/(2+b)\), which gives the claim. The coefficient of (1) must already encode spectral information.

## Not done / not checked

GAP: the unconditioned entropy estimate at physical tuning remains open.

The time scale is conditional on (1) **for blocks of arbitrarily large length at the same spatial size and bare coupling**. For the diffusive conclusion to remain useful as spatial size and coupling change, the corresponding \(C\) must be controlled in the desired units. Applying a long-field Poincaré coefficient in its place would lose the entropy step. Ordinary contraction of one eigenfunction also gives no bound uniform over rare indicators. Equations (3)–(11) alone give no volume-uniform estimate of a transfer trace with its multiplicities. All restricted norms here act on gauge-invariant slice data, and the conclusion does not establish the required physical field LSI, any continuum existence assertion or the Yang–Mills mass gap.

## Resume here

Test whether the stationary argument only requires an entropy inequality for the special homogeneous potentials obtained at the maximizer. The growth of the trace with spatial volume is a separate question.
