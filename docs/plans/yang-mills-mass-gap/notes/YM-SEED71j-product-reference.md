# YM-SEED71j. A volume cost for the product of the true shell marginals

## Result

Keep the three one-bit masks, the original torus \(4s,8s,8s,8s\), and the outer history of SEED71i §6. Average over that history with its actual distribution. Within it let \(\mu\) denote the conditional visible layer law averaged over independent center flips of the layers. Let \(\nu\) be the product of its **actual** individual layer marginals. The two joint laws including the history are denoted by \(\mathbb P,\mathbb Q\), respectively.

There is a constant \(c>0\) and there are events E in the history and the visible layers such that as \(\beta,s\to\infty\),
\[
          \mathbb P(E^c)=o(1),\qquad
          \mathbb Q(E)\le e^{-c s^3}.                            \tag{1}
\]
In particular the unsigned second moment against this product is at least \((1-o(1))e^{c s^3}\). The separating statistic uses only readings even under each layer flip. No independent Wilson samples are assumed.

Let \(m=E_{\rm W}[S\mid B,D_\partial]\) under the original Wilson law and define
\[
        \mathcal T=E_{\mathbb Q}
            \left[\left(m\,\frac{d\mathbb P}{d\mathbb Q}\right)^2\right].
\]
Then
\[
       E_{\rm W}|m|\ \le\ o(1)+ e^{-cs^3/2}\sqrt{\mathcal T}.       \tag{2}
\]
Thus even a signed second moment of growth \(\exp(o(s^3))\) suffices. Conversely a nonvanishing sign along a subsequence forces exponential growth on that subsequence if the first absolute moment stays bounded below. The unsigned cost by itself gives no lower bound on the sign. Section 1 identifies the precise signed overlap and the obstruction to discarding its signs.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED60, SEED69 and SEED71c–i. The PI suggested the even product comparison, its normalized pair kernel and the likelihood test. Two author-side readers checked the half-space decomposition and the use of the ordinary variation at fixed supports. This is a paper estimate for the Wilson law.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED60-rotation SEED69-common-frame SEED71c-sign SEED71d-blanket SEED71h-longitudinal SEED71i-odd-kernel
do
    git show 15c6a8bb3:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Evenization and the paired test

Use SEED71i (2), (16)–(17). The visible \(V=(V_r)_{0\le r<s}\) consists of the longitudinal j links in the sufficient shell at the s levels, \(54s^2\) per level. The hidden free links F have anchors in the closed one-cell neighborhood outside the earlier pins P. Let O contain all raw links outside F and V. Keep \(B=(P,W,[K])\), the pins, short chart and connector modulo sign. Write \(\mathcal H_0=\sigma(O,B)\). This is precisely the earlier outer history, since O includes the rest of the shell. All expectations over \(\mathcal H_0\) below use the actual Wilson marginal.

At fixed history the deleted law factors as \(\pi_0(df)\prod_r\kappa_r(dv_r)\) on F and V. With crossing log weights \(H_r(f,v_r)\) and the connector sign \(S(f)\) set
\[
 C(v)=\int\prod_r\cosh H_r\,d\pi_0,\qquad
 A(v)=\int S\prod_r\sinh H_r\,d\pi_0 .
\]
Then \(m=A/C\), and the original conditional visible law is \(C\prod\kappa_r/D_0\) where \(D_0=\int C\prod\kappa_r\). Indeed the sufficient shell gives the same m even after revealing O. Each \(H_r\) is linear in its own visible layer. Thus C is even in every layer and A odd in every layer. Replacing each \(\kappa_r\) by its average \(\bar\kappa_r\) under simultaneous negation of all links of that layer leaves \(D_0\) and \(\int |A|\prod\kappa_r\) unchanged. The resulting \(\mu=C\prod\bar\kappa_r/D_0\) is the independent center symmetrization of the original conditional law. In particular every joint reading separately even in the layers, together with the history, has exactly its original law under \(\mathbb P\). We do not require fairness given \(\mathcal H_0\).

Use the following normalizations at this same history.
\[
 z_r(f)=\int\cosh H_r(f,v_r)d\bar\kappa_r,\quad
 \pi_*(df)=\frac{\prod_r z_r(f)}{D_0}\,\pi_0(df),\quad
 p_r=\cosh H_r/z_r,\quad q_r=\sinh H_r/z_r,\quad
 w_r(v_r)=\int p_r(f,v_r)d\pi_* .
\]
Here \(\pi_*\) represents the true hidden **orbit** marginal, since every hidden flip preserves the cosh factors. Its representative sign need not have the actual unquotiented marginal. This gives
\[
 \frac C{D_0}=\int\prod_r p_r\,d\pi_*,\quad
 \frac A{D_0}=\int S\prod_r q_r\,d\pi_*,\quad
                  \nu=\prod_r w_r\,d\bar\kappa_r .                \tag{3}
\]
With two independent draws \(f,f'\) from \(\pi_*\) at the common history,
\[
 \begin{split}
 L_r(f,f')&=\int\frac{q_r(f,v_r)q_r(f',v_r)}{w_r(v_r)}d\bar\kappa_r,\\
 \mathcal T&= E_{\mathcal H_0}\int S(f) S(f')\prod_r L_r(f,f')
                                           \,d\pi_*(f)d\pi_*(f'). \tag{4}
 \end{split}
\]
All integrals are finite by positivity and bounded crossing factors at each finite regulator. Each \(L_r\) is a positive semidefinite contraction on \(L^2(\pi_*)\). Indeed the quadratic form on h integrates \(|\int h q_r\,d\pi_*|^2/w_r\), bounded by integrating \(\int |h|^2 p_r\,d\pi_*\) since \(|q_r|\le p_r\). Formula (4) is a pointwise product on a common pair, with no operator composition.

Replacing q by p and omitting both S factors gives exactly \(E_{\mathbb Q}(d\mathbb P/d\mathbb Q)^2\). This positive majorant is exponentially large by (1) and Cauchy–Schwarz on E. For (2), use \(E_{\rm W}|m|=E_{\mathbb P}|m|\), bound the contribution on \(E^c\) by its probability and use Cauchy–Schwarz against \(\mathbb Q\) on E. Since \(m^2\le |m|\le1\), (2) suffices for the sign information by SEED71i (1) if its right side tends to zero.

### 2. The boundary projection

Use the first exterior time plane \(t=2s\), with normal coordinate \(n=t-2s\) and the other three axes tangential. Use j levels and the other two spatial coordinates well inside the current cell, for example in its middle half or at any fixed positive fractional margin. On any fixed patch there, for large s, the free coordinates at fixed \(\mathcal H_0\) are
* every positive link anchored at \(n<0\), including normal links leading to the boundary,
* just the positive j links at \(n=0\).

All other local links are in O. This follows from the high plane in SEED71d §2. In particular \(t=2s-1\) is in the neighboring time cell with no pins and the chart B is far away. Call this the free set in the infinite planar model. Use oriented exterior faces \(t_x\) starting at tangential x on \(n=0\), taking first the j edge and then the positive normal. Also write \(t_x\) for the unit face cochain. Its only free edge is the first one.

Use real cochains with counting norms, \(d=d_1\) the link-to-face difference and \(d_2\) the next difference. Let \(\Pi_f\) project onto the closed span of \(da\) with a finitely supported on free edges. For any compact face cochain t and \(\eta>0\) there is a decomposition
\[
 t=da+b+g,\quad
 a\text{ compact and free},\quad b\text{ compact},\quad
 (d^*b)_{\rm free}=0,\quad \|g\|_2\le\eta,\quad
                          \|da-\Pi_f t\|_2\le\eta .                \tag{5}
\]
Here and below compact on the lattice means finite support.

To check density, suppose a square-summable face field h is orthogonal to every such b. Tests \(d_2^*w\) give \(d_2 h=0\). On faces based at \(n\ge0\) each free row of the curl matrix uses only the boundary j entries, and the rows \(t_x\) read them individually. Subtracting the corresponding finite linear combination of \(t_x\) from any such row's unit cochain gives an admissible b. Thus h on these faces coincides with \(da_0\) for the square-summable boundary j field \(a_0(x)=h(t_x)\), extended by zero. Subtract \(da_0\). The remaining closed field h' vanishes at \(n\ge0\).

Take tangential Fourier variables k, \(q_i=e^{ik_i}-1\), \(\lambda=\sum_i |q_i|^2\), and let \(d_{\rm tan}\) denote the tangential differential on forms, including forms with a normal index. For \(\lambda\ge u>0\) the potential \(1_{\lambda\ge u}d_{\rm tan}^*h'/\lambda\) is square summable and still supported at \(n<0\). Its curl is \(1_{\lambda\ge u}h'\) by the tangential anticommutator and the anticommutation of the normal differential with \(d_{\rm tan}^*\). Let \(u\downarrow0\), using that \(\lambda=0\) has measure zero. Compact truncations of these potentials and \(a_0\) suffice because d is bounded. This identifies the orthogonal complement of the b tests and proves (5).

The interface matrix \(\langle t_x,\Pi_f t_y\rangle\) is translation invariant in the tangential coordinates. With \(\lambda_\perp=\lambda-|q_j|^2\) and \(0<\alpha<1\) given by \(\alpha+\alpha^{-1}=2+\lambda\) for \(\lambda>0\), its Fourier multiplier is
\[
             c(k)=\left(1+\frac{\lambda_\perp}{1-\alpha}\right)^{-1}.
                                                                    \tag{6}
\]
Indeed let the boundary tangential potential be \(u e_j\) at this frequency. The exterior normal faces and boundary tangential faces cost \((1+\lambda_\perp)|u|^2\) in squared curl norm. Minimizing each inward normal link variable eliminates the component of the tangential difference along q. With \(P_q=I-qq^*/\lambda\), the remaining inward cost for the projected tangential fields \(v_h\) at depths \(h\ge1\) is
\[
   \sum_{h\ge1} \left(|v_h-v_{h-1}|^2+\lambda |v_h|^2\right),
                       \qquad v_0=P_q e_j u .
\]
Its minimizer is \(v_h=\alpha^h v_0\) by the second difference equation and strict convexity, with minimum \((1-\alpha)|v_0|^2\). Hence total minimum per \(|u|^2\) is \(1+\lambda_\perp+(1-\alpha)\lambda_\perp/\lambda=1/c(k)\). This computes the dual squared norm of an exterior-face test on the curl space by maximizing \(2\operatorname{Re}(\bar t u)-|u|^2/c(k)\) for its tangential Fourier coefficient t. The minimizers can first be used away from \(\lambda=0\), where one can take tangential potentials \(\alpha^h u e_j\) and solve for the normal components in \(\ell^2\), then approximate by finite support and remove the cutoff. This proves (6).

With normalized Fourier integration set
\[
             c_0=\int c(k)\,dk,\qquad c_1=\int c(k)\cos k_j\,dk<0 .
\]
At fixed \(\lambda_\perp>0\), c is strictly increasing in \(|q_j|^2=2-2\cos k_j\). Its covariance with \(\cos k_j\) is strictly negative, proving the sign. Thus for adjacent x and \(x+e_j\) the projected covariance has diagonals \(c_0\) and off-diagonal \(c_1\).

### 3. An ordinary moment comparison on translated fixed supports

Write \(\delta=\beta^{-1/2}\), use the signed coordinate paths of SEED69 from a local root at \(n=1\), and fix a unit color i. Write \(F_i(g)\) for the linear combination with coefficients g of the i components of \(\delta^{-1}\operatorname{Im}U_f\) in that common frame. In this section F with a subscript denotes framed curvature. Write \(Z_a=\delta^{-1}D_{a,i}\sum c_f\) and \(\partial_a=\delta D_{a,i}\) for the parallel score and variation of SEED69 (5). For any fixed compact a and g,
\[
 E_{\rm W} Z_a W= E_{\rm W}\partial_a W,\qquad
 Z_a= F_i(da)+o_{L^p}(1),\qquad
               \partial_a F_i(g)=\langle da,g\rangle+o_{L^p}(1)   \tag{7}
\]
for smooth W in the first identity and fixed finite p in the estimates. All local moments of \(F_i(g)\) are bounded uniformly at fixed g. In the first identity the unscaled generator on each edge is left or right invariant in its own variable. In the others the framed links tend to identity in every fixed moment at rate \(O(\delta)\) on fixed paths by SEED69 (4). The action derivative adds each signed incident face in the frame at its insertion. Transporting to the common root costs \(O_{p,a}(\delta)\) by the bounded path lengths and face moments. The derivative of scaled imaginary curvature at identity is the oriented sum of link increments. Derivatives of the conjugating paths contribute commutators with a face differing from identity by \(O_p(\delta)\). These observations give (7).

We need two limits for fixed g in the **ordinary** law. They are
\[
 \lim E_{\rm W}F_i(g)^2=\|\Pi g\|_2^2\le\|g\|_2^2,\qquad
 \operatorname{Cov}_{\rm W}(F_i(g)^2,F_i(g')^2)\longrightarrow0    \tag{8}
\]
when \(g'\) and its root are translated to torus distance tending to infinity. Here \(\Pi\) is the infinite-lattice projection onto the closure of all compact curls. No mixing estimate for the fixed-pin law is used.

For detail, take an auxiliary fixed radius R much larger than the supports at the first root. For each face f there use \(v(f,R)=\chi_{f,R}d^* A_4^{-1}t_f\) from SEED69 §1, with \(t_f\) the unit face cochain. Let \(a_R=\sum_f g(f)v(f,R)\). Equations (6)–(10) there with \(J=O(R)\), fixed moment order and \(\beta,s\) sufficiently large give
\[
            \|F_i(g)-Z_{a_R}\|_2
                     \le C_g R^{-1/2}+O_{g,R}(\delta).
\]
Indeed the cutoff error is controlled by (8) there, and every term involving a rotation difference tends to zero at fixed R. Also \(d a_R\to\Pi g\) in counting \(\ell^2\). The uncut link kernel decays as inverse cube, so the potentials converge in \(\ell^2\), and the curl of the uncut kernel has Fourier multiplier \(d d^*/\sum_{\mu=1}^4|e^{ik_\mu}-1|^2\), the indicated projection.

In \(E_{\rm W}F_i(g)^2 W\) replace one factor by \(Z_{a_R}\) with cost \(O_g(R^{-1/2})+o_R(1)\) as the regulators grow at fixed R, for either \(W=1\) or \(W=F_i(g')^2\). This uses the uniform fourth and eighth moments. The distant W has zero derivative for large separation at fixed R. Thus by (7) the replaced value is \(\langle d a_R,g\rangle E_{\rm W}W+o_R(1)\). Let R grow after the regulator limit. This proves both statements in (8) along every such sequence.

### 4. A conditional test on two adjacent layers

For the adjacent faces \(t_1,t_2\) of §2 choose paths from the same root to their bases using only O, running on \(n=1\) and then down by a normal link. For \(a'=1,2\) define
\[
 X_{a'}=\tfrac12\sqrt\beta\ i\cdot
       \operatorname{Im}(G_{a'} U_{t_{a'}}^2 G_{a'}^{-1}),
\]
with \(G_{a'}\) the corresponding transport. This reads O and just one visible edge. Squaring makes it even on its layer. It equals \(F_i(t_{a'})+O_{L^p}(\delta)\) for each fixed p. Indeed \(\operatorname{Im}(u^2)/2=\operatorname{Re}(u)\operatorname{Im}u\), and changing a fixed root path changes the frame by a fixed loop with \(L^p\) distance \(O_p(\delta)\) from identity.

Take (5) separately for the two faces, with fixed small \(\eta\). For each b there is a variable \(B_b\) read from O alone with
\[
                      B_b=F_i(b)+O_{L^p,b}(\delta).
\]
To see this, linearize the framed plaquettes as in SEED69 §2. To first order the result is the scaled imaginary link field paired with \(d^*b\). This compact flow is divergence free on the fixed edges and hence a finite linear combination of oriented cycles in that graph, by a spanning forest on its finite support. Join the cycles to the root by fixed paths in O, possible through plane \(n=1\). Use the same combination of the scaled imaginary parts of the based loop holonomies. Expansion in the original common frame cancels the out-and-back paths to first order and has \(L^p\) error \(O_{p,b}(\delta)\). All paths fit once the regulator is sufficiently large.

Put \(Y_{a'}=X_{a'}-B_{b_{a'}}\). These are still separately even readings with one visible layer each. For a frequency vector \(t\in\{(1,0),(0,1),(1,1)\}\), put \(Y_t=t\cdot (Y_1,Y_2)\). Use the same linear combinations \(a_t,g_t,T_t\) of the two variations, errors and unit faces, respectively. Put \(v_t=\|\Pi_f T_t\|_2^2\). Then in the true Wilson law,
\[
 \begin{split}
  Y_t-Z_{a_t}&=F_i(g_t)+o_{L^2}(1),\qquad \|g_t\|_2\le 2\eta,\\
  \partial_{a_t}Y_t&=\langle da_t,T_t\rangle+o_{L^2}(1),
                \qquad |\langle da_t,T_t\rangle-v_t|\le 4\eta .   \tag{9}
 \end{split}
\]
The O terms are fixed by the variations. The same derivative computation as (7) applies to the squared face, with its factor \(1/2\).

Let \(\mathcal J\) be \(\mathcal H_0\) together with any previously read such pairs in patches disjoint from the current variation support. For sufficiently large s all free variations here miss B as well. Write
\(\phi_t(u)=E_{\rm W}[\exp(i_{\mathbb C}uY_t)\mid\mathcal J]\), where \(i_{\mathbb C}^2=-1\). Then
\[
 \left|\phi_t(1)-e^{-v_t/2}\right|
 \le 4\eta+ E_{\rm W}[|F_i(g_t)|+D_t\mid\mathcal J],
                  \qquad \|D_t\|_2=o(1).                          \tag{10}
\]
Here \(D_t\) is the sum of absolute errors in (9). Indeed apply (7) to the exponential times a bounded function of the history, which is unchanged under every varied link. Haar integration on those links permits even measurable history tests. Differentiation in u gives \(\phi'_t=-uv_t\phi_t\) up to the displayed right-hand error for \(0\le u\le1\). The forward integrating kernel has modulus at most one. This proves (10). The left side depends only on the even readings and history. Its law is identical under \(\mathbb P\) and the original law. Estimates of the errors on the right are made under the original law throughout.

By (6), the limiting characteristic function values for the three tests have product defect
\[
                   \Delta=e^{-c_0-c_1}-e^{-c_0}>0.                \tag{11}
\]
In particular if each conditional characteristic value differs from its displayed Gaussian target by at most \(\Delta/6\), the conditional joint value differs from the product of its two marginal values by at least \(\Delta/2\). This is a fixed nonproduct test, with no need to estimate the law of the subtracted O terms.

### 5. Many forecasts with the original conditioning

Choose \(\eta>0\) small compared with \(\Delta\) and fix the decompositions once. Take an integer patch radius large enough for both sets of supports, paths, and incident squares. Pack \(N\ge c_*s^3\) translated pairs at that fixed spacing with disjoint patches in the middle half of the three spatial coordinates on \(t_{\rm time}=2s\). The constant \(c_*>0\) can be small. Enumerate deterministically and let \(\mathcal J_{j'-1}\) contain \(\mathcal H_0\) and the first \(j'-1\) pairs of Y readings. A step is good when the three tests of §4 meet their \(\Delta/6\) tolerances at that history.

For fixed t write \(R_{j'}=F_i(g_{t,j'})^2\) on the translated patch. These variables have bounded second moments and a common mean at most \(4\eta^2+o(1)\) by (8). On any deterministic block of a fixed positive fraction of the N sites the average of the centered \(R_{j'}\) tends to zero in \(L^2\). In fact only a bounded number of neighbors per site lie within any fixed distance. For more distant pairs the covariance bound in (8) applies uniformly in the iterated limit of large regulators and then large distance, by contradiction along sequences. This proves the block assertion by expanding its variance.

The same conclusion holds for the full average of the forecasts:
\[
 \left\|\frac1N\sum_{j'=1}^N
    E_{\rm W}[R_{j'}-E_{\rm W}R_{j'}\mid\mathcal J_{j'-1}]
                                                 \right\|_2=o(1). \tag{12}
\]
For a proof divide the list into b nearly equal consecutive blocks, with b fixed first. Replacing the projecting history by the history just before each block gives a vanishing norm by block concentration and Jensen. For the difference dualize against any unit \(L^2\) variable Z. Write \(P_i=E_{\rm W}[\cdot\mid\mathcal J_i]\). On a block \((u,v]\) the norm of \((P_{j'-1}-P_u)Z\) is at most \(\|(P_v-P_u)Z\|_2\). These latter increments on distinct blocks are orthogonal. Cauchy–Schwarz bounds the difference by
\[
 \sup_{j'}\|R_{j'}-E_{\rm W}R_{j'}\|_2
                        \left(\sum_{(u,v]}((v-u)/N)^2\right)^{1/2}.
\]
Take the regulator limit and then \(b\to\infty\). No independence of the forecasts has been used.

By conditional Jensen and (12), the average conditional absolute residual in (10) is at most \(2\eta+o_{\Pr}(1)\) for each t. The average contribution from \(D_t\) is \(o_{\Pr}(1)\) by the uniform ordinary mean bound on translates. The sum over the three tests of the average absolute characteristic errors is thus at most \(18\eta+o_{\Pr}(1)\). Choose, for instance, \(\eta<\Delta/500\) before packing. With probability tending to one at least half of the steps are good. This last statement concerns only the history and even tests, so holds under \(\mathbb P\).

### 6. Separation from the product law

On the pair history under \(\mathbb Q\), each new pair has a conditional product law. Indeed with the outer history fixed, earlier readings impose individual readings within each of the independent layers. The two new readings are on different layers. They may use layers already sampled. This argument uses the actual individual readings, with no joint compression of earlier pairs.

At every good step, the conditional total variation between the \(\mathbb P\) and \(\mathbb Q\) pair laws is at least \(\Delta/12\). Each of the three unit-modulus tests changes by at most twice total variation, and the product law has zero product defect. Thus the conditional affinity is at most \(1-\gamma\), with \(\gamma=(\Delta/12)^2/2\), by Cauchy–Schwarz on the difference and sum of square roots. Elsewhere it is at most one.

Let \(\ell_k=d(\mathbb Q|_{\mathcal J_k})/d(\mathbb P|_{\mathcal J_k})\) and let \(G_k\) be the good count through k. The laws are equivalent by finite-regulator positivity in (3), including on the projected histories. Starting at 1, the process
\[
                       \sqrt{\ell_k}\,(1-\gamma)^{-G_k}
\]
is a nonnegative \(\mathbb P\)-supermartingale since the good indicator is predictable and the conditional mean of the square root likelihood increment is exactly the conditional affinity. Put \(d=-\log(1-\gamma)>0\). On \(G_N\ge N/2,\ \ell_N>e^{-dN/2}\) this process exceeds \(e^{dN/4}\). Hence the event \(E=\{\ell_N\le e^{-dN/2}\}\) has
\[
       \mathbb P(E^c)\le\mathbb P(G_N<N/2)+e^{-dN/4}=o(1),
                     \qquad \mathbb Q(E)\le e^{-dN/2}.
\]
This proves (1) with \(c=d c_*/2\). The same argument works for equivalent product references across whole layers at fixed history. It never assumes independence within a layer.

Two extensions follow with the same projections.

* Write \(\mathcal T_0=E_{\mathbb Q}[(m\,d\mathbb P/d\mathbb Q)^2\mid\mathcal H_0]\). In (2) one may replace the second term by
\[
 \Pr(\mathcal T_0>e^{c's^3})+ e^{-(c-c')s^3/2}
\]
for any \(0<c'<c\). Indeed split off the exceptional histories before Cauchy–Schwarz. This needs control only in probability with respect to the true outer history.
* Suppose the alternative law, at fixed outer history, is a product over a deterministic partition of the levels, with arbitrary dependence inside each group. Assume equivalence and that at least \(\zeta s\) adjacent pairs of levels belong to distinct groups, for fixed \(\zeta>0\). Remove the first and last \(\zeta s/4\) levels, up to rounding, leaving at least \(\zeta s/2-O(1)\) such pairs. Thin greedily to fixed disjoint patch spacing and pack the other two spatial directions as before. All steps still have nonproduct defect against conditional products because the previously recorded individual readings specify separate data for each group. Thus (1) holds with \(c_\zeta>0\), including for contiguous blocks of bounded length. The same Wilson witness argument applies without refitting the individual group laws.

## Not done / not checked

**GAP:** The true signed product (4) still needs an upper bound. For example \(\limsup s^{-3}\log(1+\mathcal T)<c\) suffices by (2). An exponential lower bound for the positive comparison cannot rule out cancellation of the signed integrals, or determine sign information under the actual law. The unsigned chart \(I(W,[K];D\mid P)\) is a separate problem from the positive second moment here. No full-mask or continuum gap estimate follows.

Only fixed patches were needed in the proof of (1). In (8) take the regulator limit before removing the auxiliary score cutoff. In (12) remove the block partition after that limit. On the running family use \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\), first cutoff at fixed issued index with \(\beta,s\to\infty\) and then the same outer returns. No replacement of these volumes or new measurements.

## Resume here

Try a reference retaining adjacent layers jointly. A product of small fixed groups still has many seams. A successful comparison should price the signed contribution relative to its common even law at those seams, without assuming that small norms of individual operators control their pointwise product.
