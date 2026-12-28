# YM-SEED9. Two-ended force contraction and a test on ordinary Wilson annuli

## Result

For the empty mask take the actual separation \(D=j-i\ge s/2\) of SEED4. The signed heat cost B of that note, or Q in the 49-node approximation, pairs two centered vectors at **any** intermediate skin. The inner vector comes from ordinary force prediction. The outer vector is the centered response of the signed quadratic form, with its full likelihood weight. Both propagate under ordinary posterior kernels. The tilt costs a single numerical constant, independent of the number of annuli.

Equation (6) below is a directional sufficient test, using only the two indicated vectors. Equations (8)–(11) instead use two-replica orientations. There is a version with no heat-conditioned draws or fitted centers. A strong-coupling control of the force calculation for \(0<\beta<2/9\) is
\[
 B\ \le\ \frac{256}{27}n\alpha^{2D}
             \exp(16n\alpha^h),\qquad
 \alpha=9\beta/2,\qquad 2\le h<D,                                  \tag{1}
\]
where \(n=|X|\le108s^3\). Use \(h=\lfloor D/2\rfloor\), for example. The estimate tests the full integrated contrast. It retains the surface factor n only once outside the exponential. The running-coupling bound is open.

## Labels

**Conjectured** pending independent review. **Source-claims** for prior paper results. Paper calculation only. No run, implementation or physical success claim.

## Evidence and dependencies

SEED4 gives the heat interpolation. SEED5 and SEED6 give the continuous and discrete Laplace forms. SEED7 supplies the sign experiment. We use the information count in SEED6 §6, R136 (2) and the common-prefix estimate of SEED8 §3. SEED8 concerns one integrated exchange. Here the intermediate **unordered** pairs may be retained too. Three parallel author-side analyses contributed the orientation, posterior comparison and force controls. The signed dual construction below keeps the actual terminal weighting.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 7ae33e762:"$N/YM-SEED6-signed.md" | grep '^###'
git show 7ae33e762:"$N/YM-SEED8-buffer.md" | grep '^###'
git show 7ae33e762:"$N/YM-R136-ball-transport.md" | head -20
~~~

### 1. The physical family and the terminal vector

Use the ordinary \(4s\times(8s)^3\) periodic SU(2) Wilson law, probability Haar on the positive links, with weight proportional to \(\exp[-\beta\sum_f (1-\operatorname{ReTr}U_f/2)]\). For integer \(s\ge8\) let \(\partial_k\) consist of all positive links anchored on the one-anchor boundary of \([-k,s-1+k]^4\). Let \(X=\partial_i,\ Y=\partial_j\) with \(0\le i\le\lfloor s/4\rfloor,\ \lceil3s/4\rceil\le j\le s\). The first mask has no earlier neighboring pins. Let Z be X after independent unit-sphere \(\Delta/2\) heat for time u. For the moment fix i,j. The brackets below denote integration in u and expectation over the true field and observation. Use SEED4's middle interval
\[
 \eta=10^{-6},\quad n_*=108s^3,\qquad
 u_0=\frac{\eta}{18\beta n_*},\qquad
 U=\max\left\{\tfrac{26}3\log2,\
              \tfrac{126\log2+\log(n_*/(\eta\beta^2))}{12}\right\}.
\]
The identities apply to any bounded positive heat interval, even below \(\beta=1\). The endpoint allowances from SEED4 use \(\beta\ge1\). Section 5 supplies a separate full-heat control.

Given \(Z=z\), denote the unconditional Y law by \(\nu\), the Z density given \(Y=y\) by \(p_y\), the marginal density by p and \(t_y=p_y/p\). Write \(\pi(dy)=t_y\nu(dy)\) for the ordinary posterior. Take \(v_y=\nabla\log p_y-\nabla\log p\). Let K denote either
\[
 k(t,b)=2t^2b^2/(t+b)^3,\qquad
 k_{49}(t,b)=(\log2)\sum_{l=2^{-24},2^{-23},\ldots,2^{24}}
                                    l^3t^2 b^2 e^{-l(t+b)}
\]
with l running through powers of two. Denote the corresponding cost by \(C=B\) or \(C=Q\), respectively, and set
\[
 c_K=16/27 \quad\text{or}\quad (401/400)(16/27).
\]
At fixed z introduce the terminal operator
\[
 (\mathcal L f)(y)=\frac2{t_y}\int K(t_y,t_{y'})
                         [f(y)-f(y')]\,d\nu(y'),\qquad R_m=\mathcal L v .
                                                                    \tag{2}
\]
This already includes the subtraction. For a node l its contribution before the quadrature coefficient is \(2 t_y e^{-lt_y}M_l(v_y-E_{\mu_l}v)\) with \(M_l=\int t^2 e^{-lt}d\nu,\ \mu_l=t^2e^{-lt}\nu/M_l\), exactly the SEED6 tilt. For k integrate with coefficient \(l^2 dl\). For the discrete form use \((\log 2)l^3\). Adding any common function of z to v changes nothing.

In \(L^2(\pi)\), \(\mathcal L\) is self-adjoint, annihilates constants and satisfies
\[
             0\le\mathcal L\le c_K I,\qquad
     C=\langle v_Y\cdot R_m\rangle,\qquad
             \langle\|R_m\|^2\rangle\le c_K C .                    \tag{3}
\]
Indeed its quadratic form is \(\iint K(t,b)\|f(y)-f(y')\|^2d\nu d\nu'\). Its diagonal multiplier is at most \(c_K\) since \(k(t,b)\le(8/27)t\) and \(k_{49}\le(401/400)k\) by SEED6 (4). The subtracted integral operator is positive by the sum or integral of rank-one kernels in the two likelihoods. This saves the factor two one would incur bounding a squared difference by two squares. The last inequality follows by \(\mathcal L^2\le c_K\mathcal L\).

### 2. Opposite directions and a common cut

Choose nested skins \(H_0=\partial_{i+h},H_1,\ldots,H_m=Y\), \(2\le h<D\), in increasing order. The original vector S of the three left derivatives of log Wilson weight at each X link uses anchors strictly inside \(H_0\). Define
\[
 F_k=E[S\mid Z,H_k]-E[S\mid Z],\qquad
 R_k=E[R_m\mid Z,H_k].
\]
Here \(R_m\) in (2) is evaluated at Y. By SEED4 (5), \(F_m=v_Y\). At fixed z both vectors are centered. Each one-anchor skin separates strictly inner from strictly outer anchors. The observation multiplies an interior factor only. Thus
\[
 E[F_k\mid Z,H_{k+1}]=F_{k+1},\qquad
 E[R_{k+1}\mid Z,H_k]=R_k .
\]
For R this averages the function with parameter z over the **unmodified exterior** given \(H_k\). In particular the propagation never divides by a small tilted normalizer. Conditioning across a cut gives
\[
 C=\langle F_k\cdot R_k\rangle,\qquad
 C^2\le W_k U_k,\quad W_k=\langle\|F_k\|^2\rangle,\quad
                              U_k=\langle\|R_k\|^2\rangle.          \tag{4}
\]
The exact pairing follows also by moving one conditional expectation at a time. The two decrement identities are
\[
 W_k-W_{k+1}=\langle\|F_k-F_{k+1}\|^2\rangle,\qquad
 U_{k+1}-U_k=\langle\|R_{k+1}-R_k\|^2\rangle .                     \tag{5}
\]
These are orthogonal projections in the same true law. They remain true in the direct sum over a predetermined i,j distribution when the schedule has a common number of stages. One can also apply each final bound separately and average. No individual skin is assumed to give the same contraction for every possible test.

For a cut c, suppose the right sides of (5) are at least \(a_k W_k\) for \(k<c\) and \(b_k U_{k+1}\) for \(k\ge c\), respectively, with fractions in \([0,1]\). From (3)–(5),
\[
 C\le c_K W_0 \prod_{k<c}(1-a_k)\prod_{k\ge c}(1-b_k),\qquad
 W_0\le 2 I(X;H_0)\le42 r_X.                                     \tag{6}
\]
Here \(r_X\) is the cycle rank of the skin X. If \(C=0\) no division is needed. The information estimate follows by the heat derivative of mutual information and SEED6 (12), whose proof only requires vertex separation from X. In a direct sum use the averaged rank. More precisely \(W_0=2[I(Z_{u_0};H_0)-I(Z_U;H_0)]\). The centering and derivative are with the full observation. The raw force is never charged as the residual.

For \(B\), a sufficient total log loss is
\[
 \sum_{k<c}-\log(1-a_k)+\sum_{k\ge c}-\log(1-b_k)
 \ \ge\ \log\frac{(16/27)42r_X}{2\epsilon-\epsilon^2-2\eta},
                      \qquad \epsilon=1/150000 .                   \tag{7}
\]
A fraction one gives success directly. For Q use \(c_K\) for the discrete kernel and \(11\cdot10^{-6}\) in the denominator by SEED6 (7). In particular no factor raised to the number of stages is needed to transfer between the actual measure and the tilt. The right side is at most \(3\log s\) plus a constant. The sufficient fractions themselves are unknown on the running family.

### 3. A two-copy test that keeps the center

There is a second way of controlling the pairing. Draw two independent full fields conditional on **the same z**, at each fixed u. Denote their sequence of skin readings by \(H_k,H'_k\). Marginalizing the fields between cuts gives a Markov chain of skins. Denote its successive ordinary annular transfer densities by \(T_k(x,y)\), \(k=0,\ldots,m-1\). They may be obtained by the SEED8 §1 integrations, with the annuli between the listed skins. Assign each within-skin factor once. Any redistribution of positive row or column factors cancels below. The common interior factor involving z is attached to the first skin only.

Choose a deterministic measurable order for the two readings on each skin. Ties have measure zero. For the ordered pair \(x,x'\) at skin k and \(y,y'\) at the next skin put
\[
 A_k=T_k(x,y)T_k(x',y'),\qquad B_k=T_k(x,y')T_k(x',y),\qquad
                     \theta_k=\frac{A_k-B_k}{A_k+B_k}.
\]
Condition on all the unordered pairs. The assignment signs \(\sigma_k\) record whether the first copy has the first or second reading in the chosen order. Their density is proportional to the product of \(A_k\) for equal neighboring signs and \(B_k\) otherwise. The endpoint factors are unchanged by ordering. Consequently \(\sigma_0\) is fair and the increments \(\sigma_k\sigma_{k+1}\) are mutually independent given the unordered pairs, with means \(\theta_k\). The sign of the product depends only on the endpoint order conventions.

By independence before this conditioning, C is half the mean pairing of the two original differences \(F_0-F'_0,\ R_m-R'_m\). In the unordered description replace those differences by their ordered versions times the corresponding signs. Thus their ordered pairing is multiplied by the **signed** product of the \(\theta_k\). Splitting that product at c and applying Cauchy–Schwarz gives
\[
 \begin{split}
 C^2 \le&
 \left\langle\tfrac12\|F_0-F'_0\|^2\prod_{k<c}\theta_k^2\right\rangle
 \left\langle\tfrac12\|R_m-R'_m\|^2\prod_{k\ge c}\theta_k^2\right\rangle,\\
 C\le&\ c_K\left\langle\tfrac12\|F_0-F'_0\|^2
                                        \prod_{k<m}\theta_k^2\right\rangle .
 \end{split}                                                       \tag{8}
\]
Use \(c=m\) and (3) in the second line. The sampled pairs are dependent across annuli. The proof never multiplies their unconditional means. The second line contains no terminal likelihood evaluations, and the common nonlocal score \(E[S\mid Z]\) cancels identically in the difference.

In that second line one can replace the squared difference by the Euclidean product of two independent transition differences, as an upper estimate. From each start run two conditionally independent copies of a transition on the interior of \(H_0\), stationary at the fixed \(z,H_0\) of that start, and take the original S in each output. Use independent randomness in the two fields. The weight depends only on the skin readings. Conditional on those readings and z, the inner fields have their true conditional laws by separation. The expected product after averaging the runs is the square of the difference of transition means. Jensen over the starts gives the claimed sign. This still requires the two independent starts conditional on z. Duplicating one start as both copies is invalid.

### 4. Removing the heat-conditioned draws

Define \(T(x,x')\in[0,1]\) as the expected product \(\prod_{k<m}\theta_k^2\) under two independent **ordinary outward** paths given \(H_0=x,x'\). There is no z dependence. Set \(b(x)=\sup_{x'}T(x,x')\). This is a measurable maximum by continuity and compactness. A pointwise test is \(C\le c_K W_0\sup_x b(x)\) by (8). There is also a version with a price for bad readings. Suppose \(T(x,x')\le b_0\) whenever at least one of the two readings lies outside a measurable bad set E. Then
\[
 C\le c_K\left[b_0 W_0+
             4 E_{H_0}\mathbf1_E(H_0)
             D_{\rm KL}(P_{X\mid H_0}\Vert P_X)\right]
    \le c_K\left[42r_X b_0+96\beta n\,\Pr(H_0\in E)\right].          \tag{9}
\]
In particular E may be \(\{b>b_0\}\). Indeed only a pair of bad readings can exceed the baseline. On those pairs use \(\tfrac12\|F_0-F'_0\|^2\le\|F_0\|^2+\|F'_0\|^2\) and drop the other bad indicator in each term. For fixed \(H_0=x\), the integrated conditional squared score difference is at most \(2D_{\rm KL}(P_{X\mid x}\Vert P_X)\) by heat dissipation of relative entropy for the two evolving laws. Finally the X density given its complete complement is within \([e^{-12\beta n},e^{12\beta n}]\) of probability Haar by the at most \(6n\) incident faces. Mixtures preserve this bound. The likelihood ratio of the two laws therefore costs at most \(24\beta n\) in log. This proof does not square a marginal bad probability.

A different direct test concerns \(G(X;Y)\) itself. Include X as the initial skin, retain the chosen intermediate skins through Y, and now draw **two ordinary independent fields**, with no z and no heat conditioning. Define \(\theta_k\) by the same formula on this extended list. Then
\[
                        G(X;Y)\le E\prod_k\theta_k^2 .              \tag{10}
\]
To prove it, choose the fair label J of SEED7 and observe \(X_J\) and both ordered Y readings. Reveal in addition all the unordered pairs, including the X pair. Given the unordered pairs and the orientation at Y, revealing the selected member of the X pair does not bias the assignments, because the selection label is independent and fair. It fixes the label up to the orientation at X. Thus the new posterior mean of J has absolute value \(|\prod\theta_k|\). Squared prediction increases upon revealing information, yielding (10). For one strip this is exactly the orientation statistic of SEED8. For a general list it suffices to show
\[
                           E\prod_k\theta_k^2\le2\epsilon-\epsilon^2. \tag{11}
\]
This applies to the first optimal mean-affinity test without a heat-tail allowance. The annular entries are still full integrations. Adding more intermediate skins reveals more information and can **weaken** this upper bound. It can make individual entries less expensive to represent.

For example, under the two ordinary fields,
\(1-E\prod_k\theta_k^2\le\sum_k E(1-\theta_k^2)\).
For uniformly bounded strip widths at fixed positive coupling, each summand is at most twice the corresponding maximal flip mass by SEED8 (3)–(4). Its exponential upper bound applies uniformly here. The same disjoint patches fit along the positive face for each starting skin between i and j, since its side is at least s and the larger lifted boxes still fit the torus. The odds in SEED8 (1) depend only on the two skins, hence their retained TV equals the TV on these skins. Even \(O(s)\) such terms tend to zero in total. Thus a microscopic subdivision can force (10)'s upper statistic toward **one**, even in a regime where (1) proves small force cost. This is not an obstruction to (6) or to using wider annuli.

### 5. Verification on the ordinary strong-coupling field

We check the force pairing using a single split at \(H_0\). All estimates below hold at each z, or are explicitly averaged over z. No covariance bound for a one-link measure with a heat multiplier is assumed.

**Unobserved angular contraction.** For \(0<\beta<2/9\) let \(\alpha=9\beta/2\). Under the ordinary Wilson law, two skins L,R at separation l have maximal correlation at most \(\alpha^l\). To see this, give a function on either skin the seminorm obtained by summing the separate chord Lipschitz constants over its links. Compare the conditional expectation operator \(P f=E[f(L)\mid R]\) under a change of a single R pin. Use the minimum sum-of-chords coupling of SEED8 §3 on the free links. Each co-plaquette incidence has coefficient \(\beta/4\) by R136 (2). Each free row therefore has sum at most \(\alpha\), including columns to pins. Iterating the row comparison gives the expected distance at a link e of L bounded by the changed chord times the total path weight from e first hitting R at that pin. Summing those weights over changed pins gives at most \(\alpha^l\), since a first hit takes at least l steps and the coefficients divided by \(\alpha\) are substochastic. These weights are independent of the pin values and of the particular couplings realizing the estimate. Thus
\[
 {\rm Lip}_{\rm sum}(P f)\le\alpha^l {\rm Lip}_{\rm sum}(f),
\]
and the same bound holds in reverse. For a centered Lipschitz f on L, \((P^*P)^k f\) has sup norm at most \(2\alpha^{2kl}{\rm Lip}_{\rm sum}(f)\) by centering and the chord diameter. The spectral measure of f for the positive contraction \(P^*P\) therefore has no support above \(\alpha^{2l}\). Density proves the assertion in centered \(L^2\). The same norm bound applies component by component to vector functions.

**Observation cost at the inner end.** At fixed z the joint law of \(H_0,Y\) is the original law multiplied by the likelihood of z given \(H_0\) and normalized. This follows by the separating skin. Its weight has log oscillation at most
\[
                 \delta=72n\beta\alpha^{h-1}=16n\alpha^h .         \tag{12}
\]
Indeed reveal X link by link in the law conditional on \(H_0=x\), comparing with any \(H_0=x'\) at the same prefix. The log ratio of next-link densities has chord Lipschitz constant at most \(36\beta\alpha^{h-1}\) by SEED8 §3. Holding only the outer skin fixed suffices by separation. The chord diameter is two and the densities are normalized, so the absolute log ratio is at most \(72\beta\alpha^{h-1}\). Multiply the conditional ratios along the same observed X reading. Integrating against the same positive heat kernel preserves the resulting ratio bounds.

The squared prediction norm from Y onto \(H_0\) under the z law is now at most \(e^\delta\alpha^{2(D-h)}\) on centered functions. Indeed the conditional expectation given \(H_0\) is unchanged. For a given function compare the variance of that prediction using the largest normalized weight and the variance of the function using the smallest, by the minimum-over-constants formula in each law. Their quotient costs at most \(e^\delta\). Thus (4) at the inner end, or (6) on this single interval, gives
\[
               C\le c_K W_0\, e^\delta \alpha^{2(D-h)} .           \tag{13}
\]
The log weight is paid once across the entire outer region. The prediction concerns Y given \(H_0\), so the common observation does not distort that conditional kernel.

**Starting information.** At each common X prefix let a and b be the next-link densities for two independent \(H_0\) values from their true posterior given just that prefix. The KL chain rule and convexity in the reference density give an upper bound by the expected KL of a relative to b. By exchangeability this equals half the expected symmetric KL. The same pinned comparison used for (12) gives \(W_1(a,b)\le2\alpha^h\). Pair the log ratio with \(a-b\) to bound symmetric KL by \(72\beta\alpha^{2h-1}\). Therefore
\[
             W_0\le2 I(X;H_0)\le72 n\beta\alpha^{2h-1}
                                    =16n\alpha^{2h} .              \tag{14}
\]
Combining (12)–(14) proves (1). The same proof over the middle interval for Q adds a factor \(401/400\). For B we may integrate over all positive u by monotone convergence, obtaining (1) also for \(G(X;Y)\). This dispenses with any extrapolation of the SEED4 high-heat allowance below \(\beta=1\). At fixed \(\alpha<1\), \(h=\lfloor D/2\rfloor\), the right side tends to zero since \(D\ge s/2\). This checks a physical-aspect geometry at fixed strong coupling. It does not place the issued running family in that window. SEED8 (6) already provides a direct endpoint control in the same small-coupling window. The present check concerns the two-ended **force** criterion.

### 6. An all-coupling comparison and its limitation

At a neighboring pair of listed skins \(H_k,H_{k+1}\), let \(N_k\) count links of \(H_k\). For any positive \(\beta\) the log cross-ratio diameter of the annular kernel is at most \(24\beta N_k\). Changing all inner pins alters each of at most \(6N_k\) incident log weights by at most \(2\beta\). Integrate the hidden links and compare the two log ratios at two outer pins. All one-sided factors cancel, including the observation weight and any endpoint factor from further integration.

Consequently both conditional kernels in the ordinary posterior given z have TV diameter at most \(\tanh(6\beta N_k)\). In fact if two probability densities have ratio in \([a,b]\) with \(a\le1\le b\), their TV is at most \((b-1)(1-a)/(b-a)\) for \(b>a\), by convexity of the positive part. Maximizing at fixed \(b/a\) gives \(\tanh(\log(b/a)/4)\). The constant-ratio case gives zero. Oscillation contraction in both directions and the same spectral argument as in §5 give the maximal correlation bound. This yields the finite Wilson inequality
\[
          C\le 42r_X c_K\prod_{k<m}\tanh^2(6\beta N_k)
                             \qquad(\beta\ge1).                    \tag{15}
\]
It is generally vacuous at the target sizes because a whole-skin worst-case change is expensive. A proof of (7) can instead use (5) under the prescribed directional laws. Neither (15) nor the two-copy comparison authorizes multiplying means from separate layers.

## Not done / not checked

**GAP:** No estimate of the needed size has been proved at the issued couplings. In (6) the outer response is a specific function of the actual terminal likelihoods. Replacing it by a favorable trial vector would require a paid error. Equations (8)–(11) avoid that response at the cost of additional observations and full annular tensor entries. The seven other deterministic masks have shared pins and are outside these estimates.

For the intended invocation keep \(s=\lceil L/a_{\rm mesh}\rceil\) at one fixed physical L, with \(s=LM\) in SEED2's integer-length result. Use the actual coupling at the same cutoff and returned outer index for every term. Require joint success with the other costs, for example eventual cutoff success at frequently returned outer indices, and the matching, reconstruction, parity and divergence hypotheses of SEED2. The continuum gap remains open.

## Resume here

Look for conditional lower bounds on the two decrements (5) in the **ordinary** posterior using opposite sides of a common cut. They can be summed after averaging. In the matching formulation, use physical-width annuli and compare the signed projection before squaring with the cost of retaining the unordered pairs. A fine subdivision alone can destroy the signal.
