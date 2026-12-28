# YM-SEED71l. Fixed memory with exact Wilson windows still pays volume

## Result

Fix an integer \(h\ge1\). At the actual outer history, a candidate reference can use the **exact** Wilson joint law on every consecutive \(h+1\) visible layers after evenization. Its order-h Markov extension minimizes relative entropy among all such memory-h trials. Nevertheless the evenized law’s conditional information in the past beyond h, summed over the steps, is at least \(c_h s^3\) for all sufficiently large \(\beta,s\).

More precisely use \(\mathbb P\) of SEED71j, the actual history and the conditionally evenized visible law. Suppose \(\mathbb Q\) has the same history, is equivalent at the finite regulator and has conditional density factoring into positive functions on windows of at most \(h+1\) consecutive levels. Then for some \(d_h>0\) there are events E such that
\[
                \mathbb P(E^c)=o(1),\qquad
                \mathbb Q(E)\le e^{-d_h s^3}.                      \tag{1}
\]
Here \(s,\beta\to\infty\) with h fixed. This includes arbitrary interactions within each window. With the connector posterior m of SEED71i, a signed second moment against the fitted trial of growth strictly below \(e^{d_hs^3}\) in exponential rate would still suffice for \(E_{\rm W}|m|\to0\). The argument does not bound that moment.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71i–k and their fixed-patch Wilson inputs. The PI suggested the resolvent integral and stressed keeping the full pin history through any orientation choice. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71i-odd-kernel SEED71j-product-reference SEED71k-seams
do
    git show 5413463f0:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A normalized Wilson reference

Retain the one-bit mask, the \(4s,8s,8s,8s\) torus and the sufficient shell of SEED71d. Keep \(\mathcal H_0=\sigma(O,B)\) with O all links off the hidden F and visible longitudinal V, and \(B=(P,W,[K])\) the actual boundary chart. At fixed history use the probabilities \(\bar\kappa_r,\pi_*\) of SEED71j (3). For a set I of consecutive levels put
\[
 C_I(v_I)=\int\prod_{r\in I}p_r(f,v_r)\,d\pi_*(f),\qquad
 p_r=\frac{\cosh(\beta\sum_{e\in L_r}v_e\cdot X_e(f))}{z_r(f)},
 \qquad C_\varnothing=1.
\]
Here the \(X_e\) are the inward three-link companions of SEED71i §1. The normalizer \(z_r\) integrates the cosh numerator against \(\bar\kappa_r\). This shifts no fitted parameters. The same f supplies the staples on all levels in I, with the Wilson interactions and chart restrictions in the deleted orbit integral. On the high time plane consecutive crossing faces share the intermediate outgoing normal link. The dependence on that link is integrated jointly. The law \(\pi_*\) includes the product of all \(z_r\), including unobserved layers. The density \(C_I\) is exactly the marginal relative to \(\prod_{r\in I}\bar\kappa_r\) by integrating the omitted p factors to one. Its computation can still require a global integral.

Let \(I_r=[\max(0,r-h),r-1]\) on the ordered list \(0,\ldots,s-1\), empty at zero. The candidate \(\mathbb Q_h\) has the following conditional density relative to \(\prod\bar\kappa_r\).
\[
 w^{(h)}(v)=\prod_{r=0}^{s-1}
                  \frac{C_{I_r\cup\{r\}}(v_{I_r},v_r)}
                       {C_{I_r}(v_{I_r})}.                         \tag{2}
\]
Each quotient integrates to one at its history. Its logarithm gives an explicit interaction across at most \(h+1\) layers. At \(h=1\), for example, the additional density beyond the product of the actual single-layer marginals is the product over neighboring pairs of \(C_{\{r,r+1\}}/(C_{\{r\}}C_{\{r+1\}})\). Starting with the correct marginals, the update and then deletion of the oldest level maintain every window law by induction. The matched windows are those of the evenized law. Their raw representative signs can have a different distribution in the original law.

The chain rule gives
\[
 D(\mathbb P\Vert\mathbb Q_h)=
  \sum_r I_{\mathbb P}\big(V_r;V_{[0,r-h-1]}\mid
                                          \mathcal H_0,V_{I_r}\big), \tag{3}
\]
with empty earlier segments contributing zero. Here V denotes the layer variables in the indicated law. Any other order-h transition adds the sum of the conditional divergences of the true window transitions from the alternative transitions, averaged under \(\mathbb P\). All densities in (2) are positive at finite cutoff. In particular (1) and binary data processing give the claimed lower bound on (3), with any fixed \(0<c_h<d_h\) eventually. This statement is about forecasts of whole layers.

### 2. Free just two boundary sites in the planar model

Use the high time plane \(n=t_{\rm time}-2s=0\). The three tangential directions are spatial. In the infinite model all positive links based at \(n<0\) are free. At \(n=0\) free only the two j links based at tangential positions \(0\) and \(a e_j\), with \(a=h+1\). All other local links are fixed. The unit face tests \(t_1,t_2\) are the outward j-normal squares at those links, each traversed first along j.

The compact decomposition SEED71j (5) holds for this free set. In the proof there, the two outer squares read the two free boundary entries, and every other curl row at \(n\ge0\) uses a linear combination of those entries on the free coordinates. Subtract those rows, with their coefficients, from the row being tested. Orthogonality to the compact b with \((d^*b)_{\rm free}=0\) therefore still forces the part at \(n\ge0\) to come from a boundary field supported on the two sites. The remaining closed field vanishes there. The tangential Fourier cutoff construction approximates it by curls of compact potentials based entirely at negative levels. The pinned graph on the boundary and beyond is connected through \(n=1\), so every compact pinned flow can again use based cycles in the pinned graph.

The projected covariance of the two tests is the **inverse of the restricted precision**. To see this, keep the boundary potential \(u\) supported at the two sites, extend by zero elsewhere, and minimize the inward energy. SEED71j §2 gives the squared curl cost
\[
 \int D(k)|\widehat u(k)|^2\,dk,\quad
 D=1+\frac{L}{1-\alpha}
   =1+\frac L2\left(1+\sqrt{1+4/\lambda}\right),
 \quad
 \lambda=\sum_{i=1}^3(2-2\cos k_i),\quad
 L=\lambda-(2-2\cos k_j),\quad
 \alpha+\alpha^{-1}=2+\lambda,\quad 0<\alpha<1 .                    \tag{4}
\]
Integrals on Fourier tori use normalized measure. The value at zero is immaterial. For the upper approximation to the infimum preserve the two prescribed boundary entries exactly. Use the minimizing extension of SEED71j on \(\lambda\ge u_0>0\), and zero inward fields on the omitted frequencies with the boundary unchanged. The extra integrated cost on \(\lambda<u_0\) tends to zero because this last trial costs at most \((2+L)|\widehat u|^2\) there. Truncate the resulting square-summable interior fields in position and then remove the frequency cutoff. Thus no forbidden boundary variation enters (4).

Put \(D_b=\int D(k)\cos(b k_j)\,dk\). By duality on the two allowed boundary values the covariance matrix is
\[
        \begin{pmatrix}v&w\\w&v\end{pmatrix}
            = \begin{pmatrix}D_0&D_a\\D_a&D_0\end{pmatrix}^{-1},
                      \qquad w<0 .                                \tag{5}
\]
Indeed \(D\ge1\) and \(D_a>0\) for every integer \(a\ge1\). For \(x>0\),
\[
 \sqrt{1+4/x}-1=\frac1\pi\int_0^4
                       \frac{\sqrt{(4-t)/t}}{x+t}\,dt .
\]
This follows by \(t=4\sin^2 u\), then tangent substitution. At fixed \(L>0\) each resolvent \((L+t+2-2\cos k_j)^{-1}\) has strictly positive coefficient at distance a. Expand in powers of \(2\cos k_j/(L+t+2)\), whose a-th power has a positive a-th coefficient and all powers have nonnegative coefficients. Integrating with the positive weight proves the sign. Absolute integrability follows from the finite zeroth coefficient of the positive integrand times L. Restricting the covariance of the all-free boundary directly would miss the additional conditioning.

### 3. Choose the entire array, then fix the common history

For the two-site projection the three limiting characteristic values at \((1,0),(0,1),(1,1)\) have product defect
\[
                       \Delta_h=e^{-v-w}-e^{-v}>0 .
\]
Choose \(\eta<\Delta_h/500\) in the two compact decompositions, exactly as in SEED71j §4. Fix a radius large enough for both supports, all cycles and their paths, the two observation paths, incident faces and the separation a. Take the two readings
\[
 X_i=\tfrac12\sqrt\beta\, e\cdot
                 \operatorname{Im}(G_i U_{t_i}^2G_i^{-1})
                       \quad (i=1,2)
\]
in one fixed color e, framed through \(n=1\) from the same root by paths in O. They are even under negating their visible links.

Pack a deterministic array of translated pairs with centers in the middle half of all three spatial coordinates on this plane. Use fixed spacing greater than twice the patch diameter and greater than \(2a\). Along j retain only the levels of the pairs. Any two distinct retained levels differ by at least \(h+1\), and a level contains many sites. Leave just the two test links per pair unpinned among **all** visible links. Every patch now has exactly the two-site free set locally. There are \(N\ge b_h s^3\) pairs with fixed \(b_h>0\) for all large s. The j depth cutoff, spatial spacing and all supports are fixed before taking the regulator limit.

Call the common enlarged history \(\mathcal J_0\). It contains \(\mathcal H_0\) and the entire visible assignments on the pinned links, including their signs, in the law being tested. Conditional on this history under \(\mathbb Q\), the unpinned links are independent **between retained levels**, since no density factor involves two such levels. We take the window densities relative to product Haar, or equivalently to \(\prod\bar\kappa_r\) which itself factors by levels. At fixed history all remaining variables on a single level may still interact. Recording each preceding reading individually, one link at a time or in pairs, preserves this product between levels if each reading uses only that link and the common pins. The equivalence assumption gives equivalent laws on every resulting prefix by pushforward. For (2) this follows directly from its strictly positive conditional densities and those of \(\mathbb P\), including after pinning the indicated sublist. No smoothing of a Markov kernel is used.

### 4. Orient the pinned links without changing the observations being conditioned on

For the proof under \(\mathbb P\) generate the original Wilson field and independent fair signs \(\xi_r\), exposing the visible variables as \(\bar V_r=\xi_r V_r\). The data in \(\mathcal J_0\) use these exposed variables. In particular the auxiliary signs themselves are **not** in \(\mathcal J_0\). To reconstruct the local pinned cycles in the original frame choose a disjoint reserve of sites on the same plane. For each level r take tangential sites with both other spatial coordinates in \([0,\lfloor s/8\rfloor]\). The corresponding \(m_s\ge c s^2\) outward faces each use a pinned visible link and three links in O. The reserve misses every test patch, and its faces are distinct.

At each level take \(\hat\xi_r\) to be the sign of the average exposed real trace (unit quaternion real part) on the reserve, with a deterministic tie convention. In the original field the average has the opposite sign from the desired positive orientation only if \(\sum c_f\ge m_s\), including a tie. By SEED71i (7) or the same softening on these outward squares,
\[
   \Pr(\exists r:\hat\xi_r\ne\xi_r)
                \le s\,2^{3m_s/2}e^{-\beta m_s/2}.                 \tag{6}
\]
Use \(\hat\xi_r\bar V_r\) on the pinned visible links when forming the cycle proxies \(B_b\) of SEED71j §4. These proxies are functions of the full common pinned history. The pins themselves are retained without alteration. The raw cycle expressions are bounded by \(C_b\sqrt\beta\), so the change from the original cycle proxies has \(L^2\) norm at most \(2C_b\sqrt\beta\) times the square root of (6), which vanishes. This also works for all fixed finite moment orders. No correctness of the orientation under \(\mathbb Q\) is required.

For each test use \(Y_i=X_i-B_{b_i}\) with these history-based proxies. Under either measure this is a reading of just one freed visible link given \(\mathcal J_0\). The enlarged history after k pairs is \(\mathcal J_k\), with both individual readings retained at each step. In the original Wilson integral with the independent signs held fixed, every current variation fixes \(\mathcal J_{k-1}\). Indeed the link coefficients have support among the two current holes and interior free links in the current patch. They miss O, all pinned visible links, the reserve, the chart and the observation paths and varied links of earlier patches. The vertex frames used for the earlier readings lie in their own patches or in the fixed data. Thus the forecast test is unchanged under each varied link. No derivative of the orientation selection or of the conditional law of a pinned sign enters the Haar identity.

### 5. Apply the Wilson forecasts at these pins

For clarity, with a frequency vector t in the three-element test set, write \(Y_t=t\cdot(Y_1,Y_2)\). Use the compact free variation \(a_t\), face error \(g_t\) and projected variance \(v_t\) from the linear combination in SEED71j (9), now with (5) above. On the augmented space the \(X_i\) exactly equal their original-field versions because of the square. The error from (6) adds \(o(1)\) in \(L^2\) to the score comparison and zero to its first derivative. Thus
\[
 \left|E_{\mathbb P}[e^{\mathrm iY_t}\mid\mathcal J_{k-1}]
                        -e^{-v_t/2}\right|
 \le 4\eta+ E_{\rm aug}[|F_e(g_t)|+D_t\mid\mathcal J_{k-1}],
        \qquad \|g_t\|_{\ell^2}\le2\eta,\quad \|D_t\|_2=o(1).      \tag{7}
\]
Here \(F_e(g_t)\) is the framed scaled curvature on the **original** field and \(D_t\) is the nonnegative sum of score, proxy and derivative errors. The left side is pulled back to the augmented space. To verify (7), differentiate the conditional characteristic function at frequency u times t, \(0\le u\le1\). Insert \(Y_t=Z_{a_t}+F_e(g_t)+o_{L^2}(1)\), using original Wilson scores. At fixed auxiliary signs integrate the score against the exponential times a bounded test of \(\mathcal J_{k-1}\). The derivative of the test vanishes as just checked, and \(\partial_{a_t}Y_t=v_t+e_t+o_{L^2}(1)\) with deterministic \(|e_t|\le4\eta\). Solving the resulting first-order comparison gives (7). This step averages over the original signs with the same observed history as in the alternative.

The ordinary squares \(F_e(g_t)^2\) retain SEED71j (8) on the augmented space. In particular the mean is at most \(4\eta^2+o(1)\), and two translates decorrelate at unbounded separation. The additional independent signs never enter those squares. The fixed-spacing array meets the counting hypothesis of the block argument there. Apply SEED71j (12) to the increasing \(\mathcal J_k\) on this space, then use conditional Jensen. The average predicted absolute residual is at most \(2\eta+o_{\Pr}(1)\). For \(D_t\) the uniform ordinary first moment suffices. Hence with probability tending to one at least half the pairs have all three errors in (7) below \(\Delta_h/6\). This event depends only on the observed history and the individual forecasts.

On each such predictable step the true conditional pair law has total variation at least \(\Delta_h/12\) from every product. This applies to the reference at the same prefix by §3. With \(\gamma_h=(\Delta_h/12)^2/2\), each such step therefore costs affinity at most \(1-\gamma_h\). The projected likelihood process of SEED71j §6 can start at \(\mathcal J_0\) with the **actual** ratio
\[
                         \ell_0=\frac{d\mathbb Q|_{\mathcal J_0}}
                                            {d\mathbb P|_{\mathcal J_0}} .
\]
The additional pins generally have different laws. Nevertheless \(E_{\mathbb P}\sqrt{\ell_0}\le1\), which is enough. For the extended likelihood \(\ell_k\) and good count \(G_k\), the process \(\sqrt{\ell_k}(1-\gamma_h)^{-G_k}\) is a nonnegative supermartingale under \(\mathbb P\). Taking \(E=\{\ell_N\le(1-\gamma_h)^{N/2}\}\) proves (1) with \(d_h=-b_h\log(1-\gamma_h)/2\). This also explains why the pin marginal need not be matched or estimated by a separate product.

### 6. What the signed comparison needs

With \(S(f)\) the connector sign use \(q_r=\sinh H_r/z_r\), the same \(z_r\) and \(\pi_*\) as in (2). Define at the original outer history
\[
 \begin{split}
  \mathcal T_h(\mathcal H_0)&=
       \iint S(f)S(f')\,L_h(f,f')\,d\pi_*(f)d\pi_*(f'),\\
  L_h(f,f')&=\int\prod_r
         \left[q_r(f,v_r)q_r(f',v_r)
                \frac{C_{I_r}(v_{I_r})}
                     {C_{I_r\cup\{r\}}(v_{I_r},v_r)}\right]
                                                    \prod_r d\bar\kappa_r .
 \end{split}                                                       \tag{8}
\]
By SEED71j (3) this is the conditional squared density integral of \(m\,d\mathbb P\) against \(\mathbb Q_h\). The two hidden draws are shared across every step. There is no reset of either draw in (8). The visible integral can be accumulated by keeping the last h coordinates of the list of layers, multiplying the bracket at the new step and integrating out the oldest coordinate when it leaves the window. The reciprocal transition uses the true consecutive Wilson marginal ratio. Its normalization is essential even when all windows match exactly.

For \(0<d'<d_h\), the result of the comparison is
\[
 E_{\rm W}|m|
 \le \mathbb P(E^c)
      +\Pr\{\mathcal T_h(\mathcal H_0)>e^{d's^3}\}
      +e^{-(d_h-d')s^3/2}.                                        \tag{9}
\]
Split the histories at this threshold, use \(|m|\le1\), then apply Cauchy–Schwarz to the signed density on E at the retained histories. Replacing q by p and deleting the sign factors gives the unsigned squared density integral. Its outer mean is at least \((1-o(1))e^{d_hs^3}\) by (1). Even in outer probability the unsigned version exceeds \(e^{d's^3}\) with probability tending to one. Indeed the same splitting with m replaced by 1 gives (9) with left side 1 and the unsigned exceptional probability. These statements leave open the actual signed cancellation.

## Not done / not checked

**GAP:** An upper estimate on the middle probability of (9) is missing. The positive rate here measures memory in the visible layers. It does not give sign reconstruction, sign decay or a gap. All estimates take fixed h first. No uniform rate in a growing history length has been proved. On the same \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) family take the cutoff first at each issued index and then the original outer returns.

## Resume here

An interaction with a propagated hidden state can have infinite memory in the visible layers even when its action is local. Test such a reference with the same outer history and its full signed squared density. A visible Markov order that grows with the regulator also requires a new quantitative comparison, since (5) decays with the spacing of the two free sites.
