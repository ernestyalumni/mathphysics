# YM-SEED71qvzxpi. Failure in probability of a direct common-Haar closing ratio

## Result

Consider two raw m-cylinders at Wilson coupling \(t\to\infty\) on the same spatial cube of side \(2m\), \(V=(2m)^3\), with the two possible time closures of PA. A population contains S pairs of open cylinders with nonnegative weights, of which at least one is positive. Finish each particle with a fresh layer of independent probability Haar temporal links on each cylinder, independent also between particles. Use the **same** two layers for both estimates. Multiply the common weights by the individual Wilson closing factors and take the ratio of the two sums, joined over separate.

Assume that the weighted population law is invariant under site gauges at the initial slice of each cylinder, applied simultaneously to all particles but with independent gauge groups for copies 1 and 2. Section 1 gives implementations and restrictions. There are constants \(c,C>0\) such that for \(1\le S\le e^{cV}\) the raw ratio \(\widehat H\) satisfies, for \(l\ge0\),
\[
   \sup_{a\in\mathbb R}
   \Pr\{|\log\widehat H-a|\le l\}
       \le C(1+l)\,\frac{\sqrt{\log(2S)}}{t\sqrt V}+C e^{-cV}.   \tag{1}
\]
In particular for every fixed \(0<\epsilon<1\) the probability of relative error at most \(\epsilon\) tends to zero for this estimator of \(H=Z_{2m}/Z_m^2\). The bound holds even if its incoming weights solve all the earlier integration problems. Sections 5–6 give the stronger lower bound and a matching upper bound in order. For fixed relative accuracy the required log population in this class is of order \(V\log t\) at the matched scale.

This is a probability statement for an **unclipped ratio**. In particular it does not follow merely from the centered second moment in PH. Without an extra symmetry it does not determine on which side of a one-sided threshold the ratio falls. It concerns a simultaneous final integration by fresh Haar draws. A sequentially conditioned final layer, a separate field transport on each arm, and a ratio computed by integrating the layer are different procedures.

**Conjectured** paper proof. The lower bound uses the Wilson seam geometry of R15 and PA only. The constructive upper bound uses PE and its normalized face comparison. No pressure estimate or assumption about the true mass gap is needed. The estimate on the concentration function is proved below.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 67e4810f9 "$N" | grep -E 'R15-|SEED71qvzx(pa|pe|ph)-'
~~~

## 1. Scope of the symmetry

For one particle write \(A_e^r\) for the spatial link on the last slice in cylinder r and \(B_e^r\) for that on the initial slice. Denote by \(T_x^r\) the temporal link to be drawn at the join. With \(\sigma_0\) the identity and \(\sigma_1\) the transposition, the final scores, omitting a common constant, are
\[
      L_i=t\sum_{r=1,2}\sum_{e:x\to y}
            \operatorname{Re}(A_e^r T_y^r
                    (B_e^{\sigma_i(r)})^{-1}(T_x^r)^{-1}).
\]
The sum uses each undirected spatial bond once. For reversed orientation invert the spatial links and reverse endpoints. The scalar quaternion part is unchanged. With particle weights \(w_j\) the estimate is
\(\widehat H=\sum_j w_j e^{L_{1j}}/\sum_j w_j e^{L_{0j}}\).

The required symmetry is invariance of the joint law of the weights and endpoint arrays on replacing \(B_e^r\) by \(g_x^r B_e^r(g_y^r)^{-1}\), leaving A and the weights fixed. This holds for the original open Wilson law by transforming also the interior temporal links at the initial slice. It holds for a raw Haar particle scan that resamples by **completed** gauge-invariant plaquette factors before the last temporal links are drawn. To verify it, apply the same predefined site frames to every proposed link of every particle, on its left and right. Independent Haar proposals have unchanged joint law, and parent selection weights are unchanged even if entire prefixes have been duplicated. Shared ancestry causes no problem. One may also impose the symmetry by adding common independent initial site gauges before drawing the final links. Doing so preserves each individual conditional Haar integral by translation of the corresponding temporal links. It need not preserve the law of the ratio for a population originally lacking that symmetry.

In particular the argument below cannot be applied automatically to a tree-fixed terminal layer without restoring the frames. At perfectly identical initial arrays the two common-link scores coincide. An aligned representation needs its own check.

## 2. Conditioning that leaves one noisy numerator

Introduce independent Haar \(g_x^r\) shared across particles as in §1. By the hypothesis, the new experiment has the same law. Condition initially on the input arrays and weights before these rotations. Select a deterministic set of at least \(c_0 V\) vertices with disjoint radius-one stars, for example by greedy removal of balls of graph radius two. Orient the incident bonds outward from these vertices. Use only the temporal links of cylinder 1 at the selected centers as free variables. Expose all gauges and all other temporal links.

For a selected center x the contributions to the two scores have the form \(t\,T_x^1\cdot b_i\) in real quaternion coordinates, with
\[
   b_i=\left[\sum_{y\sim x} A_{xy}^{1} T_y^1
            g_y^{\sigma_i(1)}(B_{xy}^{\sigma_i(1)})^{-1}\right]
                      (g_x^{\sigma_i(1)})^{-1}.
\]
No free temporal link appears in another selected star. The bracket for i equal to 1 is a sum of six independent Haar unit vectors for a fixed particle, conditional on the original arrays. Thus \(E|b_1|^2=6\) and \(|b_1|\le6\), giving probability at least \(1/7\) of length at least one. Its direction when nonzero is uniform independent of \(b_0\) and its own length, by the fresh \(g_x^2\). For \(b_0\ne0\) put \(u=b_0/|b_0|\), otherwise choose a fixed unit vector. There is a uniform positive probability that \(|b_1-(b_1\cdot u)u|\ge1/2\).

Now reveal \(\tau=T_x^1\cdot u\) for every free link. A Haar vector on \(S^3\) has \(\Pr(|\tau|\le 1/2)\ge c>0\), and conditional on this coordinate the remaining direction is uniform on \(S^2\). The favorable events just described are independent across disjoint stars for each fixed particle. The gauges may be shared across particles. A union bound after the single-particle Hoeffding estimate gives a failure probability at most \(S e^{-c_1 V}\) for the assertion that **every** particle has at least \(c_2 V\) stars meeting both tests. Reduce c in (1) to absorb S. This good event is completely determined by the exposed variables.

The denominator is already fixed. Expose also the remaining directions at unfavorable stars. On the good event each numerator log summand, excluding zero weights, is
\[
              a_j + t \sum_{k=1}^{n_j} d_{jk} U_{jk},
       \qquad c_2 V\le n_j\le V,\qquad 1/4\le d_{jk}\le6,          \tag{2}
\]
with fixed real offsets and mutually independent uniforms on \([-1,1]\). Indeed a projection of a uniform point on \(S^2\) is uniform on this interval. Importantly the original denominator and the crossed numerator used exactly the same temporal links.

## 3. A density estimate up to a small remainder

Write \(Y=\sum_{k=1}^n d_k U_k\) as in (2), without the t multiplier, with \(c_2 V\le n\le V\). Denote its density by h and its upper tail by Q. Uniformly for \(1\le S\le e^{c V}\),
\[
            h(y)\le C\frac{\sqrt{\log(2S)}}{\sqrt V}
                                  (Q(y)+1/S).                     \tag{3}
\]
We supply the needed local estimate. Tilt the independent summands by \(e^{\lambda Y}\) with \(0\le\lambda\le1\). Write \(\Lambda=\log E e^{\lambda Y}\). The variance of each tilted summand lies between positive constants and the summands remain bounded, by the compact ranges of d and \(\lambda\). Hence \(cV\le\Lambda''\le CV\), with constants allowed to depend on the fixed fraction \(c_2\). The density of \((Y-\Lambda')/\sqrt{\Lambda''}\) is bounded above uniformly and bounded below on \([0,1]\) for all sufficiently large V, uniformly in the coefficients and tilt.

To see this, a centered single-summand characteristic function has log expansion \(-\sigma_k^2 u^2/2+O(|u|^3)\) uniformly near zero. Its modulus there is at most \(e^{-c u^2}\). On each compact frequency annulus away from zero the modulus is at most some \(\rho<1\) by continuity and the strictly positive density on an interval. For large frequencies it is at most \(C/|u|\) by integrating the exponential density on that interval. After scaling by \(\sqrt{\Lambda''}\), the product therefore converges to \(e^{-u^2/2}\) in \(L^1(du)\) uniformly. On bounded scaled frequencies use the expansion, up to a small multiple of \(\sqrt{\Lambda''}\) use the Gaussian envelope, then integrate the compact annulus bound with its \(O(\sqrt V)\) length and the large-frequency power bound starting beyond twice its constant. Fourier inversion proves the two density bounds.

For \(y\le0\) use symmetry and the untilted density bound. Put \(y_*=C_3\sqrt{V\log(2S)}\). For \(0\le y\le y_*\) solve \(\Lambda'(\lambda)=y\), possible with \(\lambda\le C y/V\le1\) by first fixing \(C_3\) and then taking c sufficiently small. The tilted density at y is at most \(C/\sqrt V\) and on \([y,y+c_4\sqrt V]\) is at least \(c_5/\sqrt V\). Undo the tilt. Integrate up to distance \(\min(c_4\sqrt V,1/\lambda)\) for a lower bound on Q, taking \(1/0=\infty\). The ratio of the density at y to that tail is at most \(C(V^{-1/2}+\lambda)\). For \(y>y_*\) use the tilt at \(y_*\). There \(\lambda y_*-\Lambda(\lambda)\ge c_6 y_*^2/V\) by the variance bounds. The density after undoing this tilt is at most \(C e^{-c_6 y_*^2/V}/\sqrt V\le C/(S\sqrt V)\) for \(C_3\) sufficiently large. This proves (3).

## 4. Passing to a sum of exponentials

Conditional on §2 let \(X_j\) be the log summands (2), and let \(f_j,Q_j,F_j\) be their densities, upper tails and distribution functions. The offsets are arbitrary. Equation (3) gives
\[
        f_j(x)\le \Delta(Q_j(x)+1/S),\qquad
        \Delta=C\sqrt{\log(2S)}/(t\sqrt V).
\]
For large t, \(\Delta\le1/2\). Integration of the log derivative of \(Q_j+1/S\) in the decreasing direction gives
\[
    E[e^{X_j-x}1_{\{X_j\le x\}}]
       =\int_0^\infty e^{-u} f_j(x-u)\,du
       \le 2\Delta (Q_j(x)+1/S).
\]
If \(x-1\le\log\sum_j e^{X_j}\le x\), all summands have \(X_j\le x\), and \(\sum_j e^{X_j-x}\ge e^{-1}\). By independence the conditional probability of this event is at most
\[
       2e\Delta\sum_j (Q_j(x)+1/S)\prod_{k\ne j}F_k(x)
                           \le4e\Delta .
\]
The tail part is the probability of exactly one exceedance, and the remaining sum is at most one. This avoids paying a logarithmic factor for the difference between the largest summand and the total. Cover the target log interval by at most \(2l+2\) unit intervals after the known denominator shift. Adding back the exceptional probability proves (1).

## 5. Larger populations by a volume bound

Use natural logarithms and put
\[
       n_*=(1-1/m)V.
\]
Under the same assumptions there is a second estimate
\[
 \sup_a\Pr\{|\log\widehat H-a|\le l\}
 \le C(1+l)\frac{ S^{1/(n_*-1)}}{t}.                              \tag{4}
\]
Thus the probability of any fixed relative accuracy below one tends to zero whenever
\(\log S\le(1-\delta)V\log t\), with any fixed \(\delta>0\), as \(m,t\to\infty\).
This argument does not take a union bound over good-star events.

In both cylinders keep the temporal variables on the even spatial sublattice, excluding first coordinates 0 and \(2m-1\). The total number kept per particle is \(n_*\). All their neighbors are odd. As in §2 condition on the rotations and the other temporal links, then on the projection of each kept variable onto its own original direction. This again fixes the entire denominator. The crossed terms have form (2) with \(n_j=n_*\) and
\[
       d_{jk}=\sqrt{1-\tau_{jk}^2}\ |b_{1,jk}|\sin\theta_{jk},
\]
where \(\theta\) is the angle from the original direction u to the crossed vector. The two cylinders exchange roles for the second set of kept variables. All coefficients are positive almost surely. Instead of a fixed lower bound we use
\[
                  E\prod_{k=1}^{n_*} d_{jk}^{-1}\le C^{n_*}         \tag{5}
\]
for each j, uniformly given the incoming population before rotations.

First integrate the projection variables, which are independent with density proportional to \(\sqrt{1-\tau^2}\). Next integrate the center rotations. At any one even site each of the two sine factors individually is the sine of the angle between independent uniform directions in four dimensions, conditional on the odd neighbors and the pre-rotation data. The original and crossed brackets use separate center rotations. Zero brackets occur with probability zero as seen below. The inverse sine has finite second moment since the angle density is proportional to \(\sin^2\theta\). Cauchy bounds the product of the two inverses even though they share the same rotations. Center rotations at distinct sites are independent.

Finally fix all odd rotations. In each cylinder expose the odd temporal links in increasing order of their first coordinate. For a kept center x, all its neighbors except \(x+e_1\) have first coordinate at most \(x_1\), with no wrap in that axis. The new neighbors at the next level are distinct. Each crossed bracket is an earlier sum plus a fresh unit Haar vector multiplied on both sides by fixed unit quaternions. Uniformly in \(v\in\mathbb R^4\), \(E|v+U|^{-1}\le C\) for a unit Haar vector U, by the \(O(s^3)\) upper bound on the measure in a ball of radius \(s\le1\). This also proves the zero-bracket assertion for both orientations. Conditioning on consecutive levels bounds the product of inverse bracket lengths by \(C^{n_*}\). This proves (5). Dependence of these factors between particles has not been used.

For a sum Y of n independent uniforms on \([-d_i,d_i]\) put \(D=\sum d_i\). At slack \(s=D-y>0\) there are two elementary estimates for its density and upper tail,
\[
               s h(y)\le n Q(y),\qquad
       h(y)\le \frac{s^{n-1}}{(n-1)!\prod_i 2d_i}.                 \tag{6}
\]
For the first, contract the region \(Y\ge y\) towards the upper corner of the box by a factor \(1-\epsilon\). Its image is in \(Y\ge y+\epsilon s\) and its volume is multiplied by \((1-\epsilon)^n\). Differentiate the inequality at zero. For the second, write the sum as D minus independent uniform deficits. Dropping their upper cutoffs in the convolution gives the stated simplex bound. The density is zero above D.

Set \(n=n_*\) and \(s_*=c_* n S^{-1/(n-1)}\). Above this slack use the first bound, below it use the second. Including offsets and the factor t, conditionally on the exposed variables one has
\[
  f_j(x)\le\Delta Q_j(x)+R_j,\quad
  \Delta=\frac{n}{t s_*},\qquad
  R_j=\frac{s_*^{n-1}}{t(n-1)!\prod_k 2d_{jk}} .
\]
By (5) and \((n-1)!\ge((n-1)/e)^{n-1}\), one fixed sufficiently small \(c_*>0\) gives \(\sum_j E R_j\le C/t\). Use §4 with \(R_j/\Delta\) in place of \(1/S\), so the probability of a unit interval is at most \(2e(\Delta+\sum R_j)\) conditionally when \(\Delta\le1/2\). Otherwise enlarge the constant in the trivial bound. Averaging proves (4).

## 6. A matching order of growth for an explicit implementation

For fixed relative accuracy and failure probability at the matched scale \(\log m\asymp t\), a member of this same raw closing class succeeds with
\[
                          \log S\le 3V\log t+O(V).                \tag{7}
\]
Thus the logarithmic particle cost has order \(V\log t\). The lower constant in (4) and the upper constant here need not coincide. This cost concerns the procedure specified above. PE already gives a smaller logarithmic cost \(O(V)\) for separate estimates with a different integration order.

In the open part use PE §§1–3 for the two cylinders in parallel, pairing the vertex groups of the two copies. Use the same hierarchical spatial tree everywhere. Omit all outgoing temporal links of the last level. Collect each nonclosing face at completion. After the last such group resample S parents independently proportional to the current weights as usual. Restore independent initial site frames before the fresh closing draws. This can be done by applying independent Haar site rotations to the first spatial links and corresponding ends of the initial temporal links. It leaves the open weights unchanged. The population now has the symmetry of §1. No gauge fixing is performed on the last temporal layer. Append that layer for both copies in **one** final group, using the same draws to compute both estimates. For either fixed closure, conditional on the rotations, they can be absorbed into the free Haar wrap links of that group. For each choice separately the estimator therefore has exactly the law with all spatial trees fixed. This argument makes no independence claim between the two estimates.

For each orientation the product of the earlier empirical normalizers times the final average of closing factors is unbiased by PE (3). Their ratio is exactly the estimator above, with equal weights on the resampled parents. Let \(n'=mV+1\). For either partition estimate PE (3)–(4) give
\[
     E\widehat Z^2/Z^2\le [1+(D'-1)/S]^{n'},\quad
     D'=J(t)^{-2(V-1)}\exp(C[V+m^2\log^4(2+t)]) ,                 \tag{8}
\]
where \(J(t)=\int e^{-t(1-\operatorname{Re}U)}dU\).

Indeed for each nonempty set I of coincident groups delete from the second copy every closing face as well as the nonclosing faces whose group span meets I. In the resulting integral restore exactly the two families of closing tree faces at original coupling. Each such plaquette now has just the two incident temporal variables in its price. These final temporal variables appear in no retained nonclosing factors. Integrating from the leaves gives exactly \(J(t)^{2(V-1)}\) for the restored families, independent of which endpoints were joined. The original deleted integral is the restored one times \(J(t)^{-2(V-1)}\).

The remaining deletions are all closing nontree faces and the indicated nonclosing faces. PE (6)–(10) apply to this list. For clarity, all deleted magnetic or tree faces number \(O(m^2|I|)\) by the paired lexicographic order. Deleted nontree electric faces lie in at most \(C|I|\) time levels, including the two last steps. A closing nontree face uses spatial witnesses on its actual two endpoint slices and tree witnesses on that same step. At each scale the spatial path and witness multiplicity counts of PE are unchanged, because the chosen orientation gives ordinary periodic rings and the same spatial tree on every level. As in PE take \(B=\lceil\log(2+t)\rceil\). There are \(O(|I|(V/B+m^2 B^3))\) exceptions, including the faces with missing witnesses. All nonexceptional weights can be restored with coefficients \(\delta_s t\) against half-priced retained witnesses. This costs at most \(\exp(C|I|[V+m^2\log^4(2+t)])\) relative to the original ordinary partition integral, conditional on the same R552ch comparison as PE. This proves (8) by charging the tree factor once per hit as an upper bound and taking the binomial mean. The empty set has cost one.

With \(S\ge 32 n'D'/\epsilon^2\), each estimate misses relative error \(\epsilon\in(0,1/4)\) with probability at most \(1/16\), by the argument in PE §4. On simultaneous success the ratio divided by H lies in \([(1-\epsilon)/(1+\epsilon),(1+\epsilon)/(1-\epsilon)]\). Increase the constant for a smaller fixed failure probability. Since \(\log J(t)^{-1}=(3/2)\log t+O(1)\), this proves (7). No sampling or finite-precision calculation is asserted.
