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

## 7. The leading constant for Wilson endpoints

This section and the next two sharpen (4) at regular endpoints. In particular, for the **actual construction in §6** at \(\log m\asymp t\) the transition for fixed relative precision is at
\[
                            \log S\sim 3V\log t .                 \tag{9}
\]
More precisely, for each fixed \(0<\delta<1\) and finite l,
\[
 \log S\le(3-\delta)V\log t
 \quad\Longrightarrow\quad
      \sup_a\Pr(|\log\widehat H-a|\le l)=o(1),                    \tag{10}
\]
and above \((3+\delta)V\log t\) the ratio divided by H tends to one in probability by (8). No assertion is made on the finer transition window. The same conclusion holds for S independent pairs from the exact open law with equal weights, as proved below. We use the elementary maximum identity with Gumbel noise suggested in the independent PI review.

For the conditional lower bound on the necessary population assume that the four endpoint arrays of each incoming positive-weight record have total magnetic price at most \(\kappa V\), i.e. the sum of \(1-\operatorname{Re}U_f\) on their spatial plaquettes is at most that value. Here \(\kappa>0\) is sufficiently small depending only on \(\delta\). This is an event on the pre-rotation data in §2. We keep the symmetry assumption. Condition on these data before adding the auxiliary independent common rotations. The estimates in §§7–8 are uniform over the weights and the regular arrays.

For one record denote by F the crossed score \(L_1/t\) on the product of \(2V\) independent temporal unit quaternions, at fixed rotations. It satisfies \(F\le6V\). For any prescribed small \(\eta>0\) we can choose \(\kappa>0\) so
\[
                       \Pr(F\ge (6-\eta)V)\ge e^{-C_\eta V}.      \tag{11}
\]
To see this, split the spatial axes into intervals of lengths between B and \(2B\), for a sufficiently large fixed B. Ignore links crossing the resulting boxes, at cost \(O(V/B)\) in the deficit. In each box tree-fix the four spatial arrays separately. Each internal chord is bounded in squared distance from the identity by \(C_B\) times the total plaquette price in that box for that array. This follows by filling the tree loop by coordinate swaps inside the box as in PC (2). Summing over internal links costs at most \(C'_B\kappa V\). The changes of frame can be absorbed into the two sets of temporal Haar variables for the crossed orientation. Requiring all these variables in a sufficiently small fixed ball about one costs \(e^{-C_\eta V}\) and adds at most \(\eta V/3\) to the bound on the deficit by the squared triangle inequality. Choose B, then \(\kappa\), then the ball, so the total is at most \(\eta V\).

We next prove a bound on mass in a short interval relative to the upper tail. Use the product round metric on the unit spheres. For fixed small \(\gamma>0\) set \(r=t^{-1/2+\gamma}\) and let
\[
                          E=\{|\nabla F|^2\le \xi V r^2\}
\]
for small fixed \(\xi>0\). On E, all but at most \(\xi V\) sites, counting both cylinders, have tangent derivative of norm at most r. Expose the temporal variables in successive first-coordinate levels. Test the equations at all centers x with \(1\le x_1\le2m-2\) in both cylinders, now using **both** spatial parities. When testing one level, the variable at \(x+e_1\) is new. The other neighbors and the center itself have been exposed. Conditional on those data, the tangent derivative is a fixed vector plus the orthogonal projection of a fresh uniform unit vector onto a fixed three-plane. The projection has density \(C(1-|v|^2)^{-1/2}\) on the unit ball. In particular the probability of the required test is at most \(C r^{5/2}\). This follows by bounding the near-boundary surface cap area by \(Cr^2\) and integrating the inverse square root over a radial interval of length \(2r\). Away from the boundary use bounded density.

On \(F\ge(6-\eta)V\), at most \(2\eta V\) of the forward edges used in this test have real plaquette part below \(1/2\). At every other test the fresh unit vector has inner product at least \(1/2\) with the center, so the density on the relevant part of the projected ball is bounded. The joint probability of the small derivative and that alignment at a specified site costs at most \(C r^3\). New variables for the different centers on a given level are distinct. Thus for a specified set of required tests the product upper bound holds by conditioning in order. Sum over the possible exceptional sets, of which there are at most \(e^{CV}\). We obtain
\[
  \Pr(E)\le e^{-c V\log t},\qquad
  \Pr(E,\ F\ge(6-\eta)V)
    \le e^{CV}(C r^3)^{(2-2/m-\xi-2\eta)V}
    \le e^{-(3-\delta/2)V\log t}.                                \tag{12}
\]
For the last inequality take \(\gamma,\xi,\eta\) small enough depending on \(\delta\) before m and t grow. This argument never conditions on a gradient or energy event at a later level.

The round Laplacian gives \(\Delta F=-6F\), since each term is linear in each of two distinct variables on \(S^3\). For an interval I of bounded length l' in the scaled variable \(tF\), and a threshold z, use a nondecreasing piecewise linear function with derivative one on \(I\cap[z,\infty)\) and zero elsewhere, starting at zero. Integration by parts on the product of spheres gives
\[
 t E[|\nabla F|^2 1_{\{tF\in I,\ tF\ge z\}}]
                   \le 36V l'\Pr(tF\ge z).
\]
One can use smooth approximations. F is nonconstant with a continuous law by conditioning on one center with an almost surely nonzero bracket. Off E, divide by \(t\xi V r^2\). On E for \(z\le t(6-\eta)V\) use (11) and the first bound of (12). Above that threshold use the second. We conclude that uniformly in I and z,
\[
   \Pr(tF\in I,\ tF\ge z)
       \le o(1)\Pr(tF\ge z)+ e^{-(3-\delta/2)V\log t}.            \tag{13}
\]
All single-record marginal laws of F here are independent of the common rotations by Haar absorption.

## 8. Controlling a coincident maximizing particle

Add independent Gumbels with distribution function \(\exp(-e^{-x})\) to the log summands in each orientation, independently between orientations. Conditional on all original summands, each maximum has the law of the corresponding log sum plus an independent standard Gumbel. This follows by multiplying the distribution functions. Thus the concentration in (10) is bounded by a fixed multiple of the concentration for the difference of the two maxima with interval radius \(l+2\), by requiring both extra noises in the representation to lie in \([-1,1]\).

Now fix the added individual Gumbels. Write the resulting log summands as \(X_j=a_j+tF_j\) in the numerator and \(Y_j=b_j+tF_{0j}\) in the denominator, with arbitrary fixed offsets. Here \(F_{0j}=L_{0j}/t\). Ties have probability zero. Given the common rotations, the pairs are independent between particles. For a possible numerator winner j condition on all other pairs. When the denominator winner differs from j, its score is the maximum of the other denominator scores. Hence \(X_j\) must lie in a fixed interval and exceed the largest of the other numerator scores. By (13), summed over j, this case has probability
\[
                    o(1)+ S e^{-(3-\delta/2)V\log t}=o(1).
\]
Indeed the sum of the probabilities of winning in the numerator is one. For a single positive weight the distinct-winner case is empty.

For the same-winner case it would be wrong to regard the two scores as independent. Fix \(0<\epsilon<1\), and choose x such that \(\Pr(\max X_j\le x)=\epsilon\). The conditional distribution of this maximum does not depend on the rotations, because each marginal does not. Write \(p_j=\Pr(X_j\ge x)\). Independence at fixed rotations gives
\[
                             \sum_j p_j\le\log(1/\epsilon).
\]
Below x the probability is already at most \(\epsilon\). We prove uniformly for each j
\[
          \Pr(X_j\ge x,\ X_j-Y_j\in I)\le o(1) p_j               \tag{14}
\]
for any interval I of the required fixed length. We can now average over the common rotations for this **one** record, ignoring whether other records lost.

Absorb the crossed rotations into \(U_x^1=T_x^1 g_x^2\) and \(U_x^2=T_x^2 g_x^1\). These arrays are product Haar independent of the rotations, and determine the entire crossed score. In the original score the effective temporal variables are \(U_x^1 G_x,\ U_x^2 G_x^{-1}\) with independent Haar \(G_x=(g_x^2)^{-1}g_x^1\). Given U, the original contribution on one bond e is a real bilinear form \(G_x^\top M_e G_y\) on the two real four-vectors, since inversion is real linear on unit quaternions. Use the following identity from the independent PI check. For \(P_e^r=(U_x^r)^{-1}A_e^r U_y^r\),
\[
      M_e p=P_e^1 p(B_e^1)^{-1}+B_e^2 p(P_e^2)^{-1}.
\]
The second term is obtained by inverting a unit quaternion in the scalar part and cycling the product. Test this real linear operator at \(p=1\) against the unit vector \(B_e^2(B_e^1)^{-1}\). This gives exactly the sum of the two crossed scalars on e. In particular if \(F_j\ge(6-\eta)V\), at least one \(M_e\) has operator norm bounded below by an absolute constant. More generally let \(\rho=t^{-1/2}\). The probability that **every** \(\|M_e\|<\rho\) is at most \((C\rho)^{c V}\). Indeed the tested values on a matching of at least \(cV\) bonds are independent sums of two scalar parts of Haar quaternions, with uniformly bounded densities under the U variables. When \(x-a_j\le t(6-\eta)V\), this exception is \(o(p_j)\) by (11). Otherwise it is impossible above x by the operator bound.

Choose one surviving bond deterministically from U. Conditional on all G outside its endpoints, the part of \(F_{0j}\) involving these endpoints is
\[
                     G_x^\top M_e G_y+u\cdot G_x+v\cdot G_y
\]
up to a constant. There is no parallel bond on the given spatial torus. For a unit left singular vector of the largest singular value, the scalar projection of \(M_e G_y+u\) has density bounded by \(C/\rho\). Its norm is below \(s=\sqrt{\rho/t}\) with probability at most \(Cs/\rho\). Otherwise integration over \(G_x\) bounds the interval probability by \(C_l/(ts)\). Both terms tend to zero. This proves (14), including arbitrary offsets. Summing and then sending \(\epsilon\) to zero proves (10) on the regular population event.

## 9. The open population and a different common estimator

Use the open integral \(Z_o\) of the two cylinders, with all final electric factors absent. Write \(Z_i\) for the two closed integrals in this section, \(Z_0=Z_m^2,\ Z_1=Z_{2m}\), and put \(k=2(V-1)\). From the same tree insertion as §6, at the matched scale,
\[
              Z_i\le J(t)^k Z_o\le e^{CV}Z_i.                    \tag{15}
\]
For the left inequality retain only closing tree weights. For the right one apply PE (6)–(10) to the two missing nontree layers. Equivalently use (8)'s deletion argument with a single hit at the final group.

Under the normalized open law, the probability that the endpoint price exceeds \(\kappa V\) is at most
\[
         e^{-t\kappa V/2} J(t)^{-6V} 2^{C V}\le e^{-c_\kappa t V}
\]
eventually. Indeed insert the exponential test on those spatial faces and compare to the separate rings with all closing factors deleted and tested magnetic faces at half price by PE (5). Use \(Z_o\ge Z_0\). The tested magnetic prices are gauge invariant. Thus S iid open draws are all regular with probability tending to one in (10). Here and below the endpoint threshold is fixed after \(\delta\). For iid open samples the second moment of each closing weight divided by its squared mean is at most \(Z_o/Z_i\) since the weight including the omitted constant lies in \([0,1]\). This and (15) give the corresponding sufficiency above the threshold.

For the sampler in §6, stop before the extra resampling and last group. Its open normalizer estimate has relative second moment at most
\[
                           [1+ e^{CV}/S]^{m V}.                  \tag{16}
\]
To check this for any nonempty I in the open scan, delete the nonclosing faces whose spans meet I. Multiply the resulting integral by \(J(t)^k\) to insert the two wrap tree families, as in §6. The ratio to the original closed \(Z_0\) costs at most \(e^{CV|I|}\). The denominator for the desired ratio of open integrals is \(J(t)^k Z_o\ge Z_0\). Thus the tree fee cancels and (16) follows from PE (3)–(4). On \(S\ge \exp(V\log t/2)\), (16) implies that the open estimate exceeds \(Z_o/2\) with probability tending to one. On that event the expected number of irregular resampled parents, multiplied by the event indicator before taking expectation, is at most \(2S e^{-c_\kappa tV}\). This follows by unnormalized empirical unbiasedness for the irregularity indicator and conditional expectation of the resampling count. It vanishes in (10). For smaller populations apply (4) directly. This completes the proof of (9)–(10) in the stated sampler. Neither (16) nor the regularity condition requires independent resampled parents unconditionally.

There is a useful change to the terminal proposal. Keep the spatial trees fixed through the join. For each copy sample a Haar temporal root and sample the relative temporal links along the spatial tree with independent density \(e^{-t c}/J(t)\) relative to Haar. Propagate them from the root to specify the entire layer. Use these **same tree coordinates** in the two orientations. This is a common proposal because all spatial tree edges on both ends are identity. If frames are restored, the raw temporal links corresponding to a sampled tree coordinate generally differ between the two orientations. The conditional construction integrates the tree weights, giving the same factor \(J(t)^k\) in both integrals, which cancels in the ratio. It lies outside the raw estimator class of (10).

Use the same open scan. After the final parent selection and this tree draw, weight each orientation only by the remaining nontree closing factors. Its full average including the open empirical normalizer and the factor \(J(t)^k\) is unbiased. For the second moment treat the root and all relative variables as one independent final proposal group. For each nonempty I the second copy in PE (4) may drop **all** remaining closing weights and the spanning nonclosing weights. The tree law remains normalized. The deleted integral in the second copy times \(J(t)^k\) is precisely the restored integral in §6, so its ratio to \(Z_i\) is at most \(e^{CV|I|}\). Thus for either estimate
\[
             E\widehat Z_i^2/Z_i^2\le[1+ e^{CV}/S]^{mV+1}.        \tag{17}
\]
This gives a common-population estimator of H with log particle count \(O(V)\) at fixed accuracy and confidence, using only positive weights. It retains a single resampling history and a single final proposal per particle. It uses probability Haar and the indicated one-link tilted draws, which can also be obtained by rejection from Haar at expected cost \(J(t)^{-1}\) per edge. The second-moment upper is conditional on the face comparison of PE. This procedure removes an extra factor of order \(\log t\) from the exponent for the raw scheme. It still has prohibitive cost on a physical spatial lattice. It gives no numerical value of H or continuum gap bound.
