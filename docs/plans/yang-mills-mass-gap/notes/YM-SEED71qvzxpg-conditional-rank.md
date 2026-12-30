# YM-SEED71qvzxpg. Rank needed to predict the missing Wilson join

## Result

Consider a single ordinary periodic Wilson ring of time h equal to m or \(2m\), \(V=(2m)^3\), \(\log m\asymp t\to\infty\), as in PE. Choose two spatial slices at lag b. Let U and W be the full respective spatial arrays or their gauge-invariant spatial coordinates in a common tree convention that retains the curvature tests of PC. The separate choices of frame can be deterministic functions of their own slice. Let Z be data from the field outside the four-dimensional test boxes surrounding this short interval, for example the whole spatial slice halfway along the long complementary arc. It may be empty. Use P for the true joint law on \((Z,U,W)\).

Fix \(0<\delta\le1/5\) and take \(1\le b\le t^\alpha\) with \(\alpha(1+\delta)<1/20\). The original range \(b\le t^{1/40}\) of PC suffices without §5 below. For positive constants depending on these fixed exponents let \(J\ge cV/b^{3+3\delta}\) be the location count of PC. We obtain
\[
          \operatorname{Aff}(P,P_Z P_{U|Z}P_{W|Z})
                           \le C e^{-cJ}=:a_* .                   \tag{1}
\]
More generally, for a normalized candidate Q allowing an arbitrary marginal on Z and arbitrary factors depending on Z, the following bounds hold in the stated density spaces.
\[
\begin{array}{ll}
 \operatorname{Aff}(P,Q)\le D^{1/6} a_*^{1/3}
      &\text{if the conditional square-root amplitude has rank at most D},\\
 \operatorname{Aff}(P,Q)\le D^{1/6} a_*^{1/3}
      &\text{if each conditional law is a mixture of at most D products},\\
 \operatorname{Aff}(P,Q)\le D^{1/6} a_*^{1/3}
      &\text{if the conditional density has ordinary rank at most D}.
\end{array}                                                       \tag{2}
\]
The rank is across U and W at fixed Z. The last estimate extends to the normalized absolute value of any signed density of conditional rank D. This is a restriction on approximating the actual joint law across the missing short interval, including by tensor contractions. There is no lower bound here on the size of a method to estimate **only** its integral or a ratio of integrals.

**Conjectured** paper deductions. Uses PC including the normalized face input OS (1) for the one-ring law. PE and PF supply the particle comparison. The PI contributed the cubic Schatten comparison in §2, the information test in §3 and the boundary-tree improvement in §5. The product comparison in R13 concerned the opposite direction of using small information as a sufficient thermal test.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only e3defff9f "$N" | grep -E 'R13-boundary|SEED71qvzx(o[s]|p[c-f])-'
~~~

## 1. Replacing the distant law by conditional copies

Use the J disjoint spatial locations with time boxes around the **short** interval, as in PC. Conditional on Z draw two independent full fields from the true ring conditional distribution. Retain the first slice of copy one and the second slice of copy two. This gives exactly the second law of (1). Each copy separately has the original unconditioned ring marginal.

Under P, the near test in PC §4 gives an exponentially small probability of reporting far at a quarter or more of the locations. For the two-copy experiment each copy has fewer than \(J/16\) bad locations except with probability \(C e^{-cJ}\) by the same unconditional face bound. Condition on the exteriors of the boxes in both copies. Z is a function of each exterior, so the two interior families now have their usual conditional Wilson laws and are independent of each other. Indeed one can first draw the two exteriors independently given Z and then fill each from its original conditional law. Within each family the disjoint boxes are also independent.

On a jointly good location the two readings now come from independent conditional fields. The tent variation and radial density estimate in PC §§3–4 apply at either interior time, including b. Thus the conditional probability of an incorrect location decision is at most \(1/64\). At most \(J/8\) bad locations can be present outside the above exception. Hoeffding on the other locations gives probability \(Ce^{-cJ}\) of fewer than half the locations reporting far. Splitting affinity at the majority event and using Cauchy proves (1), with adjusted constants. This also gives the conditional mutual information lower bound \(I_P(U;W\mid Z)\ge -2\log a_*\) by Jensen. It does not use a uniform decay claim at atypical values of Z.

## 2. Square-root amplitudes and positive mixtures

For definiteness use a common marginal reference on Z dominating both laws, and the ordinary product Haar variables on the slices or the corresponding product of the two separate reference measures after the stated slice maps. All conditional kernels below have densities against that product, at almost every relevant z. Singular contributions off the common Z support do not increase affinity. For an ordinary slice pair the Wilson law has a strictly positive density.

Fix z. Write p for the conditional probability density and \(p_U,p_W\) for its marginals. Let \(B=\sqrt p\) be an integral operator with Hilbert–Schmidt norm one. It has a largest singular value s and a corresponding pair of nonnegative unit singular vectors u and v. One may maximize its bilinear form after taking absolute values, by kernel positivity. With
\(a(z)=\operatorname{Aff}(p,p_U p_W)\), Cauchy on each row and column gives
\[
       \sqrt{p_U}\ge s u,\qquad \sqrt{p_W}\ge s v,\qquad
       a(z)\ge s^2\langle u,Bv\rangle=s^3.                        \tag{3}
\]
The operator norm is also the maximal affinity with any product probability density. A stronger statement controls the whole cubic sum of singular values. Let \(C=(B^*B)^{1/2}\). Its squared column norms are \(p_W\) almost everywhere because their integrals on every measurable subset agree with those of B by \(C^2=B^*B\), taking the trace against the corresponding coordinate projection. Hence \(|(BC)(u,w)|\le\sqrt{p_U(u)p_W(w)}\) by row-column Cauchy. In particular
\[
            \sum_j s_j(B)^3=\langle B,BC\rangle_{\rm HS}
                                    \le a(z).
\]
For a unit amplitude of rank at most D, its overlap with B is at most the second norm of the first D singular values, hence at most \(D^{1/6} a(z)^{1/3}\). This proves the conditional version of the first bound. Integrating costs at most
\[
      D^{1/6}\int a(z)^{1/3}\sqrt{dP_Z\,dQ_Z}
        \le D^{1/6}\,(E_{P_Z}a(z)^{2/3})^{1/2}
        \le D^{1/6}\,a_*^{1/3}.
\]
No selection of singular vectors as a function of z is needed. Mixtures are covered directly by ordinary rank below.

## 3. Ordinary tensor rank with signed coefficients

Let L be an integrable, possibly signed or complex, kernel of ordinary rank at most D on the pair. Normalize it to have integral of its absolute value one. Write \(q=|L|\) with marginals \(q_U,q_W\). The kernel
\[
               L/\sqrt{q_U q_W}
\]
with value zero off these supports has operator norm at most one. Indeed bound the bilinear form in absolute value by the expectation under q of the two functions divided by their respective square-root marginal densities, and use Cauchy. Its rank is at most D by row and column scaling. To justify this last step with unbounded scaling, first confine the two coordinates to where their marginal densities are bounded above and below away from zero. On these sets a finite sum of separated terms gives a rank-D form by further truncating all individual factors to bounded coordinate domains where the whole list of factors is bounded. The same contraction bound holds on restrictions. Exhaust the support and take weak operator limits, using vanishing of all minors of size \(D+1\). Equivalently use the uniform bound on the squared Hilbert–Schmidt integrals on the restricted sets and monotone convergence. It follows that
\[
             \int q^2/(q_U q_W)\le D.
\]
Hölder with exponents \(3,6,6,6,6\) applied to
\[
  \sqrt{p q}=(\sqrt{p p_U p_W})^{1/3}
    \left(\frac{q^2}{q_U q_W}\right)^{1/6}
       q^{1/6}\left(\frac{p q_U}{p_U}\right)^{1/6}
               \left(\frac{p q_W}{p_W}\right)^{1/6}
\]
gives \(\int\sqrt{p q}\le a(z)^{1/3}D^{1/6}\). The last three bases have integral at most one and the factors are defined by zero on irrelevant zero denominators. Apply §2's integration over Z. This argument never replaces the rank of L by the rank of \(|L|\). It includes the mixture case since a sum of D products has ordinary rank at most D. The dimension exponent in these abstract comparisons is attained when p and q are both uniform on D diagonal pairs and \(a=D^{-1/2}\).

In particular for a signed trial joint density R of conditional rank at most D with **any** overall normalization, let \(v=\int |R|\). By the overlap bound and \(\min(p,|R|)\le\sqrt{p|R|}\) on the joint space,
\[
                \|P-R\|_1\ge1+v-2\sqrt v D^{1/6}a_*^{1/3}
                             \ge1-D^{1/3}a_*^{2/3}.             \tag{4}
\]
Here \(\|\cdot\|_1\) is integral absolute error. The case \(v=0\) is immediate. At a tensor cut with all shared indices of combined dimension D and otherwise disjoint variables, summing those indices gives such an ordinary rank decomposition. For example even with arbitrary learned dependence on an exterior Z, approximating the conditional joint law at fixed b in integrated error bounded below one by a positive margin requires \(\log D\ge cV\) up to additive constants. If Z itself reads the boxes, (1) need not apply.

A rank-free comparison uses the conditional mutual information of Q itself. Set \(R=Q_Z Q_{U|Z}Q_{W|Z}\), so that \(\operatorname{Aff}(P,R)\le a=a_*^{1/3}\) by (2). For \(E=\{dP\ge dR\}\) we have \(P(E^c)+R(E)\le a\). Thus \(b_0=\int\min(dP,dQ)\) satisfies \(b_0\le a+Q(E)\). The two-outcome entropy bound gives
\[
           b_0\le a+\frac{I_Q(U;W\mid Z)+\log 2}{\log(1/a)}
                  \qquad(0<a<1).
\]
Indeed \(D(Q\|R)\ge Q(E)\log(1/R(E))-\log 2\). Any proposal with overlap bounded below must itself carry order J conditional mutual information. This imposes no upper bound on the cost of generating such a proposal.

## 4. Why improving only the particle proposals cannot repair the late substitution

Allow positive incremental proposals \(M_i\) for each new group given the current prefix, absolutely continuous with positive densities \(m_i\) relative to the group Haar law. They may use lookahead calculations but are fixed functions of the prefix, independent of the particle cloud. Allow a positive twist \(v_i\) on the i-prefix with \(v_0=v_n=1\). In the multinomial scheme of PE replace the incremental weight by
\[
                G_i=w_i v_i/(m_i v_{i-1}) .
\]
Use finite positive normalizers throughout. The unnormalized targets now have densities \((\prod_{j\le i}w_j)v_i\) against prefix Haar. The last target is unchanged. The same two-child recursion PE (3) holds with \(M_i,G_i\).

For a **single** coincidence at i the normalized second-moment term is exactly
\[
           A_{\{i\}}=\int (dP_{\rm full}/dQ_{\{i\}})^2\,dQ_{\{i\}}.
                                                                    \tag{5}
\]
Here \(P_{\rm full}\) is the whole target, and \(Q_{\{i\}}\) first draws the twisted normalized prefix at \(i-1\), then uses \(M_i\), then draws the entire remaining suffix conditional on that prefix through i from the true law. To verify this, integrate the second lane before the coincidence to its prefix normalizer. Its weight at i is \(G_i\) of the first lane, followed by the integral of the remaining incremental weights for a continuation from that first prefix. This integral is the full remaining Wilson integral divided by \(v_i\). The product of these three quantities divided by the overall normalizer is precisely \(dP_{\rm full}/dQ_{\{i\}}\). The first lane has law \(P_{\rm full}\) after normalization. This proves (5), with an infinite moment allowed.

Take any fixed permutation of whole time levels, with an arbitrary group order within each level, in the common slice tree gauge of PE. Let i be the first group of the last level. The other \(h-1\) slices form an open cylinder from U to W, the spatial arrays adjacent to the missing slice. The true lag across the missing slice is two. In the untwisted prefix, one set of dangling temporal tree bonds integrates to a constant, as in PF §3. Choose Z to be a separating middle spatial slice of this open cylinder. Given Z the two sides, with all their interior and temporal variables assigned by their respective steps, are conditionally independent in that prefix. The comparison (1) holds for the true law because the middle slice is outside the boxes.

Suppose the twisted prefix, marginalized on \((Z,U,W)\), has ordinary conditional rank at most D across U and W. For example it suffices that \(v_{i-1}\) be a sum of D products of a function of the first side and a function of the second, each allowed arbitrary Z dependence and with integrable factors. Marginalization preserves this structure. The untwisted case has \(D=1\), **regardless of all the proposals**. By (2), data processing and Hölder,
\[
        A_{\{i\}}\ge
        \operatorname{Aff}(P_{\rm full},Q_{\{i\}})^{-2}
                        \ge D^{-1/3}a_*^{-2/3}.                   \tag{6}
\]
For the first inequality interpolate the first moment of the density ratio under \(Q_{\{i\}}\) between moments of orders \(1/2\) and 2. The same result holds if it is the conditional square-root density that has rank at most D. In the exact second-moment expansion the single term (6) has coefficient \(S^{-1}(1-1/S)^{n-1}\), at least \(1/(eS)\) when \(S\ge n\ge2\). Thus at \(\log D=o(V)\), bounded relative second moment still requires \(\log S\ge c V\) in this range.

This locates the loss in the **prefix used for resampling** before the last time level. Even an excellent proposal for filling that level cannot repair this term by itself. One must change the prefix weighting, ordering, or sampling construction to escape that conclusion. The all-S proof in PF uses Haar proposals for its small-S part. It should not be applied blindly to arbitrary proposals, which at \(S=1\) could include the exact successive conditionals of the final law.

## 5. Larger admissible boxes for PC

Here is a refinement of PC §§1–3 that permits \(R\le C t^{1/20-\rho}\) for fixed \(\rho>0\) and fixed C. Quantities denoted by \(E,E_0,K,X\) have the meanings there. Only the gauge bound, the cutoff and the Taylor estimates change.

Root the pinned boundary at the all-negative corner. At each boundary vertex other than the root choose the lowest indexed coordinate that can be decreased by a unit step while keeping the vertex on the boundary and inside the cube. Until a coordinate first reaches its negative extreme, only a unique positive-extreme coordinate can be blocked. Once a negative extreme exists, every coordinate not already at its negative extreme is available. Hence each root path has at most four monotone axis runs. Extend the interior tree downward in time as before. A chord loop then has a bounded number of runs. Sort whole runs, each perpendicular interchange sweeping a coordinate rectangle in the box. The number of rectangles is bounded and each has \(O(R^2)\) faces, used once within that rectangle. Sorting may be done before canceling parallel inverse steps. Cauchy using bounded multiplicity improves PC (2) to
\[
              \max |X_e|\le C R\sqrt E,\qquad
              \max |X_e|\le C R\sqrt{E_0}
\]
in the respective models. It also applies to the boundary logarithms.

Use \(B=C'_K R^3\sqrt{\log(2R)}\) and \(L=C''_K R^4\log(2R)\) in a common region \(\max|X_e|\le B,\ E_0\le L\). Within the coordinate cutoff the second norm of the errors in the scaled face chords gives
\[
              |\sqrt{2E}-\sqrt{2E_0}|
                               \le C R^2 B^2/\sqrt t .
\]
Indeed the error per face is \(O(B^2/\sqrt t)\) before taking its norm, by the quaternion Taylor expansion. Consequently in the common region the energy error is \(O_K(R^{10}\log^{3/2}(2R)/\sqrt t)\), tending uniformly to zero. The Jacobian log costs \(O(R^4 B^2/t)\). A good completion and its unit coordinate perturbations are inside this region with the bounds of PC §1, using first the square-root estimate on the completion. Choose the cutoff constants sufficiently large depending on K. If the coordinate cutoff holds but \(E_0>L\), then \(E\ge L/4\) for large t. Outside the coordinate cutoff itself, the new gauge bounds force the corresponding energy to exceed \(c(C'_K)^2 R^4\log(2R)\). These bounds pay both tails by the same half-energy integral and lower normalization as in PC. Thus PC (3) holds with exponent 10 in place of 16. The vector error in PC §3 is now \(O_K(R^9\log(2R)/\sqrt t)\). With \(R=O(b^{1+\delta})\), all errors fit the stated range. No small-field bound on the full large torus is asserted.

## 6. An upper bound by a positive mixture at fixed lag

For fixed b the logarithmic rank order in (2) is exact up to constants for mixtures of products and for ordinary density rank in integrated absolute error. For the upper bound assume Z uses no part of U or the temporal links incident to U, as for the middle slice in §4. We show that the full joint law can be approximated in \(L^1\) to error \(e^{-A V}\) with at most \(e^{C_A V}\) nonnegative product terms for each fixed \(A>0\). This part works at any nonzero time separation of the slices. At fixed b, (4) supplies the matching lower order even for a fixed error strictly less than one. The factors in this existence argument need not have tractable normalizers.

First note two refinements of §3. If the conditional squared density ratio integral there is \(B_z=\int q_z^2/(q_{U|z}q_{W|z})\), the full affinity is at most
\[
                   a_*^{1/3}(E_{Q_Z} B_z)^{1/6}.
\]
Use the same five-factor Hölder inequality on including Z, with conditional marginals and the corresponding pin weights. More explicitly integrate \(a(z)^{1/3}B_z^{1/6}\sqrt{p_Z q_Z}\) by factoring out \((a p_Z)^{1/3}(B_z q_Z)^{1/6}\), leaving \(p_Z^{1/6} q_Z^{1/3}\). Also if \(q=|\Psi|^2\) for an amplitude of rank D, then \(B_z\le D\) at fixed z. An orthonormal basis of its row space gives \(q(u,w)\le q_U(u)\sum_{j\le D}|v_j(w)|^2\). Multiply by \(q/(q_U q_W)\) and integrate. These observations also apply after separate stochastic processing of the two variables at fixed z by conditional Jensen. The PI contributed these refinements.

Fix the hierarchical spatial tree of PE §3 **on the U slice only**. The change of variables also rotates its incident temporal links, leaving W and Z unchanged. The removed tree gauges are independent, as all weights are gauge invariant. Write X for the free spatial chords of this slice, R for all remaining variables except the removed frames. Each incident electric face at a chord e has weight
\[
                   e^{-t|X_e-g_j(R)|^2/2}
\]
for a unit quaternion \(g_j(R)\). There are two such indices j per chord, for the two time sides. Every other weight is a function of X alone or R alone. This includes the tree electric faces, which involve only R.

Given the full field generate independent four-dimensional Euclidean Gaussians \(Y_j\) with means \((X_e+g_j(R))/2\) and coordinate variance \(1/(4t)\). Put \(d=8(2V+1)\) for their total real dimension. Multiplying each incident electric weight by the corresponding conditional density gives a constant times
\[
                      e^{-t|X_e-Y_j|^2}\,e^{-t|Y_j-g_j(R)|^2}.
\]
The joint density at a fixed Y therefore factors across X and R. The question is the size of a region in Y that contains almost all its mass.

For a nonwrap chord e use \(\omega_e=s_e^{-18}\) with the ancestor box size in PE (6), and use \(\omega_e=1/t\) for the \(O(m^2)\) spatial wrap chords. The deterministic tree-path filling of PE (7), now on the single spatial slice, gives
\[
        \sum_e \omega_e t |X_e-1|^2
                     \le C t \sum_{\rm spatial\ at\ U} c(U_f)+C m^2.
\]
Indeed the path product is one on the tree. The same \(O(s^{12})\) price and the \(O(s^3)\) number of possible chords per witness at a dyadic scale sum against \(s^{-18}\). For wrap chords use the diameter bound two. Also
\(\sum_e \log(1/\omega_e)=O(V+m^2\log t)=O(V)\)
by PE (6) and the matched scale. Since \(|X_e-g_j|^2=2c(U_f)\), OS (1) on the distinct spatial and incident electric faces, together with the Gaussian squared norm tail, gives
\[
       \Pr(Y\notin\mathcal B)\le e^{-(A+2)V},\qquad
       \mathcal B=\{\,y:t\sum_j\omega_{e(j)}|y_j-1|^2\le C_A V\,\}.
\]
For example, apply the squared triangle bound to the three parts \(X_e-1,\ (g_j-X_e)/2,\ Y_j-(X_e+g_j)/2\) and use exponential Markov for each sum. The ellipsoid has Lebesgue volume at most \((C_A'/\sqrt t)^d\). Rescale each four-vector by \(\sqrt{t\omega_e}\) and use the bound \((C/\sqrt d)^d\) for unit ball volume, with \(d\asymp V\). The product of the inverse weight factors is at most \(e^{CV}\).

Let P now denote the law on X and R and k the Gaussian conditional density. Draw \(D_0\) independent uniform Lebesgue points on \(\mathcal B\) and form the unnormalized trial measure
\[
                d\widehat P=dP\,\frac{|\mathcal B|}{D_0}
                                  \sum_{i=1}^{D_0} k(Y^{(i)}|X,R).
\]
Each summand is a nonnegative product by the displayed factorization, including the factor \(dP\). Its integral need not be known. The expectation of the trial loses only the displayed tail. The expected \(L^1\) deviation from its mean is at most
\[
       \sqrt{\frac{|\mathcal B|\sup_{X,R,y} k(y|X,R)}{D_0}}
                        \le e^{C_A''V}/\sqrt{D_0}.
\]
Indeed at each fixed field the single-draw second moment is bounded by the volume times the density supremum, as \(\int k=1\), and the supremum is \((2t/\pi)^{d/2}\). Integrate the root variance against P. Thus a deterministic choice with the asserted error exists after increasing the exponent in \(D_0\) and normalizing, which at most doubles the unnormalized \(L^1\) error. Restore any independent tree frames on U, map R to W and Z, and marginalize. These operations preserve the product decomposition across the indicated cut and contract the error. This is a representation theorem. Neither its lower nor its upper bound determines the thermal purity.

The approximation is joint over Z, with no uniform error promise at rare pins. For example one may impose the exact marginal \(P_Z\) afterwards at the cost of at most another copy of the joint \(L^1\) error, extending by an arbitrary product at zero fitted mass. The exclusion of raw incident time links from Z avoids sharing the random U-tree frame between the two factors.

## 7. A distinction for raw temporal pins

The PI observed a sharp change in the rank scale if one departs from the exterior hypotheses. Take full raw spatial slices U and W at lag one. Pin the **entire** intervening temporal link layer Z. This special Z meets the test boxes in §1, so here we give a separate argument for affinity.

Take a spatial matching of \(j=V/2\) bonds, and let S sum the prices of the corresponding intervening electric faces. Given Z, the two layers admit joint site rotations \(g_U(x)\) and \(g_W(x)=Z_x^{-1}g_U(x)Z_x\). These keep the pinned temporal links fixed. Consequently on either layer alone the matching links have independent Haar law given Z. To see the assertion for almost every Z one can disintegrate the strictly positive density at fixed Z and make the indicated deterministic change of the remaining variables. Under \(R=P_Z P_{U|Z}P_{W|Z}\) the two matching arrays are also independent of each other given Z, so
\[
          E_R e^{-tS/2}=J(t/2)^j,\qquad
          E_P e^{tS/2}\le 2^{3j/2}.
\]
Weighted Cauchy yields \(\operatorname{Aff}(P,R)\le(Ct^{-3/4})^j\). Applying §§2–3 with this value in place of \(a_*\) shows that constant affinity requires \(\log D\ge c V\log t\). This applies even with arbitrary dependence of the product factors on the pin.

For the upper bound use the argument of §6 without fixing the spatial tree. Include every incident electric face in the Gaussian augmentation. The incident raw temporal links now belong to the R side of the factorization there, so keeping Z still allows conditionally separated products. The Gaussian mean has bounded length per four-vector. A Euclidean ball of radius \(C_A\sqrt V\) in dimension \(d=8N\) therefore loses mass at most \(e^{-(A+2)V}\), for a sufficiently large constant. Its volume is at most \(C_A^d\) and the conditional peak is \((2t/\pi)^{d/2}\). The same second-moment argument supplies positive mixtures of size \(\exp(O_A(V\log t))\). Thus at this raw pin the log rank required for integrated density approximation of fixed accuracy has order \(V\log t\), compared with order V for an exterior middle slice. This distinction concerns raw arrays. It cannot be inferred for separately gauge-invariant readings by the matching argument.
