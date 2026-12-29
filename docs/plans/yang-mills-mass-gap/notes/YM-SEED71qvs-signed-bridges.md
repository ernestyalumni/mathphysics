# YM-SEED71qvs. Signed transfer on the orbit space and a short radial bridge obstruction

## Result

For the one-bit Wilson law of SEED71qvc take integer radii \(s/4\le a<b\le s/2\). For each d let \(Q_d\) be the orbit of the true reading \(X_d\) under the site group fixing the pins of SEED71qvr §1. The chart B is retained. Write \(\sigma_d\) for a sign of the representative as in §1 and
\[
       m_d=E[S\mid X_d]=\sigma_d A_d(Q_d),\qquad u_d=E m_d^2 .
\]
Use the ordinary conditional distribution of the quotient layers, with no additional planes disclosed. There are measurable signs \(k_d(Q_d,Q_{d+1})\) and absolute positive c,C such that for large s and \(\beta\), with \(K_{ab}=\prod_{d=a}^{b-1}k_d\),
\[
 \begin{split}
 \left\| A_b-E[K_{ab} A_a\mid Q_b]\right\|_1&\le C e^{-cs},\\
 u_b&=E[A_a(Q_a)A_a(Q_a')K_{ab}K'_{ab}]+O(e^{-cs}).              \tag{1}
 \end{split}
\]
The two paths on the second line are independent given their common **last** quotient. The factors from the actual inward prediction remain present.

To remove the unknown starting weights for an upper bound, define
\[
           H_{ab}=E[K_{ab}\mid Q_a,Q_b].
\]
Then
\[
    E m_f^2\le u_b\le E[A_a^2 H_{ab}^2]+C e^{-cs}
                      \le E H_{ab}^2+C e^{-cs}.                     \tag{2}
\]
Here \(m_f\) is the terminal shell sign predictor. The unweighted \(E H_{ab}^2\) is the parity correlation of two independent bridges with **both** endpoints common.

The physical regime \(\beta\asymp\log s\) satisfies the size restrictions below. If
\[
          w=b-a\le c_0\beta^{1/7},\qquad s\ge C_0 w^3,
\]
then
\[
                     1-E H_{ab}^2\le C e^{-c s/w^3}.               \tag{3}
\]
The same obstruction applies to every coupling of bridges with the correct conditional marginals. Thus a proof by unweighted bridge cancellation needs longer scales or additional structure. This does not lower bound \(u_b\).

## Labels

**Conjectured** pending independent review. **Source-claims** for the actual radial law, transverse transport estimates, and contour and strip bounds. The PI supplied the normalized bridge coupling test and stressed retaining the starting weights. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71-actual-pins SEED71qub-ambient SEED71qvc-radial-response SEED71qvf-charged-obstruction SEED71qvh-band-saturation SEED71qvp-outward-square SEED71qvq-common-surface SEED71qvr-charged-trace
do
    git show 0dd16eee5:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The ordinary quotient chain

Use the compact site group \(\mathcal G\) of SEED71qvr §1, with central values \(s_-,s_+\) on the two pin components and character \(\chi=s_-s_+\). The action on \(X_d\) rotates the raw layer and fixes B. Its quotient is standard Borel, for instance by representing each compact orbit of raw readings as a compact subset with the Hausdorff metric and retaining B separately.

On the layer use the ordinary outer path of SEED71qvr §4 at radius d with fixed \(y=0,\ z=\lfloor s/2\rfloor\), going from the negative to the positive pin component. Take \(\sigma_d\) to be the sign of the first nonzero real coordinate of that quaternion in a fixed order. Under the group it transforms by \(\chi\). In fact \((Q_d,\sigma_d)\) is the quotient by the subgroup \(\ker\chi\), since two members of the same orbit with the same sign are related by a rotation with character one. By covariance of the original joint law, \(\sigma_d m_d\) therefore descends to the full quotient as \(A_d\). Conditional expectation versions can be averaged against the compact group to enforce the stated identities.

In the decreasing-radius direction the raw readings are Markov. Conditional on the outer layers through \(X_{d+1}\), the law of the inner readings depends just on \(X_{d+1}\). This is the same plaquette separation as SEED71qvc (3), including the fixed P pins and disintegrating the chart inside. In particular
\[
                  E[m_d\mid X_{d+1}]=m_{d+1}.
\]
The quotient processes by \(\mathcal G\) and by \(\ker\chi\) are Markov in this direction as well. Indeed for either group, a bounded function of the previous orbit has conditional expectation at the next raw layer invariant under that group by simultaneous invariance. It thus factors through the next orbit. Projecting this same identity to the exterior orbit history gives the Markov property there. The argument also works for skipped steps.

Write \(P_d(q',dq)\) for the probability kernel of \(Q_d\) given \(Q_{d+1}=q'\), and set
\[
           \rho_d(q,q')=E[\sigma_d\sigma_{d+1}
                                    \mid Q_d=q,Q_{d+1}=q'] .
\]
Joint center symmetry makes the simultaneous sign reversal fair at the two fixed quotients. Thus the backward transition in the smaller-group quotient given \((q',s')\) has the law
\[
             P_d(q',dq)\frac{1+t s'\rho_d(q,q')}{2},
                       \qquad \sigma_d=t=\pm1 .                     \tag{4}
\]

Consequently
\[
          A_{d+1}(q')=\int P_d(q',dq)\rho_d(q,q') A_d(q).
\]
On any finite path the conditional mean of \(\sigma_a\sigma_b\) given the quotient path is \(\prod_d\rho_d\), by summing (4) starting with the fair final sign. The kernels with \(\rho_d\) or with any measurable multiplier of absolute value at most one contract \(L^1\) and \(L^2\) between their respective true marginal spaces by Jensen. In particular there is no reweighting of the quotient path by the absolute values of the multipliers.

### 2. A comparison at two radii

For \(1\le w=b-a\le c_0\beta^{1/7}\), \(s\ge C_0 w^3\), we construct a sign \(D_{ab}(X_a,X_b)\) such that
\[
 \begin{split}
 D_{ab}(\gamma X_a,\gamma' X_b)
             &=\chi(\gamma)\chi(\gamma')D_{ab}(X_a,X_b),\\
                \Pr(D_{ab}=-1)&\le C e^{-cs/w^3}.                   \tag{5}
 \end{split}
\]
The actions are separate on the two observed layers. At \(w=1\) this is the grid in SEED71qvr §4 with a covariant tie rule on the outer side. We include the changes for increasing width since they determine the obstruction scale in (3).

Work at \(y=0\), with z in the middle half of the target extent. For each z use both polygonal paths of SEED71qvr, at \(d=a,b\),
\[
       (-d,0)\longrightarrow (-d,-d)\longrightarrow
                 (s-1+d,-d)\longrightarrow(s-1+d,0)
\]
in the j,time plane. Rungs are straight width-w paths from outer to inner. On each vertical portion the rungs are horizontal. On the middle portion they are vertical. At a turn the inner corner stays fixed while the outer path goes w farther and then w across. The two rungs there and that outer segment bound a square of side w.

Set \(R=K w,\ L=C_1 R^3\) with the constants in SEED71qvh (3), rounded upward. Increase the spacing constant if needed. Subdivide each straight portion of the **inner** path with intervals between L and \(2L\), taking the endpoints of the full path but skipping both corner vertices. Thus each interval spanning a turn uses at most \(4L\) units of straight length and one corner square in its comparison strip. Use a z mesh of spacing between L and \(2L\) as well. All these subdivisions fit by the size hypothesis after increasing \(C_0\). Both grid dimensions are comparable to \(s/L\).

The terminal rungs at time zero are read exactly in the pinned graph on their respective components. At each other grid vertex estimate the projective rung by SEED71qvh (3) on the two three-dimensional plane patches perpendicular to the rung. On a straight leg these use time, y, z and on the middle portion they use j, y, z. Both patches are contained in their own radial layers. The extreme coordinate fixes the anchor distance, the center has at least L room from the corners, and the three-dimensional estimator has support \(O(R)\). The larger boxes of size \(O(R^3)\) used to prove its joint estimates are free boxes only in that proof. They need no disclosure. The centers are separated by order L even across a skipped corner. Opposite legs stay a macroscopic distance apart. All boxes fit a common lift. For any small fixed \(p_0\), the chance of projective errors above \(1/8\) at every one of l prescribed vertices is at most \(p_0^l\), by applying SEED71qvh (3) on the largest common orientation sublist with tolerance probability \(p_0^4\). Adjust the constants first for that probability.

Use the edge comparisons, constrained fit and lexicographic disagreement rule in SEED71qvr §4. At zero dot product use left multiplication by the axes of a frame based on the **outer** sheet. Two elementary loops with disjoint edge sets and common base in y,z suffice by Gram–Schmidt, almost surely by Haar absolute continuity. At the terminals the outer action is central and a fixed imaginary basis suffices. With this convention the edge comparisons transform by the local lift sign changes at their two ends even under separate rotations. At a terminal the prescribed lift is fixed, so that change is the product of the two component signs for the two actions there. Transporting the minimizing edge disagreement pattern and restoring the first terminal convention gives the first identity in (5). Null degeneracies can be excluded on invariant sets.

Here are details of the strip cost for the second identity in (5). The ordinary error on a grid edge with good endpoints requires a comparison loop chord at least \(1/4\) by triangle. The surface for an edge along the path has at most two straight rectangles of width w and length at most \(4L\), plus possibly the corner square. An edge along z uses one rectangle of width w and length at most \(2L\). Split into at most \(3w\) straight strips of width one and length at most \(4L\), using either long-axis choice for a square. The loop chord is bounded by the sum of the strip chords by cancellation of shared edges with conjugation. Thus a failure requires
\[
             \sum_{\rm strips}|1-U_{\partial\mathcal R}|^2/
                         \operatorname{length}(\mathcal R)
                                      \ge c/(w L).
\]
All these surfaces for distinct grid edges have disjoint plaquettes. In the j,time plane at each z the straight bands end at the corner squares without overlap, and z strips along distinct rungs or consecutive z intervals have no common faces. Group all strips by long axis and transverse direction. In a group the normalized interval rows in SEED71qub (1) have disjoint crossing supports and unit norm. A common temporal seam in that long direction is available outside the lift. The determinant bound for each group and Hölder over the fixed number of groups give a simultaneous probability on l prescribed strip failures of at most
\[
                         \exp(Cwl-c\beta l/(wL)).
\]

As \(L\asymp w^3\), this costs at most \(p_1^l\) with arbitrarily small \(p_1\) by decreasing \(c_0\). Among l erroneous comparisons there are at least \(l/2\) strip failures or \(l/8\) bad endpoints by degree four. The same union bound as SEED71qvh (7) yields an arbitrarily small fixed base to power l. Consequently the chance of a fitted final sign different from \(+1\) is at most \(C\exp(-cs/L)\) by the free-side path count of SEED71qvh §4. This proves (5). The outer corner itself is never a station. At \(w=1\) the corner square uses exactly two outer edges with the inner corner held fixed.

### 3. Propagation and endpoints

Set
\[
 k_{ab}(Q_a,Q_b)=\sigma_a\sigma_b D_{ab}(X_a,X_b)
\]
whenever the width hypotheses of §2 hold. This is measurable on the two quotients by separate covariance. In particular set \(k_d=k_{d,d+1}\). The ordinary pair probabilities in (5) give
\[
 E|\rho_d-k_d|=2\Pr(\sigma_d\sigma_{d+1}\ne k_d)
                                      \le C e^{-cs}.
\]
More directly, in the original path
\(\Pr(K_{ab}\ne \sigma_a\sigma_b)\le \sum_{d=a}^{b-1}\Pr(D_{d,d+1}=-1)\)
by telescoping. Since the quotient chain has this same marginal law, replacing \(\prod\rho_d\) by \(K_{ab}\) costs at most \(C e^{-cs}\) in path \(L^1\), absorbing the length at most s in the constants. This holds for arbitrary a and b in the radial range even when no direct \(D_{ab}\) has been constructed.

Apply the transition (4) to \(A_a\) successively. Its absolute value is bounded by one. The path estimate gives the first line of (1), and the difference of the two mean squares costs at most twice its right side. Write the square of the conditional mean by two conditional copies given \(Q_b\), proving the second line of (1).

Condition on both endpoints first. The approximate conditional predictor at the terminal quotient is \(E[A_a H_{ab}\mid Q_b]\), giving (2) by Jensen. More precisely,
\[
 u_a-u_b=E[A_a^2(1-H_{ab}^2)]
       +E\operatorname{Var}(A_a H_{ab}\mid Q_b)+O(e^{-cs}).         \tag{6}
\]
There is also an exact version of (6). With
\(\widehat H_{ab}=E[\sigma_a\sigma_b\mid Q_a,Q_b]\), one has
\(A_b=E[A_a\widehat H_{ab}\mid Q_b]\) by projecting the original reverse martingale against \(\sigma_b\). Thus (6) for \(\widehat H_{ab}\) has zero error. The lift and telescoping estimate give \(E|\widehat H_{ab}-H_{ab}|\le C e^{-cs}\).

This separates ambiguity within the bridge from disagreement among distinct starts. For any deterministic list of adjacent radial blocks, the two nonnegative terms add to at most one plus the summed error by telescoping. A small first term alone does not bound the second.

For a coupling of two paths at fixed endpoints with their true conditional bridge marginals, one has
\[
  |H_{ab}|=\left|E[(K_{ab}+K'_{ab})/2\mid Q_a,Q_b]\right|
                 \le\Pr(K_{ab}=K'_{ab}\mid Q_a,Q_b).                \tag{7}
\]
This inequality is sharp among unrestricted conditional couplings. Indeed for the endpoint sign probabilities \(p,1-p\), put mass \(\min(p,1-p)\) in each of the two off-diagonal cells, leaving only the excess in the majority diagonal. Draw each bridge given its selected sign, using only positive-probability signs. This has agreement \(|2p-1|\). Finding a coupling by this prescription would require the very sign probabilities at issue. A construction with vanishing agreement in the actual endpoint average would suffice in (2). Under conditionally independent bridges the agreement is instead \((1+H_{ab}^2)/2\).

If one changes \(\sigma_d\) to \(\eta_d(Q_d)\sigma_d\) for another convention then \(k_d\) is multiplied by \(\eta_d\eta_{d+1}\). The full product changes only at the two endpoints, \(A_d\) changes by \(\eta_d\), and the weighted expression in (1), (2), and both bridge comparisons are invariant.

### 4. Why local modifications do not prove parity cancellation

In the width range of (5), lift the quotient path to the original field to compare \(K_{ab}\) with \(k_{ab}\). Their disagreement probability is at most
\[
       \Pr(D_{ab}=-1)+\sum_{d=a}^{b-1}\Pr(D_{d,d+1}=-1)
                              \le C e^{-cs/w^3}.                    \tag{8}
\]
Each of two correctly distributed bridges at common endpoints has this same bound when averaged over the ordinary endpoints. Since \(k_{ab}\) is then common, the chance of opposite path signs is at most twice (8) for **any** such coupling. For independent bridges this proves (3).

On an arbitrarily long radial interval, start the quotient path in its ordinary law. Perform a fixed schedule of L updates, each resampling a subpath at fixed endpoints by its true bridge law or by any probability kernel preserving that bridge law at those endpoints. Allow the kernel to depend on the unchanged exterior path if it preserves the conditional law there. Take each interval deterministic and of width at most \(w_*\le c_0\beta^{1/7}\), with \(s\ge C_0 w_*^3\). The path remains stationary by the Markov property. At each step the full product can change only through the local product. Thus
\[
    \Pr(\text{full product ever changes in the schedule})
                           \le C L e^{-cs/w_*^3}.                    \tag{9}
\]
In particular any polynomial number of these updates on the stated running family has vanishing chance of changing the sign. This is an averaged statement. No claim is made at every fixed pair of endpoints or for a schedule that biases the incoming paths.

A related estimate allows adaptive choices. Write \(\pi\) for the true path law, and let G be the event of agreement in (8) on every subinterval of width at most \(w_*\). Then
\[
            \pi(G^c)\le C(b-a)w_* e^{-cs/w_*^3}.
\]
Take two paths with marginal \(\pi\) each, agreeing outside the interiors of any jointly chosen list of short intervals with disjoint interiors. Require agreement at every endpoint. On \(G\cap G'\) the products on each interval agree, and so do the full products. Hence the chance of different signs is bounded by \(2\pi(G^c)\), with no factor for the number of possible choices. This uses only the two marginal laws. It applies to one sweep of any stationary update with that support restriction.

In particular, on each long bridge at fixed endpoints take a measurable reversible update of this type preserving the true conditional bridge law. Denote its Poincaré gap by \(\lambda\), using zero for a one-point bridge. The gap here is for a path update at fixed lattice size. One may take the infimum of Dirichlet quotients over a countable rational algebra of bounded simple functions generating the path sigma-field, omitting zero variances. The algebra is dense by the monotone class theorem and the update is a contraction. Testing with the full product gives
\[
 E[\lambda(1-H_{ab}^2)]
 \ \le\ \tfrac12 E(K_{ab}-K'_{ab})^2
 \ \le\ 4\pi(G^c).                                                 \tag{10}
\]
Thus if the unweighted cancellation \(E H_{ab}^2=o(1)\) holds on the running family, such local updates have gap at most \(e^{-c's/w_*^3}\) with probability tending to one over the actual endpoint pair, for sufficiently small \(c'>0\). Indeed the probability of \(H_{ab}^2>1/2\) tends to zero, and on its complement apply Markov to (10). This implication concerns only that sufficient criterion for (2).

## Not done / not checked

**GAP:** The proof gives neither a low-agreement coupling for a physically long bridge nor an estimate of the second term in (6) that resolves the loss at that scale. The initial signed amplitudes in (1) are the actual ones and cannot be replaced by units in that identity. The original physical sign, the other selector terms, and the continuum mass gap remain open.

## Resume here

Look for a nonlocal change of path preserving the same long bridge law. The explicit comparison needed for a sufficient unweighted result is (7) averaged at the actual endpoint law. The alternative weighted test is the two-start expression in (1).
