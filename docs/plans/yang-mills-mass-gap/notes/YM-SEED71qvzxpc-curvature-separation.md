# YM-SEED71qvzxpc. Exponential separation on gauge-invariant readings near a changed join

## Result

Use ordinary fundamental SU(2) Wilson rings at one coupling \(t\), spatial cube of side \(2m\), \(V=(2m)^3,\ \log m\asymp t\to\infty\), with the usual labeled cylinders of PA. Let P be two independent rings of period m, Q the single joined ring of period \(2m\). Select the same two labeled spatial slices in both experiments, at lag b across a changed join in P and at shortest lag \(m-b\) in Q. A shift of the time origin within the two halves is allowed with the corresponding labels.

Fix \(0<\delta\le1/5\). For \(1\le b\le t^{1/40}\) there is a deterministic list of J binary tests on these two slices, invariant under arbitrary site gauges on either slice. Different tests use disjoint spatial boxes. For constants depending only on \(\delta\),
\[
 \begin{gathered}
       J\ge c_\delta V/b^{3+3\delta},\qquad
       n=\text{number of tests reporting far separation},\\
       P(n\ge J/4)+Q(n\le 3J/4)\le C e^{-cJ}.                      \tag{1}
 \end{gathered}
\]
Consequently a coupling of subprobability measures dominated by P and Q can have at most \(Ce^{-cJ}\) mass on pairs changing fewer than \(J/2\) test values. This applies to changing fewer than \(J/2\) raw links on the two slices up to arbitrary gauges, even if all other fields change together. With b fixed the exponent is proportional to the spatial volume. The estimates hold without any lower bound on H.

For the pairing certificate PB this caps even arbitrary signed combinations with a common frozen exterior. There is also an exponential bound on the first change of the pairing for a list of stationary kernels on the two allowed pairings. These conclusions in §5 leave open changes of many spatial readings, or of fields in a sufficiently wide interval. They are about how to test the purity. They do not show that it is small or large.

**Conjectured** finite paper proof under the program convention. The only quantitative **Source-claim** about the ordinary Wilson law used below is simultaneous distinct-face softening OS (1). The conditional linearization is proved on the boxes used here. OZ §6 and PA §5 give a different approach via noisy prediction on the actual ring, extending the vanishing overlap condition to \(b=o(\sqrt t)\) with a weaker rate. Here we use the linear Gaussian field **only inside disjoint boxes with admissible boundary values**. Harmonic boundary effects on a single time plane are included.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only f807ac025 "$N" | grep -E 'SEED71qvzx(os|oz|pa|pb)-'
~~~

## 1. A conditional estimate on one box

Use a lattice cube of radius R in all four directions centered at a site, with coordinate range \([-R,R]\). Pin all edges lying in its boundary and all exterior links. Free edges are those having at least one interior endpoint. Every face touching a free edge lies in the cube. Include boundary faces when defining
\[
       E=t\sum_{f\subset\text{cube}} c(U_f),
                 \qquad c(U)=|1-U|^2/2.
\]
A pin is good if some completion has \(E\le K R^4\), for a sufficiently large fixed K to be chosen. Conditional on the pin the law is proportional to \(e^{-E}\) on the free edges. All bounds below on good pins are uniform over the pins.

Choose a tree of the connected boundary graph with diameter \(O(R)\). For example a breadth-first tree has this property since a path to a fixed corner along the boundary has length \(O(R)\). Extend by connecting each interior vertex to its predecessor in negative time until reaching the boundary. This is a tree of the cube of diameter \(O(R)\). Fix the boundary tree by a deterministic change of frame, then fix the interior tree by integrating one gauge at each interior vertex. The boundary transform uses only pins. The remaining free chords have product Haar before the action is applied, since for given tree links their changes are fixed left and right translations. Interior gauges leave the transformed boundary links fixed.

Use imaginary quaternion coordinates \(X_e=\sqrt t\log U_e\) on the tree-fixed chords, with zero on the tree, choosing any shortest logarithm at the cut locus. Write d for the real oriented lattice coboundary acting on each color separately. Define the Gaussian energy with the same boundary X by
\[
                        E_0=\tfrac12\sum_f |(dX)_f|^2 .
\]
In either model there is a deterministic bound
\[
     \max_e |X_e|\le C R^2\sqrt{E}\quad\text{or}\quad
     \max_e |X_e|\le C R^2\sqrt{E_0},                            \tag{2}
\]
respectively. Each chord equals the value on its tree loop of length \(O(R)\). Sort the coordinate axes in its word by adjacent perpendicular swaps and cancel inverse steps. Each swap lies in the cube because it uses the opposite sides of a coordinate square in a rectangular box. There are \(O(R^2)\) swaps. The change of the group product is at most the face chord, and the distance of a shortest logarithm from zero is at most \(\pi/2\) times that chord. For the linear version each change is an oriented face sum. In particular the quadratic part of \(E_0\) in the free chords is positive definite.

Here and below take R sufficiently large and \(R\le C_*t^{3/100}\), with any fixed \(C_*\). The total variation distance between the free chord law and the affine Gaussian proportional to \(e^{-E_0}\) on Euclidean space is bounded by
\[
                 C_K R^{16}\log^{3/2}(2R)/\sqrt t
                      + C e^{-c R^4}.                            \tag{3}
\]
Here is a normalization check. After dropping constant factors the Haar Jacobian per free chord is
\((\sin(|X|/\sqrt t)/(|X|/\sqrt t))^2\) on the ball of radius \(\pi\sqrt t\). On \(\max|X|\le B\ll\sqrt t\) its total log costs \(O(R^4 B^2/t)\). Taylor expansion of each four-edge product gives
\[
            |E-E_0|\le C R^4 B^3/\sqrt t .
\]
Use \(B=C_K' R^4\sqrt{\log(2R)}\) with a sufficiently large constant. These errors tend to zero uniformly in the indicated growing range. The good completion lies inside this region by (2). Perturb each free real coordinate of that completion by at most one. Its \(E_0\) remains at most \(C_K R^4\), by bounded incidence of the faces, and the perturbed cube is still in the region. Both unnormalized integrals with respect to ordinary Lebesgue measure are thus at least \(e^{-C_K R^4}\). Conversely (2) gives, in either energy, \(\sum_{\rm free}|X_e|^2\le C R^8 E\) or the same with \(E_0\). The half-energy integral is at most \((C R^4)^{C R^4}\) by Gaussian integration and the Jacobian upper bound one. Outside the region, either corresponding energy is at least \(c(C_K')^2R^4\log(2R)\). Using half the energy to pay the tail and then normalizing proves (3) by the density ratio on the region. A boundary logarithm for a good pin is always small on this scale by its good completion.

## 2. Linear curvature in the conditional Gaussian

Write \(F=dX\) in the linear model and \(M=E_0^{\rm law} F\) for its mean. The law of F is a Gaussian on an affine subspace of face fields. Its covariance is the orthogonal projection onto all curls of variations with zero boundary edges, in each color. In fact vanishing on the chosen tree imposes no further constraint on the curls. Subtract a gradient that is zero in potential at the boundary and choose its interior potential along the downward trees to set each tree variation to zero. The free coordinates then parameterize this space injectively by (2), with constant volume factor. This proves the covariance assertion and gives
\[
       \sum_f |M_f|^2\le C_K R^4,\qquad
       dM=0,\qquad d^*M=0\text{ on interior edges}.               \tag{4}
\]
The first estimate follows by minimizing the energy and using the good completion from §1. The other two follow by exactness and orthogonality to all allowed curls. In the interior, \(dd^*+d^*d\) is the componentwise nearest-neighbor scalar Laplacian, by commuting the coordinate differences. Thus every component of M is discrete harmonic there.

We will use the following bound for any fixed list of j unit coordinate differences, on an interior time slice \(|s|\le R/4\),
\[
     \sum_{|z|_\infty\le R/3} |D^j M(s,z)|^2
                          \le C_{K,j} R^{3-2j}.                  \tag{5}
\]
Indeed for harmonic u, testing by \(\chi^2u\) gives
\(\sum_{\rm edges}|D(\chi u)|^2=\sum_{\rm edges} u_x u_y|D\chi|^2\)
for an interior cutoff. Use cutoffs with increments \(O_j(1/R)\) between nested interior cubes, and iterate for the successive differences, harmonic on slightly smaller interiors. This bounds the full four-dimensional sums of orders j and \(j+1\) within radius \(R/2\) by \(C_{K,j}R^{4-2j}\) and \(C_{K,j}R^{2-2j}\), respectively. For each spatial position use
\[
               |v(s)|^2\le C R^{-1}\sum_{|i|\le R/2}|v(i)|^2
                    + C R\sum_{i,i+1\in[-R/2,R/2]}|Dv(i)|^2 .
\]
This follows by telescoping from any i and averaging. It proves (5).

## 3. Spatial readings and cancellation of the conditional mean

Choose an integer k with \(\delta(k+1)>2\). Fix a real smooth bump \(\psi\) of compact support in \((-1,1)^3\) with \(\partial_1^{k+1}\psi\) nonzero in squared integral. Write \(D_1\) for the positive first-axis spatial difference and take
\[
         w(x)=r^{k-1}D_1^k[\psi(x/r)],\qquad r\ge r_0(k,\psi).
\]
Then \(\|w\|_1\le Cr^2,\ \sum_x|\nabla w(x)|^2\le C/r\), and \(\sum_x|D_1 w(x)|^2\ge c/r\) by finite differences and Riemann sums. Constants in the remaining proof may depend on k and the chosen bump.

For an interior spatial center z and time s, read the length of the vector
\[
              \sum_x w(x-z) F_{12}(s,x)                            \tag{6}
\]
in the linear model. In the Wilson field use instead \(\sqrt t\operatorname{Im} U_{12}(s,x)\) at each face and transport it by conjugation along a fixed spatial coordinate path from z to x before adding. This is a path of length \(O(r)\). Taking the final length makes the reading invariant under every site gauge. The paths and their plaquettes are internal to the spatial box for the centers used below. In the tree gauge of §1 the nonlinear vector differs from (6) by at most
\[
                        C r^2(1+r) B^2/\sqrt t
\]
on the common cutoff. Indeed the face Taylor error is \(O(B^2/\sqrt t)\) and transport at distance \(O(r)\) changes a linear face of size \(O(B)\) by at most \(C r B^2/\sqrt t\). This vanishes uniformly for the chosen range \(r\le R\). Comparing lengths costs no further factor.

Every vector in (6) has Gaussian covariance \(\sigma_z^2 I_3\), with \(\sigma_z\ge c>0\) for the indicated interiors. To see the lower bound, use one variation in edge direction 2 with spatial coefficients equal to \(r D_1^* w(x-z)\), extended in time by a tent of height one at s and radius r. Here \(D_1^*\) is the adjoint of the oriented difference, with the sign chosen for the 12 curl. This test vanishes near the boundary. Its amplitude is \(O(1/r)\), its unit differences are \(O(1/r^2)\), and its full curl has squared norm \(O(1)\) by the support volume. Its pairing with the spatial face test is \(r\sum |D_1^*w|^2\ge c\). Apply the projection covariance in §2.

For two times 0 and b in the **same** box, the centered difference of the vectors (6) has second moment at most \(C b/r\). Indeed \(dF=0\) expresses the time difference of \(F_{12}\) as two spatial differences of time-space faces. Sum over the b steps and move the differences onto w. The resulting squared coefficient sum is at most \(C b\|\nabla w\|_2^2\). The covariance projection has norm one.

For the mean difference, take all integer centers \(|z|_\infty\le R/8\), with \(r\ll R,\ b\le R/8\). Move the k differences onto M and telescope in time. The remaining convolution coefficients have first norm at most \(C r^{k+2}\). By (5) at order \(k+1\) and the triangle inequality for the spatial second norm, the root mean square over the centers of this vector mean difference is bounded by
\[
                   C_{K,k} b\,r^{k+2} R^{-k-1}.                    \tag{7}
\]
This estimate allows arbitrary good pin values. It does not assume that the mean of the conditional field is zero.

## 4. One test per spatial box

Place a regular packing of \(J\asymp V/R^3\) spatial cubes of radius R with gaps of at least three sites. Use the same spatial packing on both designated slices. For P take one four-dimensional cube per spatial location centered at the first time, with the second at b in local coordinates. For Q use two cubes at the two times, which are now disjoint. Only the proof uses these different choices of four-dimensional cubes. The tests use just the two designated spatial slices, with identical formulas for both experiments.

Under either experiment, condition on all links except the free links of its chosen cubes. The interiors are independent given the exterior because no plaquette meets two different interiors. Declare a spatial location good if all of its boundary pins are good in that experiment. Fewer than \(J/16\) locations are bad except with probability at most \(e^{-c J R^4}\). Indeed each bad location forces an actual energy greater than \(K R^4\) on its cubes. The union has at most \(C J R^4\) distinct faces. By OS (1),
\[
       \Pr\Big(\sum_{\rm cubes} E\ge K J R^4/16\Big)
                     \le \exp[(C'-K/32) J R^4].
\]
Choose K large enough here, before choosing the tests. For two independent rings one uses the product of the ordinary face comparisons. This step is on the original unconditional law, not a claim of good conditional probabilities for every pin.

At each inner center of a spatial location compare the two lengths in §3. Call the center close if they differ by at most \(\epsilon\), where \(\epsilon>0\) is a fixed small constant. Report far separation at the location if fewer than half its centers are close.

* Under Q at a good location the two Gaussian readings are independent conditional on the exterior. The length of a Gaussian vector in three dimensions with any mean and covariance \(\sigma^2 I_3,\ \sigma\ge c\), has a density bounded by an absolute constant depending on c. Indeed at unit variance and mean length a the density at \(v\ge0\) is proportional to \((v/a)[e^{-(v-a)^2/2}-e^{-(v+a)^2/2}]\) for positive a. For \(a\ge1\) keep the first Gaussian and use \(v/a\le1+|v-a|\). For \(a\le1\) bound the bracket by \(2va\,e^{-(v-a)^2/2}\), with the continuous limit at zero. Thus comparison within \(2\epsilon\) has probability at most \(C\epsilon\), including after conditioning on the second reading.
* Under P at a good location the difference of lengths is bounded by the length of the vector difference. The expected fraction of centers with linear difference exceeding \(\epsilon/2\) is bounded by
\[
           C_{K,k}\epsilon^{-2}
                   [\, b/r+(b r^{k+2}/R^{k+1})^2\,]
\]
by §3. The centers need not be independent.

Choose \(\epsilon\) small, \(r=\lceil C_1 b\rceil\) with \(C_1\) sufficiently large, then \(R=\lceil C_2 r^{1+\delta}\rceil\) with \(C_2\) sufficiently large. The second term is small uniformly since \(b r^{k+2}/R^{k+1}\le C_2^{-k-1}r^{2-\delta(k+1)}\). Also \(R\le C_*t^{3/100}\) as required. With these choices the expected fractions of incorrect center decisions can be made less than \(1/256\) in the linear comparisons with the stated margins. Increase \(C_2\), then t, to make the tail and variation errors in §1 and the two vector approximation errors in §3 small enough that under the actual conditional Wilson law the expected fraction of incorrect centers is at most \(1/128\). This uses the same common cutoff as in (3) and the two different margins \(2\epsilon,\epsilon/2\). Markov's inequality bounds the probability of a wrong location decision by \(1/64\).

For the good locations these decisions are independent conditional on all retained links. Even allowing all bad locations to err, a total of \(J/4\) errors needs at least \(3J/16\) good-location errors. The conditional Hoeffding bound is \(e^{-cJ}\) on exteriors with fewer than \(J/16\) bad locations. This proves (1), since \(R^3\le C_\delta b^{3+3\delta}\). The coupling assertion follows from the strict separation of the two good count ranges. All constants are asymptotic, with no claim of small box sizes at accessible t.

## 5. Consequences for paired half-cylinders

Use the setting of PB. Hold the second half of each ring fixed and allow the update on the first half to choose its terminal assignment. The two selected slices in the first cylinder are the one b steps before its terminal time l and the **originally assigned** endpoint at l, so under the other assignment the two readings are now a distance \(m-b\) apart using the joined path. The latter endpoint keeps its label from the unchanged half, even when the bit flips. One may equivalently index both cylinders by the starts of the fixed second halves. All tests are evaluated at fixed physical site coordinates in those labels.

**A frozen exterior.** Suppose some common retained data W include both spatial readings in each test, in addition to the pins. The signed combination bound in PB (4) is at most \(Ce^{-cJ}\), for every choice of coefficients. Indeed its optimum over all W-preserving kernels, allowing an ideal conditional redraw, is twice the short probability of a switch for that redraw. We give the subcoupling justification below, which applies also to arbitrary stationary kernels retaining these readings.

**A finite sequence of attempts.** Allow any list of M kernels that at each z are stationary for the same two-pairing law \(\mu_z\) of PB, with stationary auxiliary coordinates if needed. Suppose on a transition changing the pairing at most \(J/2\) of the test values can change. In particular one may change at most \(J/2\) raw links on the tested slices up to arbitrary site gauges, with unrestricted changes on all other slices. Transitions that leave the pairing unchanged may change arbitrarily many links. Then
\[
        \Pr_{\rm short}(\text{any pairing change by step M})
                         \le C M e^{-cJ}.                         \tag{8}
\]
The list may depend on the common pins with a deterministic length bound. Stationarity is required for the effective steps, including any state-dependent selection. The test-count restriction is on individual changes of the pairing, not on the number of bits proposed.

To verify both statements, write \(a_i\) for the two unnormalized masses a and b at z in PB (in this paragraph b in the masses denotes an amplitude). Write \(\mu_i\) for the conditional law at bit i and retain the unchanged half with conditional law \(\mu_i\) on its physical coordinates. At pins z and original bit i, the initial unnormalized measure on the active half is \(a_i^2\mu_i\), suppressing the common factor \(1/(2Z_m^2)\). It is dominated by
\[
                       a_i(a_0\mu_0+a_1\mu_1).
\]
Each stationary active-half step preserves this dominating measure. Killing at the first switch only decreases it. Thus just before a first switch at a specified step its active-half marginal restricted to bit i is dominated by \(a_i^2\mu_i\), and just after, on the other bit, by \(a_i a_{1-i}\mu_{1-i}\). Restore the unchanged half, sum over i and integrate the pins with the common reference factor. The two field marginals on this event are dominated by P and \(H Q\), respectively. In particular the post-switch law is charged to the original connected Wilson ring with the correct orientation and \(H\le1\). This argument requires the unchanged half to play no hidden role in selecting kernels, as in PB §1. Each first-switch event thus costs at most \(Ce^{-cJ}\) by (1). Sum over its time to prove (8). The count separation in (1) is strict on the good sets, so the bound also covers equality at \(J/2\).

For the frozen case use just one common conditional redraw and apply PB (4). For the list case, if every \(K_i^*K_j\) in PB has such a realization with at most M steps, then
\[
                  |w^\top D w|\le C\|w\|_1^2 M e^{-cJ}.
\]
A polynomial number of these local stationary attempts with bounded or polynomial coefficient norm cannot reach the physical threshold. This concerns only the stated classes of proposals. A single inhomogeneous protocol in PB §4 acts as one stationary proposal on the two-pairing space. The intervening operations at different weights need not individually preserve that space's equilibrium law. One cannot apply (8) to those operations separately. A protocol that changes many tested readings on acceptance is outside the restriction.
