# YM-SEED68. One reflected Wilson covariance for separated probe lists

## Result

Take translated copies of a single SEED67b probe and its reflection, with common scale R and dimension \(k_0=1\) or 3. For its standardized bit at the origin write
\[
    z=\frac{1_{\{|X|^2/k_0\ge1\}}-q}{\sqrt{q(1-q)}},\qquad
         q=\Pr(|X|^2/k_0\ge1).
\]
Let \(\Theta_n\) reflect in the spatial site plane \(x_3=n\) with the usual link inversion. This axis is perpendicular to the spatial 12-faces. Their positive orientations and anchors reflect directly, and the time-first paths use the reversed third-coordinate runs. The reflected observable uses the actual reflected bump. No evenness of \(\psi\) is assumed. Define
\[
             \rho(n)=\tau^{-2} E[z\,\Theta_n z],
                   \qquad \tau=R^5/(\beta T).
\]
In particular \(\rho(s)\) uses the original bit and its **reflected** copy two cell widths apart. On the ordinary finite Wilson torus, I obtain the following reduction.

* For two separated lists satisfying the spread condition of §1, including parallel upper-facet grids, \(\rho(s)\to0\) suffices for \(G(X_{\rm list};Y_{\rm list})\to0\). Here G is the SEED4 mean squared posterior sign. Only a single reflected two-point function is required, at one separation for each regulator.
* If sufficiently many probes fit on a longitudinal line, the converse holds for the matched pair of lines in §4. These lines can be placed inside the SEED4 cell and its distance-two shell. No equivalence to the **full** readings of that cell and shell is claimed.

This uses all the fixed-degree tests of SEED67e. The input \(\rho(s)\to0\) remains open. The unconditional bound proved below is \(\rho(s)\le C\).

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED52 and SEED66–67e. The PI suggested the perpendicular axis and the mixed cumulant criterion of §5. An author-side reader checked the two seams and the collinear geometry. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED2-slab SEED4-first-mask SEED8b-growing GLUE6ja-static-chessboard-odds SEED52-drift SEED66-parallel SEED67b-simultaneous SEED67d-covariances SEED67e-endpoint
do
    git show 35f66422a:"$N/YM-$f.md" | grep -n '^##'
done
~~~

### 1. Geometry and an unconditional moment estimate

Use the unselected SU(2) law with probability Haar and Wilson density on sides \(4s,8s,8s,8s\). Set
\[
 M=\lfloor\beta^{1/12}\rfloor,\quad s\ge M^2,\quad
 T=\min(s,\lfloor\beta^{1/4}\rfloor),\quad
 \ell=\lfloor M^{71/64}\rfloor,\quad R_0\le R\le M^{1/4}.
\]
Each reading is a translate of the same oriented X or of \(\Theta_0 X\), with the indicated reflected paths and orientations, followed by the same bit test. Write \(z_i\) for the standardized bits. Require pairwise periodic maximum distance at least \(8\ell\) on the union of N centers. Lift their third spatial coordinates \(x_i\) to one interval of length at most \(3s\). Assume
\[
 \begin{split}
 &H=N\tau^2\le H_0,\qquad S=H/R^2\longrightarrow0,\\
 &\lim_{\eta\downarrow0}\limsup_{\beta\to\infty}
       B(\eta)=0,\qquad
 B(\eta)=N^{-2}\#\{(i,j):i\ne j,\ |x_i-x_j|<\eta s\}.              \tag{1}
 \end{split}
\]
Take \(N\ge1\). Reflected probes satisfy the same single-probe estimates by changing the entire field by the lattice reflection. Under reflection an outgoing link can reanchor one site away, which the margin \(8\ell\) allows. In particular each all-other reading remains exterior after changing coordinates for the current probe. All uses of the one-probe estimates in SEED67b and 67e allow this individual change of coordinates. Their product-reference arguments use only the marginal scores and joint exterior conditions, so the two-list criterion remains valid.

For any fixed k distinct such probes,
\[
                   \left|E\prod_{i=1}^k z_i\right|\le C_k\tau^k .    \tag{2}
\]
For this estimate no spread assumption is needed. To prove it, hide all outgoing positive links at anchors of distance strictly less than \(2\ell\) from each center. The raw probe and all its paths fit in the corresponding box, also with the one-site reanchoring margin. Let \(\mathcal H_i\) read the exterior of that box. From SEED67e (2) or the proof there applied before projecting to bits, \(\|E[z_i\mid\mathcal H_i]\|_k\le C_k\tau\) for each fixed k. For a reflected box use the unreflected exterior at distance at least \(2\ell-1\). No plaquette intersects two hidden lists, since its anchors have diameter at most one. Thus at fixed common exterior the interiors are conditionally independent, and each conditional mean equals the corresponding one-box conditional mean. Indeed only the incident factors enter each normalized conditional law and they see no other interior. Apply Hölder to the product. The proof holds for any placements with that spacing, including images created later by reflection. In particular (2) holds for two sites without any size condition on the number of sites elsewhere.

For a concrete example put a grid in \([s/4,3s/4]^3\) on each of the time planes \(s-1,3s-1\), using the same m equally spaced sites on each spatial axis. Use integer spacing h with \(8\ell\le h\), \(m h\asymp s\) and enough margin for the patches. These time-zero spatial patches translated in time lie in the cell \([0,s-1]^4\) and the cell shifted by \(2s\) in time, respectively. The latter belongs to the distance-two shell. Then \(B(\eta)\le C(\eta+1/m)\). The placement satisfies the spread condition for \(m\to\infty\), including aligned pairs across the two planes. If m is bounded the vanishing conclusion already follows from the elementary H budget.

### 2. Propagate one reflected correlation to a band of distances

For integral \(4\ell\le n\le4s-4\ell\),
\[
                 0\le \rho(n)\le C_*,\qquad
          \rho(n)^2\le \rho(n-1)\rho(n+1)                           \tag{3}
\]
with the second assertion at interior indices. The upper bound follows from (2) because the separation is at least \(8\ell\) on the spatial circle of length \(8s\). The lower bound is site reflection positivity. As in SEED52 §2, condition on tangential links of both fixed planes at n and \(n-4s\). The two open halves are independent with reflected conditional laws by locality, inversion of reversed links and Haar invariance. Thus \((f,g)\mapsto E[f\,\Theta_n g]\) on real functions of the same half is a positive semidefinite form. The original bit and its translations by \(+1,-1\) along the axis are all in that half. The two translated diagonal entries are \(\tau^2\rho(n-1),\tau^2\rho(n+1)\). Their cross entry is \(\tau^2\rho(n)\) by translation, giving (3). No symmetry of the bit in its own frame or monotone decay up to the antipode is used.

Take \(C_*\ge1\), \(a=4\ell,\ b=4s-4\ell\) and \(p(n)=\rho(n)/C_*\). The logarithm of p is convex wherever p is positive. An interior positive value forces positivity throughout by (3), so the zero cases follow directly. For \(a<n<b\) we have
\[
 \begin{array}{ll}
 p(n)\le p(s)^{(n-a)/(s-a)} & (n\le s),\\
 p(n)\le p(s)^{(b-n)/(b-s)} & (n\ge s).
 \end{array}                                                       \tag{4}
\]
For the reverse comparison, if \(n\le s\) interpolate s between n and b, and if \(n\ge s\) interpolate s between a and n. In particular, for sufficiently large M,
\[
      p(n)\ge p(s)^3\quad\text{when}\quad
                           s/2\le n\le3s/2 .                      \tag{5}
\]
The interpolation weights on n are respectively \((b-s)/(b-n)\) and \((s-a)/(n-a)\), both at least \(1/3\) there. For an initially reflected probe, reflection at positive distance n instead gives \(\rho(4s-n)\) by reversing the third spatial axis. This is why (3)–(4) use both ends of the interval.

### 3. Isolate an extreme site

Fix \(0<\eta<1/8\) before the cutoff limit. Call a tuple of distinct indices separated in projection if all its lifted third-coordinate gaps are at least \(\eta s\). For such a tuple of size k at least two, choose the unique leftmost center and reflect in the plane n sites to its right, \(n=\lfloor\eta s/3\rfloor\). For sufficiently large M this exceeds \(8\ell\). All other probes lie in the opposite half with distances from the plane at least \(2\eta s/3\) and at most \(3s\). The far seam is another \(4s\) from the plane, so all paths and both grids of boxes fit with room to spare. Put f equal to the leftmost bit and g equal to the product of the remaining bits. With \(\Theta\) denoting this site reflection, positivity applied to f and \(\Theta g\) gives
\[
              |E[f g]|^2\le E[f\Theta f]\, E[g\Theta g].
\]
The \(2(k-1)\) factors in the second expectation are pairwise separated by at least \(8\ell\). Within each half this follows from the original spacing. Across halves the third-coordinate distance is the shorter of a sum of distances to the plane and its complement to \(8s\). Those two numbers are at least \(4\eta s/3\) and \(2s\), respectively. Hence (2) bounds this expectation by \(C_k\tau^{2(k-1)}\). The first expectation is \(\tau^2\rho(n)\) or \(\tau^2\rho(4s-n)\). By (4) both are at most \(C_*\tau^2 p(s)^{\eta/32}\) for sufficiently large M. Consequently
\[
    \left|E\prod_{i\in J}z_i\right|^2
                  \le C_k\tau^{2k}p(s)^{\eta/32}.                  \tag{6}
\]
Every subtuple retains the same gaps and span. A singleton has zero mean. Thus (6) also bounds, up to a fixed factor, the squared mixed covariance of products on a separated tuple. The subtracted product of means uses (6) on one part and (2) on the other whenever it is nonzero.

At most \(C_k N^k B(\eta)\) ordered tuples have a pair with smaller gap. For these use (2) on the joint moment and the two parts separately. The complete mixed sums of SEED67e obey
\[
 \boxed{\displaystyle
        \mathcal D_d^2\le C_d\sum_{k=2}^d H^k
                               \big[B(\eta)+p(s)^{\eta/32}\big].}   \tag{7}
\]
Constants are independent of \(\eta\), though the onset of the bound depends on it. If \(\rho(s)\to0\), take the cutoff upper limit first for each fixed d and \(\eta\), then send \(\eta\downarrow0\). Equations (1) and (7) imply vanishing of every fixed sum, so SEED67e yields the claim.

For variable radii one can use the same proof with \(w_i=\tau_i^2,\ H=\sum_i w_i\), replacing the contribution \(H^k B(\eta)\) by
\[
                  H^{k-2}\sum_{i\ne j,\ |x_i-x_j|<\eta s} w_i w_j .
\]
This follows by bounding each distinct moment by \(C_k\prod_i\tau_i\) and dropping distinctness for the remaining positions. The other term then requires a **uniform** upper bound tending to zero for the normalized single reflected correlations at s over the types used. An unweighted count alone does not provide the required bound on concentrated weights.

### 4. A longitudinal experiment that needs this covariance

Use coordinates \((t,x_1,x_2,x_3)\). On the left choose m distinct even integer third spatial coordinates \(u_j\in[s/4,3s/4]\), separated by at least \(8\ell\), with the other three coordinates fixed at \(\lfloor s/2\rfloor\). Use original probes there. Reflect the entire line in \(x_3=b_0=\lfloor3s/2\rfloor\), keeping the reflected probes, at coordinates \(v_j=2b_0-u_j\). At large s the left supports including every anchored link are in \([0,s-1]^4\). The right supports are in the cell translated by \(2s\) in the third spatial coordinate, in the SEED2 shell of the left cell. The center margins absorb the possible shift of a reversed link. This uses a longitudinal placement inside the cells. The pair of tangential grids in §1 has a different geometry.

Assume uniform longitudinal spacing up to fixed factors at scale \(s/m\), with
\(0<c\le m\tau^2\le C\) and \(R\to\infty\).
This requires enough sites on the chosen line, for example \(s\ge 64 m\ell\) suffices by rounding the spacing to even integers. The union satisfies (1). Denote the left and right lists by X and Y. For **every** pair across the two lines the covariance equals
\[
             E[z_i z'_j]=\tau^2\rho\big((v_j-u_i)/2\big).
\]
Indeed the midpoint is an integral site plane, the transverse coordinates agree exactly and the orientation on the right is the reflected one. The half-distances lie in \([s/2,3s/2]\). By (5),
\[
                \mathcal D_2^2\ge
                    (m\tau^2)^2 C_*^2 p(s)^6 .                     \tag{8}
\]
No diagonal-only comparison would give the factor \(m^2\). Equations (7)–(8) and SEED67e prove
\[
             G(X;Y)\to0\quad\Longleftrightarrow\quad \rho(s)\to0 .
\]
There is also a lower bound directly on the bit signal. The degree-two argument of SEED67d §2 needs only fixed moments, available here from SEED67e (3). Thus \(\mathcal D_2^2\le C G(B_X;B_Y)\) with \(B_X,B_Y\) the two lists of bits. This gives a lower test on the containing pair of cell and shell by projection. In the other direction a small signal for the lines alone cannot establish the cell upper bound.

### 5. Connected correlations and a different sufficient test

For completeness the PI's connected version applies even without projection spread. Suppose H is bounded under the same all-other condition as SEED67e. For each fixed k the vector of all distinct-index k-point moments has bounded Euclidean norm by duality in SEED67e (3), including a factor \(\sqrt{k!}\) if using ordered tuples. The same holds under the product of the two list marginals. Let \(\kappa\) be the joint cumulants, defined by the moment partition formula. The vector of cumulants at each fixed order also has bounded norm, since the inverse partition formula has finitely many products of moments. For a product over blocks the sum of squared entries on distinct tuples is bounded by the product of the separate squared sums, dropping distinctness between blocks.

Mixed cumulants vanish under the product of the two list marginals, while all one-sided moments and cumulants agree. Telescope each partition product in the difference of the two laws. The same Euclidean bound proves that through every fixed degree, vanishing of the mixed moment differences is equivalent to vanishing of the complete squared sums of mixed cumulants. This controls the subtraction in either direction.

For example, if for distinct centers one had
\[
      |\kappa(z_{i_1},\ldots,z_{i_k})|
          \le C_k\sum_{\mathcal T}\prod_{ab\in\mathcal T} w_{i_ai_b}
\]
with symmetric nonnegative pair weights and the sum over spanning trees, the squared mixed sum at k would be at most
\[
       C'_k\left(\sum_{i\ {\rm left},\,j\ {\rm right}}w_{ij}^2\right)
                     \left(\sup_i\sum_j w_{ij}^2\right)^{k-2}.
\]
Square by Cauchy over the finite tree list. For each assignment of sides choose one cross edge, retain it and sum leaves toward it, dropping the other restrictions. This is conditional. No such tree estimate is needed for (7) or established here.

## Not done / not checked

**GAP:** The new input is precisely a little-oh improvement on \(E[z\,\Theta_s z]=O(\tau^2)\). The inner and outer observations are selected probe lists only. Fitting the longitudinal lower test can require much more space than fitting a facet grid of the same size. No conclusion is asserted when the placement fails. Use the cutoff first at a fixed issued index, followed by the same outer returns. No upper estimate on all the interface variables, other masks, or a continuum mass gap follows.

## Resume here

Replace the single bit covariance by the reflected covariance of the local quadratic predictor from SEED65. Condition both disjoint boxes on the same exterior before paying either signed error.
