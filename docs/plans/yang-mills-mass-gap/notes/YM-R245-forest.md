# YM-R245 | A bounded forest on the exterior of the seven-link blocks

## Result

After the integrations of YM-R238 and YM-R240, one can remove exactly \(15V/16\) further \(SU(2)\) link coordinates by site gauge transformations on disjoint two-site-per-side cubes. Here \(V\) is the number of sites. The exterior has \(23V/8\) links before gauge fixing and \(31V/16\) afterwards, or \(31/64\) of the original \(4V\). The number removed is maximal among forests with at most 16 sites per tree. Every coordinate in the new system uses an exterior walk of length at most nine. Here the periods are \(m,2m,2m,2m\) with \(m\ge8\) even. In particular the missing direction has \(n_4=2m\) divisible by four. All sites are retained in the exterior graph.

On gauge-invariant likelihoods the entropy and the full weighted energy agree exactly in the two descriptions. The new energy coefficient dominates the original diagonal lower coefficient on each retained link, without a path-length penalty in this direction. It is bounded above by 265 times the product metric in the elementary construction. Thus any established inverse-moment estimates on these diagonal lower coefficients remain available with the same constants and at the same entropy scale. The absolute entropy cost on the reduced marginal is an open input.

## Labels

**conjectured**. Paper calculation using the exterior of YM-R240 Section 2 and the field, metric and entropy cost in YM-R238 Sections 4–5. The geometry is for the definite packing with center direction 1 and missing direction 4. Forest gauge coordinates are ordinary changes of variables with normalized Haar measure.

## Evidence

### 1. Construction on every elementary cube

Partition the sites into products of the pairs \(\{2a,2a+1\}\) in the four coordinate directions. Call one such 16-site set a cube. In each of its two layers of fixed first coordinate the internal graph is a three-dimensional binary cube. Of its twelve edges exactly three are first-selected and removed, one in each direction. This follows directly from the two antipodal matched edges per direction in YM-R190. These removed edges are disjoint, and all the second centers have direction 1.

Any two sites of this layer have exterior distance at most three. A missing direct edge has a three-edge square detour. The edges at the ends of the detour are available since the removed edges are disjoint. The opposite parallel edge is available since only one edge of that direction was removed. For sites at binary distance two, destroying both shortest paths in their square would require two incident removed edges or two parallel removed edges. At distance three there are six shortest paths. A removed edge incident to the start or end destroys two of these paths, and any other removed edge destroys only one. At most one removed edge is incident to each of the start and end, so the three removals together destroy at most five paths.

One can also read the entire remaining layer directly. In transverse bits, the three paths from \(000\) to \(111\) for the lower layer have interior pairs \(100,110\), \(010,011\) and \(001,101\). For the upper layer the interior pairs are \(100,101\), \(010,110\) and \(001,011\). The nine path edges in each layer exhaust its available edges. The different removed triples in the two layers give the same diameter.

Use the internal direction-1 edge with transverse parity \(010\) as a bridge. It avoids the first matching at \(000,111\) and the center lines at \(001,110\). Root the cube tree at the lower end of this bridge. In each layer take shortest paths to its bridge endpoint, flipping the lowest indexed bit that lowers the graph distance by one. The resulting two trees and bridge span the cube. Their depth is at most four and their diameter is at most seven. Across any directed tree edge the downstream subtree contains at most eight sites. The bridge has eight, and every other edge has its downstream subtree inside one layer. The construction uses available edges in every parity cell including those next to a periodic seam.

The \(V/16\) trees have \(15V/16\) edges in total. A forest with component size at most 16 must have at least \(V/16\) components, even when isolated sites are allowed, which proves the stated maximality. The count refers to link variables, each with three real dimensions. One site gauge group per root still acts on the retained links.

### 2. Exact quotient of the measure and energy

Write \(A\) for the forest edges, \(C\) for the exterior edges outside the forest, and \(r(v)\) for the root of the tree at \(v\). Orient the tree paths away from each root. For the exterior field \(U\), let \(g_v\) be its ordered product on the path from \(r(v)\) to \(v\), with the appropriate inversions, and set \(g_{r(v)}=1\). For a retained oriented link \(e=(v,w)\) define
\[
                         X_e=g_v U_e g_w^{-1}.
\]
At the section \(g_v=1\) all forest links are identity. The inverse on a forest edge directed from \(v\) to \(w\) is \(U_{vw}=g_v^{-1}g_w\), and on any retained link it is \(U_e=g_v^{-1}X_e g_w\). In tree order, Haar on the forest becomes independent Haar on the nonroot \(g_v\). Left and right translations preserve the Haar factors on the retained links at fixed \(g\). The exterior density of YM-R238 is site-gauge invariant, so its density in the new coordinates equals its section value \(\bar w(X)\). Thus its probability is exactly probability Haar on the nonroot \(g_v\) times \(\bar\rho(dX)=\bar w(X)\prod_{e\in C}dX_e\). There is no conditioning on a zero-probability set in this construction.

An invariant function on the exterior is the pullback of a function on \(X\) invariant under \(X_e\mapsto h_{r(v)}X_e h_{r(w)}^{-1}\). Conversely all such root-invariant functions lift. Write \(J=dX/dU\) in the product round metrics. For the gauge-equivariant coefficient \(W\) of YM-R238 (5), set at the section
\[
                      \bar W=J W J^* .
\]
For every smooth root-invariant \(f\),
\[
 \int \langle d(f\circ X),W d(f\circ X)\rangle\,d\rho
     =\int\langle df,\bar W df\rangle\,d\bar\rho .
\]
Here equivariance means \(W(hU)=dh\,W(U)\,dh^*\) for the isometric gauge action, with the scalar bounds \(C_b,B_e\) invariant. The differential is computed by pulling a covector back by \(J^*\). The expression \(J W J^*\) is constant along the based gauge orbit when compared in the same \(X\) coordinates. Indeed gauge transformations identity at the roots preserve \(X\) and act isometrically on the old tangent spaces. Pointwise and integrated entropies, normalization, positivity and the exact-mean constraint on an ensemble are also preserved by this change of variables. In particular the entropy cost is precisely \(\Gamma_{\bar\rho,\bar W}(\theta)=\Gamma_{\rho,W}(\theta)\) on the respective invariant classes, at the original parameter \(\theta\).

### 3. Local coefficient bounds

Let \(B_e\) be the diagonal lower coefficients of YM-R238 (5), using its invariant block bounds. Write \(\bar B_e\) for their section values. Each retained link enters its own new coordinate directly through an orthogonal map and enters no other new coordinate directly. All other factors in its defining walk are forest links. Thus in the product coordinates
\[
 I\succeq W\succeq\operatorname{diag}(B_e),\qquad
 JJ^*\succeq \bar W\succeq J\operatorname{diag}(B_e)J^*
                   \succeq \operatorname{diag}_{e\in C}(\bar B_e).
\]
The forest terms discarded in the last inequality are squares. This lower bound can be used on the square roots of all likelihoods in an entropy-cost estimate. It gives
\[
             \Gamma_{\rho,W}(\theta)
                  \le \Gamma_{\bar\rho,\operatorname{diag}(\bar B)}(\theta).
\]
In particular the cost used on the right side of YM-R238 (10) can be bounded on the field of \(31V/16\) links at the very same scale. The block-oscillation conditions in that result apply to its original full-field optimizer.

For an upper estimate let \(N_a\) count, with multiplicity, the endpoints of retained links in the downstream subtree of forest edge \(a\). Each exterior site has degree at most six since the first matching removed both incident links of one direction. In a downstream subtree of \(s\) sites the forest uses \(2(s-1)+1\) incidences counting the parent edge. Hence \(N_a\le4s+1\le33\) on the elementary cubes. In left or right orthonormal frames \((J^*p)_a\) is a sum of \(N_a\) rotated or reflected vectors \(p_e\), taking a term for each downstream endpoint. This description follows by differentiating the tree products and uses only isometries of unit quaternions. The same chord can occur twice. Cauchy–Schwarz and the direct contributions of the chords give the local bound
\[
 \langle p,JJ^*p\rangle
   \le \sum_{e=(v,w)\in C}
       \left(1+\sum_{a\in P(v)}N_a+\sum_{a\in P(w)}N_a\right)|p_e|^2
   \le (1+8\cdot33)\sum_{e\in C}|p_e|^2 .
\]
Here \(P(v)\) is the tree path to \(v\) of length at most four. The coefficient \(265\) is independent of the box and coupling. The local path expression also bounds \(J\operatorname{diag}(B)J^*\) if one replaces the initial one by \(\bar B_e\) and each \(N_a\) by \(N_a\bar B_a\). The full \(W\) is an inverse matrix on the old exterior, so these local comparisons do not assert that every entry of \(\bar W\) vanishes at long distances.

The dual form gives another description. Since the chord columns of \(J\) are invertible rotations, \(J\) is onto, and
\[
       \langle u,\bar W^{-1}u\rangle
             =\min_{Jv=u}\langle v,W^{-1}v\rangle .
\]
The minimizer is \(WJ^*\bar W^{-1}u\). A feasible lift uses zero forest velocity and the inverse direct rotations on retained links. In particular, inversion of the lower bound above gives
\((\bar W^{-1})_{ee}\preceq\bar B_e^{-1}I_3\).
For any \(p>0\), the \(p\)-th moment under \(\bar\rho\) of the norm of this three-dimensional diagonal block is bounded by \(\int B_e^{-p}d\rho\). Since the \(B_e\) are themselves gauge invariant, their entire joint law on retained links survives gauge fixing. Joint tail or product estimates for them consequently transfer at their original constants. The trace inequality \(\operatorname{Tr}\bar W^{-p}\le3\sum_{e\in C}\bar B_e^{-p}\) follows by eigenvalue ordering even for \(p>1\). A pointwise comparison between the \(ee\) block of the **power** \(\bar W^{-p}\) and \(\bar B_e^{-p}I_3\) for arbitrary \(p>1\) would require more than inverse form order. The deterministic lower bound in YM-R238 (5) gives a finite bound at every fixed \(t\). Any improved running-coupling moment input must concern the weights after the seven-link integration.

### 4. Larger bounded components

Fix a positive integer \(k\), independent of mesh and volume. Group the elementary cubes into boxes having at most \(k\) elementary cubes on each axis. This can be done on every torus by partitioning each coordinate circle of \(n_j/2\) elementary intervals into consecutive segments of lengths \(k\), with one shorter segment when necessary. There are exactly
\[
        N_k=\prod_{j=1}^4\left\lceil\frac{n_j}{2k}\right\rceil
\]
resulting components if one spanning tree is used in each group. Adjacent elementary cubes in a group have an exterior bridge across their common interface. In direction 1 one can prescribe the safe transverse triple \(010\). In every other direction at most two of the eight transverse triples on the interface are first-selected and the removed centers have direction 1.

Joining elementary cubes by these bridges gives routes within a group. Even when a group contains a complete coordinate circle, one can use the consecutive segment order and ignore the extra wrap edge. A shortest path in the grid of elementary cubes uses at most \(4(k-1)\) interfaces. Within each visited elementary cube the two needed sites can be joined in length at most seven. Choosing shortest-path trees from one root per group in the whole induced exterior graph thus gives depth at most \(H_k=7+32(k-1)\). Each new coordinate has route length at most \(2H_k+1\). The same energy proof works with \(N_a\le4((2k)^4-1)+1\) and with \(2H_k\) path occurrences in the upper bound. The lower diagonal bound and exact entropy identity remain independent of these constants.

The forest removes \(V-N_k\) exterior group coordinates, leaving \(15V/8+N_k\). When all \(2k\) divide the periods this reaches \(V-V/(2k)^4\) tree edges, maximal under a cap of \((2k)^4\) sites per component. The remaining fraction of all links is then \(15/32+1/(64k^4)\). On other sizes the expression with \(N_k\) is exact for this construction. A constraint on tree depth alone gives a different combinatorial problem. For example, a depth-\(H\) rooted component lies in a lattice ball of radius \(H\), so it contains at most \(\sum_{j=0}^4 2^j\binom4j\binom Hj\) sites. No optimality for a depth constraint alone is needed here.

## Not done / not checked

GAP: The reduced marginal is an interacting law with remaining gauge transformations at the roots. The exact quotient and the local form bound supply no uniform absolute upper bound on its entropy cost along the Wilson trajectory. Inverse moments of a diagonal lower coefficient also leave open the correlation of low coefficients with concentrated test gradients. This argument gives no physical strip hit or continuum mass gap.

## Resume here

An entropy estimate for root-invariant tests on the reduced field can use the chord diagonal lower bound directly. A sharper estimate can retain the tree-derivative squares or use the minimizing lift, while maintaining the scale and exact-mean condition in YM-R238.
