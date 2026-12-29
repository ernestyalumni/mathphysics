# YM-SEED71qvv. Transverse changes required for reversing the terminal sign

## Result

Use the true terminal reading \(Z=(B,D)\), connector sign S and Wilson law \(\mathbb P\) of SEED71c. The active spatial coordinate is j, and the two others are y,z. Allow **any** random move from \(U\sim\mathbb P\) to V. Write
\[
     \eta=\|\mathcal L_V-\mathbb P\|_{\rm TV},\qquad
     \mathcal A=\{Z(U)=Z(V),\ S(U)=-S(V)\}.
\]
No representation of the move by rotations is assumed. Initially a changed link means a raw positive link whose two values differ. Section 5 allows a positive chord threshold.

For every fixed \(K_*>0\) there is \(c>0\) such that at sufficiently large \(s,\beta\)
\[
 \Pr\{\mathcal A,\ \#\text{ changed transverse links}
                                < c s^2/\log s\}
                               \le \eta+s^{-K_*}.                  \tag{1}
\]
Only the specified transverse observations between the terminal and the chart enter the proof. In particular a move resampling **every** j link while keeping the transverse inputs cannot give both high success and small output TV. Section 4 gives a bound on the locations of changes as well.

There is a complementary enlarged reading. For integers
\[
            1\le w\le c_0\beta^{1/7},\qquad
                L=C_1(K w)^3,\qquad s\ge C_0 L\log s                \tag{2}
\]
with absolute constants, take a deterministic partition of \([0,s]\) in the j direction into bands of length at most w. There is a reading J of transverse links in just its endpoint planes with
\[
                E\big[1-E[S\mid Z,J]^2\big]\le C e^{-cs/L}.        \tag{3}
\]
For bands of width w with a possible final remainder the count of extra links is \(O(s^3/(w L))\). In particular one can realize (3) with \(O(s^3)\) transverse links when \(w=1\). The only longitudinal inputs to (3) are in the original Z. J supplies additional data in the planes. This does not prove that Z alone determines S.

## Labels

**Conjectured** pending independent review. **Source-claims** for the chart, frame estimates and comparison probabilities. The PI proposed the output TV criterion for opposite-sign moves. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71-actual-pins SEED71c-sign SEED71qvf-charged-obstruction SEED71qvh-band-saturation SEED71qvt-annular-twist SEED71qvu-rotation-cost
do
    git show 07b146d7a:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The transverse observations

Use the time coordinate t on \([-2s,0]\). Fix an integer y in the middle half of \([0,s-1]\). For each j band \([i,i+l]\) of length \(1\le l\le w\), in each of its two endpoint planes use the grid
\[
        -2s\le t\le0,\qquad \lceil s/4\rceil\le z\le\lfloor3s/4\rfloor .
\]
Use the same grid in every band, with spacings in \([L,2L]\) as in SEED71qvh §3 including both ends. Its two dimensions are comparable to \(s/L\). All constants and integer roundings in (2) can be fixed by increasing \(C_1,K,C_0\) and decreasing \(c_0\).

Take the following transverse data in each plane.

* Read the straight time and z runs along every grid edge.
* At each grid vertex except the two t ends, read the three-dimensional transverse patch used in SEED71qvh (3), of radius \(O(R)\), \(R=K w\), in t,y,z. This is within the two t ends. At a fixed plane one can use the same patch inputs for either adjacent band.
* At each grid vertex with \(t=0\), read two y,z plaquettes based there with disjoint edge sets, for example one in the positive and one in the negative quadrant.

Call their union J for this y and the chosen partition. Each plane uses \(O((s/L)^2(L+R^3))=O(s^2/L)\) links. The y support lies within \(C R\) of the specified y. At fixed y and a fixed partition any one link occurs in only a bounded number of patches, loops and runs. The spacing is much larger than the patch radii and each plane borders at most two bands.

### 2. Ordinary estimates on the grid

For analysis in **one** raw field let \(T_x\) be the length-l j transport at a grid vertex x. At both t ends take the comparison lift \(L_x=T_x\). At interior grid vertices take a measurable lift of the projective estimate in SEED71qvh (3), using the same convention for both fields. Write \(\tau_x\) for its closest sign to \(T_x\), with sign \(+1\) at the t ends. For each oriented grid edge \(x x'\) let \(A_{xx'},D_{xx'}\) be the two transverse runs and set
\[
             J_{xx'}=\operatorname{sgn}
              \langle L_x,A_{xx'} L_{x'}D_{xx'}^{-1}\rangle.
\]
Here the subscripted J denotes a comparison, distinct from the extra reading J. At a zero use the first nonzero inner product after multiplying \(L_x\) on the left by the fixed imaginary quaternion basis vectors in order. This tie rule respects sign changes. Mark an edge erroneous if \(J_{xx'}\ne\tau_x\tau_{x'}\).

In each fixed grid any prescribed n edges are all erroneous with probability at most \(p^n\), for a sufficiently small absolute p chosen in advance. This is the ordinary law. To check uniformity in \(l\le w\), take the same \(R=K w\) and L in SEED71qvh §§1–3. The covariance difference is \(O(l/R)\), the error uses \(R^{-1/2}+R^{7/2}/\sqrt\beta\), and the strip bound for k specified failures in one orientation is \(\exp(C l k-c\beta k/(lL))\). These bounds permit the same choices as at width w. The full depth \(2s\) fits the time period \(4s\) with ample room for the free boxes and a common seam. At the two t ends the estimates are exact by construction. No t-end lift from a hidden link is used as an observation.

Fix the dual grid convention of SEED71qvh §4, using separate stubs at boundary edges. With probability at least
\[
                           1-C(s/L)^2 e^{-c h}                     \tag{4}
\]
every simple dual path of length \(n\ge h\) has fewer than \(n/4\) erroneous edges. Indeed the number at length n is at most \(C(s/L)^2 3^n\), and the union over subsets of its edges costs at most \(2^n p^{n/4}\). We need no independence among bands. All comparisons and exceptions are defined separately in a single field. Degenerate measured frames may use a fixed default, counting the vertex as bad.

### 3. Comparing two fields with the same reading

Assume \(\mathcal A\). On G the link arrays match by SEED71qvt (5) with a single prescribed center step and contact-fixing rotations g. Thus on the time-zero row, for every band,
\[
   T_x(V)=s_i\,g_{i,z}\,T_x(U)\,g_{i+l,z}^{-1},\qquad
              \prod_{\rm bands}s_i=-1 .                            \tag{5}
\]
Here \(s_i=-1\) just for the band containing the step. The y and time coordinates are suppressed. All these transports lie in G including the positive j lead, with the two extreme vertices at j coordinates \(0,s\) contacts. At time \(-2s\) the transports are identical by the unaltered D. In the interior of the time-zero row in j, both based loops in §1 are in G. At \(j=0,s\) the rotation is already identity.

Let k be the number of changed links in this y reading J. At an internal band plane call a time-zero station defective if either of the two based loops has a changed input. Else \(g_{i,z}\) commutes with both original holonomies, by (5)'s underlying matching on G. The two imaginary parts are noncollinear almost surely by disjoint links and positive density relative to product Haar. Consequently \(g_{i,z}=\eta_{i,z}\in\{\pm1\}\) at every nondefective station. At the two extreme planes set \(\eta_{i,z}=1\), and at a defective station assign 1 arbitrarily. There are at most \(C k\) defective stations. At two adjacent nondefective stations along z on an internal plane the signs agree if the intervening raw z run is unchanged, since this run is in G. Therefore
\[
        \sum_{\text{planes}}\#\{\text{changes of }\eta_{i,z}
                         \text{ along the time-zero row}\}\le C k . \tag{6}
\]
The use of the common chart rotations in (5) matters. A separate choice of lift signs for every band would not give this conclusion with the required end signs.

In each grid set \(\lambda_x=s_i\eta_{i,z}\eta_{i+l,z}\) at time zero and 1 elsewhere. Thus
\[
          \prod_{\rm bands}\lambda_{(0,z)}=-1\quad\text{for every z}.
\]
Except for \(O(k)\) vertices in the full list of grids, \(L_x(V)=\lambda_x L_x(U)\). Indeed at the inner end only defective stations may invalidate this, at the outer end D fixes it, and elsewhere the lift is identical if its patch inputs agree. Except on a set of at most \(C k\) edges the comparison signs therefore change by exactly \(\lambda_x\lambda_{x'}\). Count all edges incident to exceptional vertices and those with a changed run. All counts use the bounded multiplicities in §1.

In the band grid let
\[
                     r_x=\lambda_x\tau_x(U)\tau_x(V).
\]
It is \(+1\) on the outer row and equals \(\lambda_x\) on the inner row. Every edge changing r is either among the exceptional edges just counted or erroneous in at least one field. Decompose this cut into edge-disjoint simple dual paths between boundary stubs and simple cycles. This is possible because every elementary square has even cut parity. No stub is on the outer row.

We give the counting detail for the inner row. For a fixed column z, its inner value is negative precisely when its straight column to the outer row crosses the cut oddly. A simple dual path with no inner stub contributes odd crossing parity to this column only if it joins the two opposite z sides. Indeed crossings of the column toggle the side of that column on which the dual walk lies. A cycle contributes evenly. For a path with an inner stub, the number of columns to which it can contribute oddly is at most its length. These statements include end columns by drawing a side stub just outside that side of the grid. Hence the number of negative inner vertices is bounded by the sum of lengths of paths with inner stubs and paths connecting the two z sides.

First take \(k=0\). By (6) there are no inner stubs. Some grid must have negative inner sign, by the product condition. This forces a path between the two z sides of length at least \(c s/L\). If (4) holds in both fields with threshold equal to this lower length rounded down, fewer than half its edges could belong to the cut, a contradiction. Take two independent full draws conditional on the actual \((Z,J)\). They have ordinary marginals. By the union of (4) over at most s bands and both fields the chance of opposite signs is at most \(C e^{-cs/L}\), absorbing polynomial factors by (2). It is also exactly \(E[1-E[S\mid Z,J]^2]/2\), proving (3).

For a cheaper enlarged reading at polynomial accuracy one may shorten z to \(n_z=\lceil C_{K_*}\log s\rceil\) grid intervals of length L inside the same middle half, increasing the size requirement in (2) to fit them. The opposite-side path now has length at least \(n_z\). The same bound (4) summed over the bands gives the left side of (3) at most \(s^{-K_*}\). There are \(O(s n_z)\) inputs per plane and \(O(s^2\log s/w)\) in the full list with width w and a possible last remainder. The remaining counting arguments use the original long z range.

### 4. Counting changes

Allow \(k>0\) and take \(h=\lceil C_{K_*}\log s\rceil\). In a band where (4)'s good event holds in both fields, every cut path of length at least h has at least half of its edges exceptional. Thus their total length over all good grids is at most \(C k\) by disjointness in each grid. All paths between opposite z sides have length at least h when \(s/L\ge C'_{K_*}\log s\). Short paths with an inner stub number at most \(C k\) across the bands by (6). Assuming all grids in the partition are good, the inner row count from §3 now gives
\[
               c s/L\ \le\ \sum_{\rm bands}\#\{r_{(0,z)}=-1\}
                          \ \le\ C k h .                           \tag{7}
\]
The first inequality uses the product sign at every z, including assigned signs at defective stations.

Choose y values in the middle half with spacing a fixed large multiple of R, large enough that the transverse readings for different y values are disjoint. There are at least \(c s/R\) such values. The larger free boxes used to prove (4) may overlap between different y choices since we only sum their exception probabilities. Apply (4) to all these y values and every possible j band of length at most w. The list has polynomial size, so the ordinary exception is at most \(s^{-K_*}/2\) for a sufficiently large choice of \(C_{K_*}\). For V pay the same plus \(\eta\) on the entire exception. Consequently with failure probability at most \(\eta+s^{-K_*}\), on \(\mathcal A\) we have (7) simultaneously for every y on the list and every partition with widths at most w. The condition here is \(s/L\ge C'_{K_*}\log s\), which holds on the running family. At \(w=1\), L is fixed, so summing over y proves (1).

In particular each y neighborhood must have changes touching every such partition. There is one qualification to inferring spread in j from this statement. The two extreme j planes belong to every partition. To remove this issue allow the first plane anywhere in \([-w+1,0]\) and the last in \([s,s+w-1]\), still at widths at most w. The proof is unchanged for large s. Every added time-zero extension to the central j path is a P path. Its time-zero vertex rotations are identity, as are those at time-zero stations on added planes. The outer extensions at \(-2s\) are D links. The same estimates and union count apply to the enlarged band list.

For each residue mod w take just the planes of that residue from the last one at or before 0 to the first at or after s. Each of these w partitions has its own disjoint transverse data at the given y. Thus on the same high-probability event the changed count is at least \(c s/(L\log s)\) in **each** such reading. Also in each listed y neighborhood there must be w consecutive j planes with changes in the specified transverse observations. Otherwise the unchanged planes include a first and last one in the allowed end ranges and allow successive gaps at most w. They would give a partition contradicting (7). The plane inputs in §1 can be chosen once for all lengths up to w.

### 5. Quantitative tolerance in (1)

At \(w=1\) the same conclusion (1) holds after counting only links with chord change larger than
\[
                    \delta=\frac{c_*}{\beta+\log s},                \tag{8}
\]
for a sufficiently small constant depending on \(K_*\). The observation equality and sign reversal in \(\mathcal A\) are still exact. Here L and all local frames have **fixed** size. We give the changes to the proof.

First enlarge the ordinary erroneous set used in (4). Include edges with a poorly conditioned interior endpoint frame or with absolute comparison inner product at most \(1/2\). The frame test requires the smaller singular value of the two scaled three-vectors at each of the two planes to exceed a small fixed constant, with the vectors also bounded by a large fixed constant. We can still take p as small as required. Indeed the smooth success test in SEED71qvh §§1–2 can have support where both singular values exceed a positive constant and all vectors lie in a bounded ball in addition to the stated strict error bound. The limiting pair of vectors is independent and nondegenerate almost surely, so choose that threshold first, then the support scale and the regulator thresholds. This gives the same simultaneous vertex bound. With good endpoints and strip chord at most \(1/4\), the signed comparison distance is at most \(1/2\), giving dot product at least \(7/8\). Thus the same degree-four counting proves the enlarged (4).

At interior vertices where every input changes by at most \(\delta\), the scaled three-vectors change by at most \(C\sqrt\beta\,\delta\) for fixed frames by telescoping. On good U inputs this gives a projective lift change of at most \(C'\sqrt\beta\,\delta\) in the same coordinates. Indeed Gram–Schmidt has bounded derivative on a compact neighborhood of these pairs of columns with a positive lower singular value bound. Recovering a quaternion up to sign from a rotation has bounded chord distortion. Select \(\lambda_x\) at such an interior vertex as the nearer sign aligning the two lifts. It need not equal 1. This does not affect the end rows.

For the time-zero stations on each internal plane call a station weak in U if either based loop has imaginary part at distance less than \(1/\beta\) from the line through the other imaginary part. Outside a null set these are lines. Conditional on every link but a private link of the tested loop, its holonomy has density bounded by \(C\beta^{3/2}\) relative to Haar by SEED71 §2. The tube has Haar mass at most \(C/\beta^2\) since the squared norm of two fixed coordinates on the unit three-sphere is uniform on \([0,1]\) by polar coordinates. Either order therefore costs at most \(C/\sqrt\beta\). For any prescribed sequence of stations along z in one plane, disjointness of their loop inputs permits successive conditioning, giving \((C/\sqrt\beta)^n\) for n weak stations, including the two possible orders. Hence except with probability at most \(s^{-K_*}/4\), no such row contains \(h=\lceil C_{K_*}\log s\rceil\) consecutive weak stations, by a union over all listed y values, planes and starts. Enlarge constants in (4) to reserve this probability.

At a nonweak station with both loops unchanged to tolerance on every link, g conjugates each original loop to within \(4\delta\) of itself. For a unit quaternion g the conjugation displacement on an imaginary vector v is \(2|\Im g\times v|\). The two cross-product maps together have least singular value at least \(1/(\sqrt2\beta)\). Indeed its square is bounded below by the squared area of the two vectors divided by the sum of their squared lengths, using the two-dimensional Gram determinant and the two distance tests. Thus g is within \(C\beta\delta\) of a center sign. Along a z segment with every link unchanged to tolerance, the next g is within \(2L\delta\) of a conjugate of the previous one by the original transport, by (5)'s chart matching.

In each time-zero row remove the stations with an above-tolerance loop input and cut segments with an above-tolerance z input. This makes at most \(C k\) removals or cuts over the planes of this y reading, using the new count k. In a remaining chain of at least h stations the estimates just proved keep every rotation within
\[
                         C\beta\delta+2L h\delta
\]
of a center sign. For small enough \(c_*\) this is below \(1/100\), and the nearest sign is constant on the chain by the adjacent transport comparison. On shorter chains assign a constant arbitrarily. Also assign signs arbitrarily at removed stations. Since the original rows are longer than h, there are \(O(k)\) short chains and \(O(kh)\) affected vertices. There are still only \(O(k)\) sign transitions as in (6). The two extreme signs remain fixed.

Use these assignments in the time-zero formula for \(\lambda_x\). The signs still telescope. Away from the \(O(kh)\) affected vertices the inner lifts now agree to within \(2/100\) after multiplying by \(\lambda_x\). The outer lifts agree exactly. At interior vertices use the nearer signs above, with arbitrary signs at the other vertices. Edges incident to poorly conditioned frames are already paid for by the enlarged erroneous sets. Excluding those sets and \(O(kh)\) exceptional edges, the comparison signs still change by \(\lambda_x\lambda_{x'}\). Indeed the runs change by at most \(2L\delta\) each, and the two lift errors and both run errors sum to less than \(1/2\). Every long cut path still costs at least half its length in exceptional edges. Their summed length is now \(O(kh)\). Short paths with an inner stub number only \(O(k)\) by the transition count, so their summed length is also \(O(kh)\). This proves (7) at the new threshold. The same union over the single-field exceptions, with one TV cost for V, proves (1) with (8).

## Not done / not checked

**GAP:** This estimates success for moves that leave transverse data in place. It does not control a simultaneous change of longitudinal and transverse variables on the required support. The proof of (3) enlarges the terminal reading and gives no lower or upper decay rate for the original sign predictor. No continuum conclusion follows.

## Resume here

For a constructive comparison, allow changes in both kinds of links and pay their output TV or marginal entropy under the original law. Preserving a sequence of closely spaced transverse planes through the comparison region is incompatible with such a move at high success.
