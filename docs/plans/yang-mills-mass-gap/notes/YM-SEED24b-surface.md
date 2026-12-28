# YM-SEED24b. A physical-width bound on the low Wilson harmonics with the actual force

## Result

Take the ordinary periodic four-dimensional SU(2) Wilson law and the actual prediction of SEED24 (2). Fix **any** deterministic order on J. For S we give an order, chosen before the field is seen, for which the integrated low-degree projections obey
\[
 \begin{split}
 L&=\left\lfloor\min\left(d/8,\sqrt{s},
                        \sqrt{\beta}\right)\right\rfloor,
 \qquad \beta\ge1,\\
 V&=[|H|^2],\qquad n=\#\{\text{raw links of S}\},\qquad
 \epsilon=(r+1)^2/\sqrt L .
 \end{split}
\]
\[
 \boxed{\displaystyle
 \frac{1}{n}\sum_{e=1}^n\sum_j M^{\rm w}_{je}(r)
                  \le C\min(1,\sqrt{\epsilon})\, V.}               \tag{1}
\]
Here \(M^{\rm w}_{je}(r)\) is the squared projected **directional** prediction before dividing by the incoming increment. The degree r uses the density-weighted test of SEED23b (7). We assume L sufficiently large. All constants are absolute. The same bound holds in expectation for the random order in §4. In particular when d is proportional to s on the growing-coupling family, the left side is \(o(V)\) for \(r=o(L^{1/4})\), using the displayed inequality also at \(V=0\). One deterministic order gives (1) simultaneously for all degrees.

The proof uses local Wilson energy bounds even with arbitrary exterior pins. Inside a surface patch it charges the best completion of the already observed tangential links. The comparison of the available choices of the next chord comes **before** observing that chord. This permits a martingale sum over the inputs without a bound on the concentration of the earlier Poisson field.

Equation (1) controls the mean over the output list. The statistic has different weights from the normalized matrix in SEED23b (15). The factor n, the change of weights, the higher degrees and the possible concentration of the signal in a small fraction of links remain important. SEED24 (1) also illustrates the limitation of projecting in this particular basis.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED19, SEED20b and SEED23b. Same-family collaborators contributed the random gauge construction, the energy comparison, the low-mode cap inequality, the dyadic strip order and checks on the conditional martingale. Paper only. All logs are natural.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED6-signed SEED19-field SEED20b-swaps SEED23b-modes SEED24-angular
do
    git show 1b484c674:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Geometry and a gauge bound on a three-dimensional box

Use positive links and \(c(U)=1-\operatorname{ReTr}(U)/2=|U-1|^2/2\) in unit quaternion coordinates. Put \(c_f=c(U_f)\). The density relative to probability Haar is proportional to \(\exp(-\beta\sum_f c_f)\). For products, chord distance between two products is at most the sum of chord distances of the corresponding factors by left and right invariance.

Consider a three-dimensional cubical vertex grid of side m up to absolute constant factors. Denote its total plaquette cost by E. For any configuration, some vertex gauge gives
\[
             \sum_{\rm edges} c(U_e^{\rm gauged})
              \le C\left(m+\sqrt{m^3 E}\right).                     \tag{2}
\]
Only the three-dimensional edges of the given grid enter. No smooth extension to four dimensions is used.

Here is a proof. First give an upper bound \(C(m^3/k^2+k^2 E)\) for integers \(1\le k\le c_*m\) with \(c_*>0\) fixed small. Give each root vertex r an independent standard Gaussian four-vector \(\xi_r\). For a site x let \(a_x(r)\) be the nonnegative tent
\(\prod_{i=1}^3(1-|r_i-x_i|/k)_+\)
normalized in the counting \(\ell^2\) norm over the grid. The original norm is between absolute multiples of \(k^{3/2}\), also at corners, by restricting to half-widths pointing into the grid. Hence \(a_x(r)^2\le C k^{-3}\), and for adjacent \(x,y\), \(\|a_x-a_y\|_2^2\le C/k^2\) by the pointwise difference of unnormalized tents and normalization.

Write \(U_{xy}\) for transport from y to x, so the frame change is \(g_x^{-1}U_{xy}g_y\). Let \(P_{xr}\) transport a vector from r to x by moving first along axis 1, then 2, then 3. Set
\[
       W_x=\sum_r a_x(r) P_{xr}\xi_r,\qquad g_x=W_x/|W_x| .
\]
Each \(W_x\) is standard Gaussian since the quaternion multipliers are orthogonal, so the normalization is defined almost surely. For \(\Delta=W_x-U_{xy}W_y\), joint Gaussianity gives \(\Delta=M W_x+\zeta\) with independent centered residual. Thus
\[
 E_\xi\frac{|\Delta|^2}{|W_x|^2}
       =\tfrac14\|M\|_{\rm HS}^2+\tfrac12 E_\xi|\zeta|^2
       \le\tfrac12 E_\xi|\Delta|^2 .
\]
The inverse second moment of a standard four-vector is \(1/2\) by radial integration. Normalizing increases the distance to at most \(2|\Delta|/|W_x|\). The sum of expected squared frame errors is consequently bounded by a constant times
\[
          m^3/k^2+\sum_{xy,r} a_y(r)^2
                              |P_{xr}-U_{xy}P_{yr}|^2 .             \tag{3}
\]
The last absolute value is quaternion norm. This follows by expanding the variance of the independent seeds, splitting the change of weight from the change of path, and using that the squared matrix norm of left multiplication is four times the squared quaternion norm.

For a link in direction i, move its unit step back past the later coordinates \(j>i\) in the path. The resulting cancellation or extension on the i axis leaves the canonical path. At most \(2k\) square swaps are needed on the support of \(a_y\). Each costs the chord of its face. After squaring, a factor \(Ck\) multiplies the sum of the face costs. For a fixed \(ij\) face with \(i<j\), the strip fixes the target coordinates before j and the root coordinates after j, up to a fixed unit offset. The remaining four coordinates of the ordered pair (target, root) have \(O(k)\) possibilities each, since both vertices are within \(O(k)\) of the face. Both strip signs have bounded multiplicity. Thus the face contributes at most \(C k\cdot k^4 k^{-3}c_f\) to (3). Averaging proves the claimed gauge bound at fixed k. Choose k of order \((m^3/E)^{1/4}\) clipped to the allowed interval and rounded. At zero E use the largest k, and for \(E\ge m^3\) the trivial edge bound suffices. This proves (2).

### 2. Energy in a four-dimensional box, allowing partial pins in a central plane

Use a vertex box \(V_t=[-t,t]^4\) translated about a chosen lattice site. Assume it fits without wraparound for \(t\le2L\). In \(V_{2L}\) allow prescribed links only in a single central three-dimensional coordinate plane, tangent to that plane. All other prescribed links are outside the box, away from its interior. Let F be the smallest sum of face costs on the planar grid in \(V_{2L}\) among completions of its prescribed planar links. This minimum exists and is measurable in the given links by compactness and continuity. In the absence of planar pins put \(F=0\).

For the true Wilson law with these pins,
\[
 E\!\sum_{f\subset V_L} c_f
        \le C\left(L^2+L^4/\beta
                                +\sqrt{L^3 F}\right).              \tag{4}
\]
The constants are independent of the outside data, the chosen subset of planar edges and their values.

For \(L<m\le 2L\) fix all links except those incident to a strictly interior vertex of \(V_m\), always keeping the prescribed links fixed. Every face touching a remaining free link lies wholly inside \(V_m\). All fixed edges in the box are on the boundary or prescribed in the plane. Let \(E_{\rm sh}\) be the total cost of the faces lying in the boundary facets, counting a face at most a constant number of times. Apply (2) to each of the eight boundary facets and to the planar minimizing completion in \(V_{2L}\). Use these frames on their respective vertices, resolving any conflict arbitrarily among the frames offered there. Intersections of the boundary facets, and intersections of the central plane with the boundary, contain \(O(L^2)\) vertices. Edges touching those vertices cost at most two apiece. Extend the chosen frames arbitrarily at other vertices. The sum of the resulting fixed edge costs inside \(V_m\) is bounded by
\[
                C\left(L^2+\sqrt{L^3 E_{\rm sh}}+\sqrt{L^3 F}\right).
\]
Changing variables on the free links into these frames preserves Haar. The fixed edge values in the new frames are only a description of the same conditional integral.

We detail the entropy comparison to avoid a logarithmic factor on the volume term. Split the box at the central plane into two prisms. Regarding the tangent links of the central plane as given for a moment, the boundary edges of each prism are fixed. In each half choose all normal stems from the splitting plane through the penultimate layer at strictly interior transverse coordinates. There is one stem per strictly interior vertex. Write a for the remaining number of free edges in the two halves together, excluding the splitting plane itself.

Each of these a edges can be introduced by a fresh square as in SEED6 §6. Start with all stems and prescribed boundary edges. Fill tangent links in successive interior layers by squares with the preceding layer, including those links reaching a lateral wall. The verticals needed there are stems or fixed side edges. The final normal links into the far boundary at interior transverse positions are added in increasing distance from the transverse rim. The neighboring parallel link toward the rim and both transverse edges are then known. Reverse orientations as needed in the lower prism. This gives a distinct face for each of the a edges.

Write \(\mathcal U\) for the sum of all internal face costs in \(V_m\). For the actual conditional law \(\mu\), relative entropy to product Haar on the free links satisfies
\[
 D_{\rm KL}(\mu\|\mathrm{Haar})\ge
    -(\beta/2) E_\mu\mathcal U-a\log J(\beta/2),\qquad
 J(t)=\int e^{-t c(U)}dU .
\]
Indeed the product of \(e^{-\beta c_f/2}/J(\beta/2)\) on the fresh squares integrates to one by reverse integration, for every value of the stems and plane edges. Use its log as the entropy test, then enlarge the cost to \(\mathcal U\). By radial integration \(J(\beta/2)\le C\beta^{-3/2}\) for \(\beta\ge1\), since \(1-\cos t\ge2t^2/\pi^2\) on \([0,\pi]\).

For a trial law first set the stems equal to the identity in the chosen frames. Give all other free links, including the unpinned plane edges, independent uniform laws on angular balls of radius \(\beta^{-1/2}\) about the identity. Randomize both prism interiors by independent Haar site gauges fixing their boundaries. This gives independent Haar stems by triangular inversion along the normal chains. Conditional on them the other free links are still independent caps up to fixed isometries. Thus the resulting trial is absolutely continuous and its relative entropy is at most
\[
            (3/2)a\log\beta+C(L^4+L^3\log(2\beta)).
\]
The plane costs only \(O(L^3)\) caps. The trial mean of \(\mathcal U\) is at most \(C L^4/\beta\) plus a constant times the fixed edge cost, since before randomization each face costs at most four times the sum on its edges and each edge enters at most six faces.

The true conditional law minimizes the mean of \(\mathcal U\) plus relative entropy divided by \(\beta\), by nonnegativity of relative entropy to that law. The fixed internal faces can be included on both sides. Cancel \((3/2)a\log\beta\) using the preceding two entropy bounds. One half of the actual mean remains on the left. The plane term \(L^3\log(2\beta)/\beta\) is at most \(C L^3/\sqrt\beta\le C(L^2+L^4/\beta)\) for any \(\beta\ge1\). Thus the actual mean is bounded by
\(C(L^2+L^4/\beta+\sqrt{L^3 E_{\rm sh}}+\sqrt{L^3 F})\).

To remove the unknown outer boundary expense let
\[
   r_p=2L-\lfloor 2^{-p} L\rfloor,\quad
   e_p=E\sum_{f\subset V_{r_p}} c_f,\quad
   B=L^2+L^4/\beta+\sqrt{L^3 F}.
\]
Take \(p<P=\lfloor\log_2 L\rfloor-1\). Among \(r_p<m\le r_{p+1}\) there are at least \(c\,2^{-p}L\) choices. Their boundary face sums together cost at most \(C e_{p+1}\) in expectation since a boundary face fixes its outer radius. Use a deterministic m minimizing the expected shell cost and integrate the preceding conditional bound. Jensen gives
\[
       e_p\le C B+C\sqrt{L^3 e_{p+1}/(2^{-p}L)} .
\]
Since \(B\ge L^2\), \(x_p=\max(1,e_p/B)\) satisfies
\(\log x_p\le C+(p/2)\log 2+\tfrac12\log x_{p+1}\).
The sum of \((1+p)2^{-p}\) is finite and \(x_P\le C L^2\) by face count. Thus \(x_0\le C'\), proving (4). This step is essential because prescribing an arbitrary outer frame directly could cost order \(L^3\).

### 3. Two applications to the same skin

Use \(s,\beta,d,L\) as in (1). In particular \(L^4/\beta\le L^2\). The S cube side is between s and \(3s\). On each facet take a central tangential grid leaving a margin \(6L\) from every rim. Choose centers on that facet with spacing L in its three coordinates to cover this grid and its faces by \(V_L\)'s. Centers may extend up to L beyond the central grid. All \(V_{2L}\)'s still meet just this facet, have bounded overlap, and miss the J and R links by the distance assumption. There are at most \(C s^3/L^3\) boxes. Rounding or a final center at the far edge of an interval changes only the constant. Put \(A_{\rm surf}\) equal to the total cost of the tangential faces of all the central grids.

At the first application condition on \(\mathcal E,J\) with **no S readings**. The exterior history is screened by the full pins. On each chosen box (4) applies with zero F, so
\[
 E[A_{\rm surf}\mid\mathcal E,J]\le C s^3/L .
\]
The same bound holds for the sum over all the planar grids of the larger \(V_{2L}\)'s used to define F. For this assertion one can first choose the centers strictly within the central grids by including end centers, so each expanded grid has rim distance at least \(4L\), and cover it by a bounded number of \(V_L\)'s with centers on the expanded grid. The new \(V_{2L}\)'s also miss the rims and J.

For the second application let P be any fixed prefix of S containing only tangential edges in the central grids. Let \(F_P\) be the sum of the minima F for the original comparison boxes with these pins, using only the prescribed edges in each planar grid. The actual realization of S is a candidate completion. Thus
\[
 \begin{split}
 E[F_P\mid\mathcal E,J]&\le C s^3/L,\\
 E[A_{\rm surf}\mid\mathcal E,J,P]
           &\le C(s^3/L+s^{3/2}\sqrt{F_P})=:B(P).                  \tag{5}
 \end{split}
\]
Use (4) and Cauchy on the sum of the square roots for the second line. The notation P includes the revealed values when used for conditioning. Importantly, \(B(P)\) is independent of the J values once the prefix is given. In particular
\[
                  [\,|H|^2 B(P)\,]\le C s^3 L^{-1/2} V             \tag{6}
\]
since \(H\) is known given \(\mathcal E,J\). This argument uses actual completions to pay for the partial pins. It would be invalid to put \(F_P=0\) in the second application.

### 4. A legal order with many choices at each reveal

On each central grid use three tangential axes 1,2,3 locally. Read all lines in direction 1 first, in path order. These are disjoint trees with zero prediction by SEED24 §1. Next read the transverse edges in the plane of first coordinate 0, taking the grid corner as the origin. This costs \(O(s^2)\) output positions. For successive decreasing powers of two q process a stage of all transverse edges at heights \((2i+1)q\) inside the grids, \(i\ge0\). The plane of height \(2iq\) is already complete since it is zero or divisible by a larger power of two. Each stage has at most \(C n/q\) edges, with \(n\asymp s^3\). Within a stage use the deterministic selection of §5, or a uniform random permutation independent of the field. Afterwards expose the remaining links in any order.

The exposed central grids contain only tangential links. For the remaining links set aside all rim anchors, which number \(O(s^2)\). Off the rims a positive outgoing normal ends at a leaf. An inward normal from a negative facet reaches a vertex with a single surface attachment except when at least two of its coordinates are one unit inside lower facets. There are \(O(s^2)\) such exceptional endpoints. All other normal attachments give zero, since these vertices are disjoint from J and R. Thus the total number of potentially nonzero positions outside the dyadic stages, including the height-zero charge, is at most
\[
                        C s^2 L .                                  \tag{7}
\]
Indeed the omitted tangential strips have width \(O(L)\).

At a prefix P in a stage q, every remaining transverse edge e of the stage closes a rectangle \(w_e\) of width one and height q along two known lines and the previously completed plane below it. At fixed P the map \(z_e\mapsto w_e\) is a Haar isometry preserving spherical degrees. Write \(c_e=c(w_e)\). Each rectangle costs at most q times its sum of face costs by telescoping after transport and applying Cauchy. Different rectangles in this stage use disjoint **faces**, even when they share edges. The strips based on different transverse edges have distinct locations or directions, and the intervals of heights at successive odd multiples of q do not overlap. Thus for any subset I of available edges in this stage,
\[
                   \sum_{e\in I} c_e\le q A_{\rm surf}.             \tag{8}
\]

### 5. Averaging the choice before changing the prefix

With P fixed as a list of positions, keep its values in the joint law. For the candidate next output e the input increment is the same for **every** remaining e in the stage,
\[
 A_j=E[H\mid\mathcal E,P,u_{\le j}]-E[H\mid\mathcal E,P,u_{<j}] .
\]
It is measurable given \(\mathcal E,P,J\). For every nonnegative function W of \(\mathcal E,P\), conditional orthogonality gives
\[
 \sum_j [W|A_j|^2]=
        [W|H-E[H\mid\mathcal E,P]|^2]\le[W|H|^2] .                 \tag{9}
\]
This includes the original time, noise and conditional variance factor in the bracket. All estimates for nonnegative costs pass to infinite observation time.

If k chords remain in this stage, set \(b_e=\sum_j[|A_j|^2 c_e]\). From (8), conditional expectation given \(\mathcal E,P,J\), (5) and (9) with \(W=B(P)\), we get
\[
       \frac1k\sum_{e\ {\rm remaining}} b_e
          \le\frac{C q}{k}\,[B(P)|H|^2]
          \le C q\frac{n}{k\sqrt L}\,V .                          \tag{10}
\]
In particular there is no assumption of independence between the force and the observed S links. Conditioning on all of J in (5) was used for this estimate only. The prediction still conditions on the exact earlier input prefix.

At one candidate crossing, put \(T=E[A_j\mid\mathcal E,P,u_{<j},z_e]\) and let p be the true fresh link density given \(\mathcal E,P,u_{<j}\). Write \(M_{je}^{\rm w}(r)\) for its integrated price if e is next. For \(0<t\le1\), the region \(c_e\le t\) has Haar measure at most \(C t^{3/2}\) at fixed prefix, by the three-dimensional cap bound in the loop frame. On this region the squared Haar projection of \(\sqrt p\,T\) restricted to the cap is at most \(C d_r t^{3/2}\) times its full squared norm by SEED24 (10), first line, and Cauchy. On the complement use contraction of the projection, conditional Jensen and \(1_{\{c_e>t\}}\le c_e/t\). Squaring the sum and then using (9) gives
\[
          \sum_j M_{je}^{\rm w}(r)
                      \le C d_r t^{3/2} V+2 b_e/t .                 \tag{11}
\]
There is also the trivial bound V from conditional projection for every e, including the last stage.

Choose the next edge minimizing the integrated \(b_e\), breaking ties in a fixed order. This uses only the law and the preceding list of positions. Its cost is at most the average in (10). Alternatively the same bound holds in expectation for a uniform choice, since that choice is independent of the actual field. With \(u=C q n/(k\sqrt L)\), take \(t=(u/d_r)^{2/5}\) when at most one, otherwise use the trivial bound. The price is at most \(C V d_r^{2/5}u^{3/5}\). This holds for every preceding order, integrating all the values under the original Wilson law. The minimizing choice does not depend on r.

Sum over k within the stage using \(\sum_{k\le Cn/q}k^{-3/5}\le C(n/q)^{2/5}\). Use \(d_r\le C(r+1)^3\) and also the trivial bound per entry of the output list. After division by n the stage costs at most
\[
                  C V\min(1/q,\epsilon^{3/5}q^{1/5}).             \tag{12}
\]
For \(\epsilon<1\), sum over dyadic q below \(\epsilon^{-1/2}\) using the growing term, and above using the decreasing term. The sum costs at most \(C V\sqrt{\epsilon}\). The remaining expense (7) after normalization is \(O(VL/s)\), which fits since \(L/s\le1/L\). For \(\epsilon\ge1\) use the trivial bound. This proves (1) for the deterministic order and in expectation for the random version.

### 6. What the normalization permits

In the notation of SEED20b let \(a_{je}=[|A_j|^2]\) at each actual crossing and \(r^{\rm w}_{je}\) be the square root of the retained directional ratio, zero if \(a_{je}=0\). Then (1) reads
\[
      \sum_{j,e} a_{je}(r^{\rm w}_{je})^2
                    \le C n\min(1,\sqrt{\epsilon}) V .             \tag{13}
\]
One reason for giving this precise weighting is the distinction between many small movements and a few large ones. For independent fair bits \(u_j\), take \(z_j=u_j\) and \(H=u_1\) in a two-list probability experiment. The only active output transfer is the first matched pair for identical orders. The analog of the left side of (13) is V. Its average per output tends to zero, yet the prediction of H is exact. Independent small bit flips keep strictly positive joint probabilities and an order-one predicted fraction. This control concerns the normalization alone. It makes no claim about Wilson. SEED24 (1) gives a separate Wilson reason a small density-weighted low-mode projection can occur.

## Not done / not checked

**GAP:** At fixed physical width \(d\asymp s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) the result is an averaged, unnormalized bound for growing low degree. It does not give the normalized operator estimate in SEED23b (12), or the summed excess (15) with the incoming \(V/W_h\). The degrees in the assured small range can be much smaller than those needed by SEED23b (13). Keep the cutoff at fixed issued outer index followed by the prescribed outer returns. No continuum gap follows.

## Resume here

Test polynomial moments of the fresh loops in this same order, with the true conditional Gram matrices. The cap in (11) helps only for the density-weighted projection. A bound on a Gram-normalized response has to control the correlation inside the cap as well.
