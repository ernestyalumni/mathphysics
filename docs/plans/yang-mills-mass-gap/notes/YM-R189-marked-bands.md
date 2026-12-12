# YM-R189 | Conditional decay through bands with deterministic labels

## Result

Use the periodic four-dimensional fundamental \(SU(2)\) Wilson law. Surround one spatial slice by two bands of \(q\) slabs each. Observe only a fixed discrete mesh of the wall links and quantized low spatial modes of the incoming caps in those slabs. The observations are deterministic functions of the path. The common and residual marks used in the proof are **not observed**.

At coupling \(t\) sufficiently large the mean conditional total variation between the inner and outer regions and their product is at most
\[
                    2n(Ct^{-1/20})^q ,
\]
where \(n\) is the number of spatial cells per layer. The conditional mutual information is at most \(48tV\) times that bound for \(V\) spatial sites. This estimate includes the effect of sharing the observed labels across the two conditional copies used in the proof.

For \(m=LM\) even, spatial periods \(2m\) and \(t/\log M\to a>0\), one may obtain absolute error \(O(M^{-D})\) for any fixed \(D>0\) with \(q=O_D(\log M/\log t)\). The two opposite collections of deterministic labels give equivalent small-information tests after changing the fixed length. We have no small total bound on the information carried by the labels themselves.

## Labels

**conjectured**. Paper argument developed with a parallel Codex investigation. We use the joint price moment of YM-R177, the short Dirichlet comparison of YM-R183, and the common part of YM-R186. The physical comparison uses YM-R13, YM-R134L, YM-R165 and YM-R177. No measurement or formal verification.

## Evidence

### 1. Geometry, variables and labels

The reference measure is product probability Haar on positive links. Each elementary face has price \(c_p=1-\operatorname{Re}U_p\) in unit quaternions, counted once. Use large \(t\) and put
\[
   \ell=\lfloor t^{1/40}/2\rfloor,\quad R=2\ell,\quad
   h=\lceil R^{1/4}(\log t)^{3/4}\rceil,\quad
                    N=R^3(h+1),\quad s=N\log t/t .                 \tag{1}
\]
In particular \(2\le h\le R\) eventually. For spatial periods \(N_j\ge2\ell\), divide each coordinate circle into \(\lfloor N_j/\ell\rfloor\) intervals, distributing the leftover steps among them. Each cell has side lengths in \([\ell,R]\). Let \(V=\prod N_j\) be the spatial volume and \(n=\prod\lfloor N_j/\ell\rfloor\) the number of spatial cells. Thus \(n=O(V/R^3)\). Use the same planes throughout time. A spatial vertex on any of the planes is a wall vertex.

Take the time circle of integer period \(m\), choose \(q\ge1\) with \(m\ge2(1+qh)+2\), and measure time relative to zero. The two bands run from \(1\) to \(1+qh\) and from \(-1\) to \(-1-qh\), respectively. Orient them both away from zero, using inverse temporal links on the second band. In each band the seam layers are at oriented distances \(0,h,\ldots,qh\) from the inner end. A block is one spatial cell in one slab between consecutive seam layers. The inner region \(A\) consists of the complete slices and time steps on the short arc from \(-1\) to \(1\) through zero. The outer region \(B\) is the analogous complete complementary arc between the far ends of the two bands, avoiding zero. In particular \(A,B\) include the respective full end slices but do not share any raw variable.

Keep the following coordinates for the intermediate calculation.

* On a seam layer keep every spatial edge. Group all the nonwall edges of a given cell into **one vector**. Here a nonwall edge is one with at least one strictly interior endpoint. It belongs to exactly one cell.
* At every spatial layer of each band keep the wall edges, those with both endpoints on the walls. On every temporal step keep the links at wall vertices. Each wall link has its own coordinate, used just once even at intersections.
* Keep all variables of \(A,B\), identifying the corresponding end-layer coordinates with the ones in those regions.

Integrate out the remaining band variables. Each face of a closed block is a spatial face at some layer or a temporal face within its time interval. Give each face in the bands to one of its incident blocks, by any fixed rule. This includes the spatial faces at band ends. An interior variable that is integrated out occurs only in its own block. A shared face between spatial cells uses only wall links. A shared spatial face at a time seam uses only the spatial links of that seam layer, an end of each adjacent time block. The unnormalized marginal density is therefore
\[
         L_A(A)L_B(B)\prod_I L_I(w_I,a_I,b_I),                    \tag{2}
\]
where \(I\) ranges over the \(2nq\) blocks, \(a_I,b_I\) are the incoming and outgoing nonwall vectors, and \(w_I\) is the list of wall links on that block. The factor \(L_I\) integrates all its assigned prices with the Wilson weight. The exterior factors contain precisely the faces outside the bands. Overlaps in the argument lists cause no extra integration. We allow a wall link as an argument of every block containing it, whether or not its price was assigned there.

The observed label \(\Lambda\) consists of the following data.

1. Give every wall link in either band one quaternion mesh label as in YM-R186. Use dyadic intervals of length \(2^{-b_0}\) in the four real components, \(b_0=\lceil4\log_2 t\rceil\), with fixed ties. Use a fixed unit representative of each nonempty cell, consistent at shared links. Denote the representative wall by \(\bar w\).
2. In each block label its **incoming** nonwall vector \(a_I\) by the cap tag of YM-R183 at the representative wall of that block. This uses the wall frames, the interior rooted trees and the cutoff logarithms of YM-R183. Project to the divergence-free spatial edge space of the relative cube, and quantize to width \(t^{-4}\) on curl-square modes satisfying \(\sqrt\lambda\le C_0\log t/h\) for sufficiently large fixed \(C_0\). Quantization has a fixed tie rule.

These observations use no temporal data outside the specified bands. In particular the central slice at zero is unobserved. After specifying a possible label value, its event is a product constraint on the retained coordinates. The wall bins are individual constraints and every cap tag becomes a constraint on its incoming vector alone, since the frames for that tag use the **fixed representative wall**. Retaining the entire vector as a unit matters. A tag need not factor over its individual links. At the two ends some such constraints fall on \(A\) or \(B\). This causes no problem as the two lists are disjoint.

### 2. Nonnegative auxiliary marks

We recall the argument for a single slab. Write \(L=L_I(w,a,b)\) and \(L^0=L_I(\bar w,a,b)\). The price difference from wall replacement is bounded by \(C N 2^{-b_0}\) before multiplication by \(t\), since the trace price is Lipschitz in each unit quaternion and there are \(O(N)\) faces. Hence
\[
         e^{-\delta_t}L^0\le L\le e^{\delta_t}L^0,\qquad
              \delta_t=CtN2^{-b_0}=o(t^{-1/20}).                  \tag{3}
\]
The same comparison applies to the full set of faces of a block including any shared faces. We will use full prices to decide when an actual path witnesses a bound. The density itself still uses the assigned prices in (2).

At the fixed representative wall and closed incoming tag cell, project the set of paths of full price at most \(s\) onto the two ends, giving compact sets \(E_*,B_*\) respectively. Use the closures of the fixed quantization bins here, as in YM-R183. That note proves a uniform comparison on the entire product of the projections for a slab of height (1). For \(a,a'\in E_*\), \(b,b'\in B_*\),
\[
     L^0(a,b)L^0(a',b')\le e^\eta L^0(a,b')L^0(a',b),\qquad
                               \eta=C_* t^{-1/20}.                 \tag{4}
\]
Indeed YM-R183 (8) uses one cap tag at the incoming end only. At fixed wall, any faces omitted from a block because of the assignment rule are wall factors or individual end factors. All cancel in (4). This is the only Dirichlet slab comparison used below.

For completeness, let \(p_*(b)\) be the normalized Haar density obtained from
\(\mathbf1_{B_*}(b)\max_{a'\in E_*}L^0(a',b)\).
Set the common term to zero if the set is empty or the integral vanishes. Otherwise maximize (4) over \(a'\) with \(b,b'\) exchanged as needed and integrate over \(b'\in B_*\), as in YM-R186. The result on the admissible product is
\[
             e^{-\eta} L^0(a,b)\le L^0(a,B_*)p_*(b)
                                      \le e^\eta L^0(a,b).
\]
Here \(L^0(a,B_*)\) is the integral over that set. Thus we may write
\[
       L=G+D,\qquad G=e^{-2\eta}\mathbf1_{E_*}(a)L^0(a,B_*)p_*(b).
                                                                    \tag{5}
\]
By (3), \(0\le G\le e^{-\eta+\delta_t}L\le L\) for large \(t\). For fixed observed labels, \(G\) is a product of two individual end functions. It has **no raw wall argument**. The residual \(D\) may couple both ends and the walls.

Conditional on the path, independently for every block use mark \(0\) with probability \(G/L\) and mark \(1\) with probability \(D/L\). Call mark \(1\) a failure. There are no dyadic refinement labels or eligibility bits in \(\Lambda\). Even the marks remain unobserved. The joint law of retained variables and marks at fixed \(\Lambda\) has density given by (2) with \(G_I\) or \(D_I\) in place of \(L_I\) as prescribed by the marks, times the label indicators and a common normalization. This follows since the mark probabilities depend only on retained coordinates. The actual law is recovered on summing the marks.

If the underlying full block price is at most \(s/2\), the path with representative wall has price at most \(s\) by (3) and its unmultiplied counterpart. It witnesses \(a\in E_*, b\in B_*\). Hence \(G/L\ge e^{-3\eta-\delta_t}\). In particular \(1-G/L\le3\eta+\delta_t\le4\eta\) for sufficiently large \(t\) in the positive-normalizer case. When \(E_*\ne\varnothing\) but the normalizer of \(p_*\) is zero, \(B_*\) is Haar null by positivity. Such witnesses form a null event because the retained variables have a density and there are only finitely many tag and mesh choices. In summary, for \(H_I\) the event that the block's full price exceeds \(s/2\),
\[
               \Pr(F_I=1\mid\text{path})\le C\eta+\mathbf1_{H_I}
                                   \quad\text{almost surely}.      \tag{6}
\]
Here \(F_I\) denotes the failure mark. The witness events in (6) are not imposed as constraints on the marked law.

### 3. Dependence through the shared observations

For any fixed set of \(k\) distinct blocks, the joint probability of their high-price events obeys
\[
                 \Pr\left(\bigcap_I H_I\right)
                          \le e^{-c k N\log t}=:p^k .             \tag{7}
\]
Indeed the union of their full cylinder faces contains at most \(C kN\) distinct faces. At most eight blocks use any one face, allowing both spatial intersections and time seams. Thus the total price of the distinct faces exceeds \(k s/16\) on the event in (7). YM-R177 (1) gives \(\mathbb E\exp[(t/2)\sum_{p'\in D'}c_{p'}]\le e^{C|D'|}\) on any set \(D'\) of distinct faces. It follows by softening the four-cells incident to those faces, applying trace Hölder and the total Wilson moment. Exponential Markov proves (7). Expanding the product of the bounds (6) and using the independent draws at fixed path yields
\[
                    \Pr(F_I=1\text{ for all selected }I)
                                   \le(C\eta+p)^k.                \tag{8}
\]

Draw \(\Lambda\) with its true law. Given \(\Lambda\), draw two independent complete paths with that label and independent private marks in the two copies. Each single copy has the original marginal after averaging the label. Write \(\mathcal U\) for the set of blocks failing in at least one copy. For any prescribed set \(S\) of \(k\) blocks,
\[
                 \Pr(S\subseteq\mathcal U)
                                \le (2\sqrt{C\eta+p})^k.           \tag{9}
\]
To see this, for \(J\subseteq S\) let \(p_J(\Lambda)\) be the probability of failures throughout \(J\) for one copy, conditional on the label. Forcing \(J\) in the first copy and \(S\setminus J\) in the second has probability \(\mathbb E[p_Jp_{S\setminus J}]\le\sqrt{\mathbb E p_J\,\mathbb E p_{S\setminus J}}\) by Cauchy–Schwarz and \(0\le p_J\le1\). Sum over \(J\) and use (8). No uniform estimate conditional on a label has been assumed.

There is a useful sharpening here. Apply the same shared-label argument to (7) alone. For the union of the two high-price sets, the bound for any prescribed \(k\) blocks is \((2\sqrt p)^k\). At fixed paths the marks are independent across blocks. A union failure at one block has conditional probability at most \(2C\eta\) plus the indicator of that union high-price event. Expand the resulting product and use the just-proved bound on every subset. This proves
\[
                \Pr(S\subseteq\mathcal U)
                       \le (2C\eta+2\sqrt p)^k\le (C't^{-1/20})^k.  \tag{10}
\]
Thus sharing the tags need not square-root the main power of \(t\). We will use (10), though (9) already suffices with a larger band depth.

### 4. Switching two marked copies

We now work with just the retained coordinates and marks, integrating out everything else. Fix a common label \(\lambda\) of positive probability. The two copies have the same unary label constraints.

Build a finite graph with one vertex for \(A\) and one for \(B\). Each remaining nonwall seam vector is a vertex, and each remaining raw wall link is a vertex. A coordinate already included in \(A\) or \(B\) uses that entire region's vertex. For every block in \(\mathcal U\) join all its vertices, namely the two end vectors and its wall links. Equivalently use one hyperedge containing them all. Blocks outside \(\mathcal U\) impose only unary factors by (5). The lists used for the graph can include more coordinates than the actual nonconstant arguments of the block factors.

When the \(A\) and \(B\) vertices are disconnected, interchange the two copies at all vertices in the component of \(A\). For each union-failed block incident to that component also exchange its two marks. All vertices of every such block are in the component. Leave the two copies unchanged if the regions are connected.

This transformation preserves the conditional two-copy probability.

* The union of failures is unchanged, so the component and the exchange set do not change on applying it twice. For fixed marks the raw coordinate exchange preserves product Haar. The discrete mark transformation is a bijection by the same involution.
* Each cap constraint is on one whole vector at fixed representative walls. Each raw wall link is exchanged only with a coordinate carrying the same mesh label. All label events are preserved, including where a wall touches several blocks.
* On every union-failed block all its coordinates and marks are either exchanged together or left in place. Thus the product of its two densities is unchanged. On a block successful in both copies the two end factors are unary, so even exchanging only one end is allowed. There is no dependence on the raw wall values in those success factors.
* Both region densities are preserved in the product, since each region is a single vertex. The argument works even if the two fields on a seam have different continuous values within the same tag. It requires no redraw of a raw value from a point mass.

Let \(\Delta(\lambda)\) be the total variation distance of the conditional joint law of \(A,B\) to the product of their conditional marginals, with total variation normalized as half the \(L^1\) distance. The first copy after the involution has the conditional joint law. The original second \(A\) and first \(B\) have the product law by conditional independence of the copies. They coincide with the first pair after switching whenever the two vertices are disconnected. This coupling proves
\[
          \Delta(\lambda)
             \le \Pr(A\text{ connected to }B\mid\Lambda=\lambda).  \tag{11}
\]

A connecting path must cross one entire band. More precisely choose a simple path in the incidence graph using block nodes for the hyperedges. No internal step can reuse either region vertex. A path then stays within one of the two bands. Its first block is in the innermost slab, its last block in the outermost slab. Successive block nodes share a coordinate outside \(A,B\), so their closed cells meet and their slab indices differ by at most one. There must be at least \(q\) distinct failed-union blocks. Each step between these block nodes has at most \(3^4\) choices, including the possible neighboring cells across a periodic seam. The high degree of a region vertex is paid only at the start by \(2n\) choices. Applying (10) to the initial \(q\) distinct blocks and summing over the paths gives
\[
               \mathbb E\Delta(\Lambda)
                     \le 2n\,(C_1 t^{-1/20})^q .                  \tag{12}
\]
The bound can always be truncated at one. It is a statement under the actual label law, not for every prescribed label configuration.

### 5. Conditional relative entropy without a singular reference law

Fix the same label, but now use the original **unmarked** law before integrating any links. Delete the two layers of kinetic plaquettes connecting the spatial slices at \(1,-1\) to their next spatial neighbors in the bands. This deletes \(6V\) prices in total. The remaining Gibbs density factors between \(A\) and all other links. In particular temporal links on the deleted transitions are on the other side. The label events remain product constraints across the cut. The wall bins are separate, and even the very first incoming cap tag is a constraint on \(A\) alone once its representative wall is specified.

Let \(Q_\lambda\) be the normalized law after deletion and conditioning on the label. It is a product across this cut. It need not give uniform densities on the full raw coordinate space. Restoring the deleted plaquettes multiplies its weight by \(w\) in \([e^{-12tV},1]\), before normalization. All positive-probability label values remain possible after deletion by positivity. Using conditional expectations under \(Q_\lambda\), the joint-to-product likelihood ratio for the restored \(A,B\) law at that label is
\[
       \frac{\mathbb E[w\mid A,B]\ \mathbb E[w]}
            {\mathbb E[w\mid A]\ \mathbb E[w\mid B]} .
\]
This identity follows from independence of \(A,B\) in \(Q_\lambda\). Hence its log has absolute value at most \(24tV\) on the common support. For densities \(p,p'\) on that support, the sum of the two directed divergences equals \(\int(p-p')\log(p/p')\). It follows that
\[
             I(A;B\mid\Lambda)
                 \le48tV\,\mathbb E\Delta(\Lambda)
                 \le 96tV n (C_1 t^{-1/20})^q .                  \tag{13}
\]
There is no continuity-of-entropy assumption for a general continuous alphabet. The finite bound comes from the actual plaquette prices and the factorization of the tag constraints. Deterministic bins on coordinates of \(A\) or \(B\) introduce no duplicate continuous coordinate into the comparison.

### 6. Physical sizes and the observations left over

Take \(m=LM\) even, \(N_j=2m\), fixed positive \(L\), and \(t/\log M\to a>0\). For any fixed \(D>0\) choose
\[
                    q=\left\lceil A_D\frac{\log M}{\log t}
                                      \right\rceil,\qquad
                    A_D>25(D+7).                                 \tag{14}
\]
Eventually \(C_1 t^{-1/20}\le t^{-1/25}\). Since \(n\le V=O(M^3)\) and \(qh=o(m)\), both (12) and (13) are \(O(M^{-D})\). This applies also to any observation on the inner region against any observation on the outer region, by conditional data processing.

The deterministic label count must include all \(q\) slabs per band. To see its size, a spatial cell with side lengths \(l_i\) has \(v=\prod_i(l_i-1)\) interior vertices and \(k=\sum_i l_i\prod_{j\ne i}(l_j-1)\) spatial edges touching the interior. Sum over cells to get \(V-\sum v\) wall vertices and \(3V-\sum k\) spatial wall edges per time, both \(O(V/R)\). Use these counts on \(2(qh+1)\) spatial layers and \(2qh\) temporal steps. Each wall link uses \(O(\log t)\) bits. Each of the \(2nq\) cap tags uses \(O((1+R\log t/h)^3\log t)\) bits by YM-R183. These fixed-width fields therefore use at most
\[
          C q V\left(\frac{h\log t}{R}
                     +\frac{(\log t)^4}{h^3}\right)
             =O_D\!\left(V t^{157/160}(\log t)^{3/4}\right)          \tag{15}
\]
bits. At the sizes (1) and (14) even the wall mesh alone at its prescribed fixed widths has this order, by the same exact counts and the lower bounds of order \(V/R\) on wall vertices and edges. This is more than a fixed number of bits per site. The distinction from YM-R186 is that here there is no auxiliary randomness in the record, and the conditional error is small but not asserted to vanish exactly.

### 7. Returning to the opposite-slice test

Take two disjoint copies of the two-band geometry centered at times \(0,m/2\), possible for all sufficiently large \(M\). Write \(X,Y\) for those two complete spatial slices, and \(\Lambda_X,\Lambda_Y\) for their respective deterministic labels. For the first application of (13), \(X\) lies in the inner region and both \(Y,\Lambda_Y\) are functions of the outer region. The reverse inclusion holds on translating by \(m/2\). Put \(\epsilon=96tV n(C_1 t^{-1/20})^q\). We obtain
\[
 \begin{aligned}
 I(X;Y,\Lambda_Y\mid\Lambda_X)&\le\epsilon,\\
 I(Y;X,\Lambda_X\mid\Lambda_Y)&\le\epsilon .
 \end{aligned}
\]
For the true joint law \(P\) on the four variables, let
\(Q=P_{\Lambda_X,\Lambda_Y}P_{X\mid\Lambda_X}P_{Y\mid\Lambda_Y}\).
The divergence \(D(P\Vert Q)\) is \(I(X;\Lambda_Y\mid\Lambda_X)+I(Y;X,\Lambda_X\mid\Lambda_Y)\), so is at most \(2\epsilon\). Equivalently, the information between the two enlarged sides \((X,\Lambda_X)\) and \((Y,\Lambda_Y)\) exceeds \(I(\Lambda_X;\Lambda_Y)\) by at most \(2\epsilon\).

Use the physical transfer \(T\), \(Z_j=\operatorname{Tr}T^j\) and \(S_j=Z_j/\|T\|^j\) at the same spatial sizes. For a two-side law \(p\), write \(k(p)\) for the negative log affinity of two copies with their swap of second sides. For the opposite-slice law with density \(T^{m/2}(x,y)^2/Z_m\), this equals \(K_m=2\log Z_m-\log Z_{2m}\). The affinity increases under separate probability kernels by Cauchy–Schwarz, and \(k(p)\le2I(p)\) by YM-R177 section 4. Under \(Q\) the two slices are reconstructed by separate kernels from the two labels. The squared \(L^2\) distance between square roots of probability densities is bounded by the directed divergence. Apply this to two copies of the true and reconstructed slice laws, whose divergence is at most \(4\epsilon\). The swap operator has norm one, so the difference between the two affinities is at most \(4\sqrt\epsilon\). In particular
\[
       K_m\le2I(\Lambda_X;\Lambda_Y)+4\epsilon,\qquad
       e^{-K_m}\ge e^{-k(\Lambda_X,\Lambda_Y)}-4\sqrt\epsilon .     \tag{16}
\]

For the other direction, put \(b=2(1+qh)\), \(d=m/2-b>0\). Given the two full end slices of each complete collar, the labels are generated by separate conditional bridges. The four outer slices \(a_1,a_2,a_3,a_4\), ordered in time, have density
\[
             T^b(a_1,a_2)T^d(a_2,a_3)T^b(a_3,a_4)T^d(a_4,a_1)/Z_m .
\]
The unprojected transfer is positive semidefinite by the real tensor-power expansion of its exponential kernel with equal half-weights. It commutes with the orthogonal gauge projection. Thus \(T^d\) is positive semidefinite also at odd \(d\). Use the diagonal bound on the two factors of length \(d\). The resulting product majorant across the two pairs integrates to at most \((\|T\|^b Z_d)^2/Z_m\). Relative entropy to the normalized majorant bounds the pair information from above. Here \(S_m\ge1\) and \(1\le S_{2d}\le S_d\) gives \(\log S_d\le2\log S_d-\log S_{2d}\), the strip cost at time \(d\) on the present spatial periods. YM-R165 applied at \(u\le d\) gives
\[
       k(\Lambda_X,\Lambda_Y)\le 2I(\Lambda_X;\Lambda_Y)
         \le4\log S_d-2\log S_m
         \le4(2m/u-1)^3 K_u(t),\qquad 1\le u\le d .               \tag{17}
\]
Here \(K_u(t)\) has time \(u\) and spatial periods \(2u\) at the original coupling.

Under the scaling of section 6 use one fixed positive integer multiplier before testing for frequent hits. Either \(k(\Lambda_X,\Lambda_Y)\le1/40\) or \(I(\Lambda_X;\Lambda_Y)\le1/80\) gives \(K_m\le1/20\) eventually by (16), sufficient for \(50Z_m^2\le53 Z_{2m}\). Conversely at a physical six-percent hit \(m_0=L_0M\ge512\) on that same mesh, using \(50Z_{m_0}^2\le53 Z_{2m_0}\) with spatial periods \(2m_0\) in both terms, one has \((1699/100)K_{m_0}\le99/100\). Set \(m=6j m_0\), \(u=m/3\), with a sufficiently large fixed integer \(j\). Eventually \(u\le d\). YM-R134L gives \((1699/100)K_u(t)\le(99/100)^{2j}\). The remaining multiplier in (17) is fixed, so both label tests follow. For example \(j=600\) suffices using \((99/100)^{600}\le1/400\) from YM-R168. The length enlargement is chosen before frequency and may ensure even \(m\).

## Not done / not checked

GAP: (12) and (13) control information remaining **after** the deterministic labels are supplied. They do not bound the total mutual information of the two collections of labels by a small constant. Thus neither a frequent physical hit nor a continuum mass gap has been proved. The switch and all estimates here are paper arguments.

## Resume here

Analyze the marginal distribution of the deterministic labels and compare it at two separation scales. An argument conditioning on the residual marks as additional observations must account for their information separately.
