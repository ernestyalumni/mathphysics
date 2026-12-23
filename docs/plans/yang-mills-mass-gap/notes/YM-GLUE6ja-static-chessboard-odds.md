# YM-GLUE6ja. Static chessboard moments for the Wilson martingale shell costs

Codex PI team, December 23, 2026. Paper derivation from GLUE6j at 49c0cffc9, especially (3), (6)-(9). This supplies a sufficient stationary moment hypothesis in place of the uniform exterior-conditional input. Evaluation of the new hypothesis for the target Wilson parameters remains open.

## 1. Local geometry and the proposed bound

Use the ordinary periodic SU(2) Wilson law \(\mu\), with exponent \(\beta\sum_p \operatorname{ReTr}(U_p)/2\) and product normalized link Haar reference. In coordinate \(i\), let the lattice period be \(N_i=w_i n_i\), with integer \(w_i\ge 2\), the common width of every cell in that coordinate. Let \(w_0=s\) in time and \(w_i\in[s,2s-1]\) in space as in GLUE6j. For the main theorem each \(n_i\) is divisible by ten. A cell \(j\) groups positive links at all anchors with coordinates in the integer intervals

\[
 [w_i j_i,w_i(j_i+1)-1] .
\]

The cell index is on the periodic grid. Surround each cell by its radius-one neighborhood \(B(C)\) in the maximum coordinate distance. Fix a mask \(\mathcal M\subset B(C)\setminus\{C\}\) of pinned cells. Write \(q_{\mathcal M}(U)\) for the deterministic function of the pinned values \(z\) given by GLUE6j (3). The free cell, the separator, and the local hidden variables for this definition are those of GLUE6j. Every \(q_{\mathcal M}\) is bounded and nonnegative at fixed finite width and coupling, as the densities in that formula are positive continuous functions on compact groups and the defining maximum is over a compact domain. This function reads only links anchored in the radius-one neighborhood. It can be evaluated on the original unconditioned configuration \(U\).

Color the cell centers by the four residues modulo five. There are \(L=5^4=625\) colors. For each color \(c\), the enlarged radius-two boxes centered at its cells tile the torus by closed site boxes of side lengths \(\ell_i=5w_i\). More explicitly a box centered at \(j\equiv c\) has coordinate intervals

\[
 [w_i(j_i-2),w_i(j_i+3)] .
\]

Here the adjacent boxes share site faces. There are \(m_i=n_i/5\) boxes in coordinate \(i\), each \(m_i\) even, and \(M=\prod_i m_i\) boxes in the tiling. All endpoints of the positive outgoing links read by \(q_{\mathcal M}\) lie in the intervals

\[
 [w_i(j_i-1),w_i(j_i+2)] .
\]

Thus the read lies strictly inside the enlarged box, at least \(w_i\) lattice spacings from its faces.

For a bounded nonnegative function \(f\) of links in the reference box define its alternating reflected copies \(f^{(k)}\) on the boxes \(k\) of the tiling as in Section 3, and put

\[
 \mathfrak z(f)=\left[E_\mu\prod_{k}f^{(k)}\right]^{1/M}.
 \tag{1}
\]

The proposed input, over all allowed masks at the central cell in one reference box, is

\[
 \sup_{\mathcal M}\left[E_\mu
       \prod_k (q_{\mathcal M}^{(k)})^{625}\right]^{1/(625M)}
 =\sup_{\mathcal M}\mathfrak z(q_{\mathcal M}^{625})^{1/625}
 \ \le b<1/79 .
 \tag{2}
\]

Take \(b>0\), uniform on the fitting tori and cutoff range required for GLUE6j. The expectation and the disseminated powers are under the full ordinary Wilson law. There is no exterior pinning or additional prior in (2). The color offsets and alternating reflection of the single reference read are accounted for by Wilson translation invariance.

## 2. Site reflection positivity with ordinary links

Consider a reflection \(R\) in the site plane \(x_i=a\), with its opposite plane \(x_i=a+N_i/2\). The lattice period \(N_i\) is even. Partition positive links into the tangential links lying in either boundary plane, the remaining links of one closed half, and those of the opposite closed half. A link along the reflected coordinate that touches a boundary belongs to exactly one half. Every elementary plaquette lies entirely in one closed half or in a boundary plane. This follows from the coordinate extent of one elementary plaquette; the two planes are at sites.

Write \(U=(U^0,U^+,U^-)\) for these link lists and write the Wilson exponent as

\[
 S=S_0(U^0)+S_+(U^0,U^+)+S_-(U^0,U^-).
\]

The tangential boundary links are fixed pointwise by \(R\). The reflection acts on oriented links by reflecting both endpoints and inverting a link when its reflected orientation is negative. This preserves product Haar. It permutes plaquette actions, allowing the inversion of a plaquette word because its real normalized trace is unchanged. In particular \(S_-\) is the reflected \(S_+\).

For bounded real functions \(F,G\) of one closed half, including its boundary variables \(U^0\), define

\[
 I_F(U^0)=\int F(U^0,U^+) e^{S_+(U^0,U^+)}\,dH(U^+)
\]

with \(H\) the product link Haar reference there. Write \(\theta G(U)=G(RU)\) and let \(Z\) be the full partition function. Exact conditional integration gives

\[
 E_\mu[F\,\theta G]= Z^{-1}\int e^{S_0(U^0)} I_F(U^0) I_G(U^0)
                                                          \,dH(U^0).
 \tag{3}
\]

The two interiors have independent conditional integration variables and the same boundary Haar variables. Hence ordinary weighted Cauchy-Schwarz gives

\[
 |E_\mu[F\,\theta G]|^2\le
 E_\mu[F\,\theta F]\ E_\mu[G\,\theta G].                        \tag{4}
\]

The closed halves may both use the very same tangential boundary links in their observables. Such links are integrated once in (3). This justifies site-plane reflection positivity and the needed inequality even for bounded raw link functions. The proof uses the original Wilson weight and applies without gauge fixing. Applied to positive beta it is compatible with GLUE6j. For the general reflection-positivity and chessboard framework see the Fröhlich, Israel, Lieb and Simon reference recorded in YM-R211, *Phase transitions and reflection positivity. I. General theory and long range lattice models*. The particular geometric version here is proved directly.

The local cost also respects gauge changes when desired. A site gauge on the full configuration transports every link and hidden Haar variable of the local integrals, preserving the same plaquette weights and reference. For the two row densities in GLUE6j (3), the gauge-transformed pinned assignment and the transformed separator values therefore have the same overlap after the change of variable in the free source link list. The maximum over all separator values is unchanged. This invariance is supplementary; (3)-(4) above allow all bounded local raw link functions.


## 3. Chessboard inequality for every even block count

Identify the reference closed box with the coordinate intervals \([0,\ell_i]\). Let \(a_i\) give the first block boundary of the chosen tiling. For a block index \(k_i=0,\ldots,m_i-1\), define its embedding \(I_k\) of the reference by

\[
 (I_k x)_i=
 \begin{cases}
 a_i+k_i\ell_i+x_i & k_i\ {\rm even},\\
 a_i+(k_i+1)\ell_i-x_i & k_i\ {\rm odd},
 \end{cases}                                                   \tag{5}
\]

modulo \(N_i\). Pull link functions back by this embedding, with orientation handled by inversion, to obtain \(f^{(k)}(U)=f(I_k^*U)\). Reflection in any block site boundary normal to direction \(i\), at coordinate \(a_i+h\ell_i\), takes index \(k_i\) to \(2h-k_i-1\) modulo \(m_i\). This changes parity since \(m_i\) is even. Its composition with \(I_k\) is exactly \(I_{r(k)}\) for the reflected block index \(r(k)\). Consequently

\[
 \theta f^{(k)}=f^{(r(k))}.
 \tag{6}
\]

The opposite reflection plane is also a block boundary because each \(m_i\) is even.

For any one function \(f_k\ge0\) on the reference box for each block \(k\),

\[
 \boxed{\quad E_\mu\prod_k f_k^{(k)}
                       \le\prod_k\mathfrak z(f_k).\quad}         \tag{7}
\]

Here is a finite proof that uses general even counts, including the non-dyadic case. First suppose every function in the finite alphabet of the \(f_k\) is strictly positive. Normalize each alphabet function \(f\) by \(\mathfrak z(f)\). All one-label disseminations now have product expectation one. Maximize the expectation of the block product over all label assignments from this finite alphabet, and choose one maximizing assignment. Its value \(C_*\) is at least one. Reflection of either block half onto the other, across the two opposite boundary planes of any coordinate, gives two assignments consisting of a copied half and its reflected copy. By (4) and (6) their product of expectations is at least \(C_*^2\); each expectation is at most \(C_*\) by maximality. Both new assignments therefore have expectation \(C_*\). Either copied-half operation can be applied while preserving maximality.

To make the labels uniform in a coordinate \(i\), regard a slice of fixed \(k_i\) as the vector of labels across all other coordinates. Pick a nonempty cyclic run of identical slices. If its length \(r\) is below \(m_i/2\), select the half of length \(m_i/2\) starting at the run's initial boundary and containing the run. Copy that half to the other side by reflection. The run and its reflected image meet at the initial boundary and form a contiguous cyclic run of length at least \(2r\). The other coordinates of all slices are undisturbed by the reflection. Repeat using the enlarged run. After finitely many doublings the run is at least \(m_i/2\). Retain a half made entirely of identical slices and reflect it, making the entire array uniform along \(i\). Each of these steps preserves \(C_*\). Uniformity along coordinates treated earlier survives copying in a new coordinate, since every slice already has the same labels across each earlier coordinate. The finite repetition over all four coordinates ends with one label on the entire array. Its expectation is one, so \(C_*=1\). Undo the normalization to get (7).

For functions that can vanish, first add the same positive scalar to each alphabet function. The finite products are bounded at fixed lattice volume, and continuity of each \(M\)-th root and dominated convergence as the scalar decreases to zero give (7). The proof covers shared boundary links because both halves of (4) are closed halves.

A coordinate reflection \(\iota_i\) of the reference box about its center replaces \(x_i\) by \(\ell_i-x_i\). The disseminated root in (1) is invariant under replacing \(f\) by \(f\circ\iota_i^*\). In fact the embeddings satisfy \(I_{k+\hat i}\circ\iota_i=T_i\circ I_k\), where \(T_i\) is translation by one enlarged block in direction \(i\). Permuting the block factors and using translation invariance of \(\mu\) proves the assertion. Combinations of reference-coordinate reflections have the same property.

This distinction matters for link-by-anchor reads. Reflection changes the anchor of a reversed positive outgoing link by one lattice site. For an actual translated copy of the reference read in an odd-oriented block, use the reference function with the requisite coordinate reversals. It is exactly the actual translated read when placed by (5), even if the reversed anchor convention would describe a different mask. Its value in (1) is unchanged by the previous argument. A change of the tiling color translates all block boundaries by whole cell widths, also preserving (1). Thus the supremum in (2) only needs the original relative masks, without an assumption that their anchored subsets are invariant as sets under reflection.

## 4. The actual stationary path product

Along any one deterministic path in GLUE6j (7), the centers \(C_0,\ldots,C_{n-1}\) are distinct because previously revealed centers are pinned. Each local odds cost \(q_j\) is the translated \(q_{\mathcal M_j}\) for the deterministic mask of preceding reveals along that path, evaluated on the **same** Wilson configuration \(U\). Take a color class \(c\) and its \(n_c\) centers visited by the path. Its enlarged boxes give an injective placement of these costs, one per box. In (7) of this note assign the corresponding actual translated function \(q_j^{625}\) at each visited box and the constant function one at every other box. Equation (2), the parity embedding of Section 3, and \(\mathfrak z(1)=1\) yield

\[
 E_\mu\prod_{j:\,C_j\ {\rm has\ color}\ c}q_j^{625}
                                  \le b^{625 n_c}.
\]

Hölder across the \(625\) colors now gives

\[
 E_\mu\prod_{j=0}^{n-1}q_j
 \le \prod_{c}\left[
             E_\mu\prod_{j:\,C_j\ {\rm has\ color}\ c}q_j^{625}
                \right]^{1/625}
 \le b^n .                                                      \tag{8}
\]

This estimates the stationary product **after** the martingale tower in GLUE6j (6)-(7). All label functions are chosen by the path geometry, independently of sampled link values. The path's actual pins are retained. No independence of the Wilson reads at different centers, supremum over exteriors, or extra redraw is needed in (8).

For comparison, GLUE6j (8) with exponent \(625\) on this grid would imply (2). Transport the conditional estimate to each precisely reflected copy of the original read box by translation or reflection invariance of \(\mu\). Its links lie in one enlarged box. Condition outside that read box to remove its factor and repeat over the disjoint read boxes of a fixed tiling. This recovers the disseminated bound. The proposed condition (2) is a single product moment and can instead be assessed by periodic Gibbs comparisons. No implication from a small first marginal moment alone is used.

One convenient two-level sufficient test is available as well. For one mask write \(0\le q_{\mathcal M}\le Q\), choose \(0\le b_0\le Q\), and let \(B=\{q_{\mathcal M}>b_0\}\). Put

\[
 d_B=\mathfrak z(1_B)
     =\left[P_\mu\Bigl(\bigcap_k B^{(k)}\Bigr)\right]^{1/M}.
\]

Pointwise \(q_{\mathcal M}^{L}\le b_0^L+(Q^L-b_0^L)1_B\). Upon disseminating this majorant, expand the product into subsets of boxes. By (7), for a subset \(A\) the expectation of its indicator product is at most \(d_B^{|A|}\). Summing the binomial expansion yields

\[
 \mathfrak z(q_{\mathcal M}^{L})
                 \le b_0^L+(Q^L-b_0^L)d_B.                     \tag{9}
\]

Here \(L=625\). A uniform bound of the right side by \(b^L\) over masks would satisfy (2). The exceptional-event cost in this version is the normalized disseminated probability \(d_B\). It is a collective Gibbs quantity.


## 5. Closed-half variant with \(L=81\)

Equation (3) explicitly integrates boundary variables once and allows the two observable factors to read the common tangential boundary links. Hence the same argument can also use three-cell boxes, keeping the closed-half formulation throughout.

Take uniform widths \(w_i\) as before, now with \(n_i\) divisible by six. Color centers by residues modulo three and set \(L=3^4=81\). For one color the centered blocks have closed site intervals \([w_i(j_i-1),w_i(j_i+2)]\). Their interiors tile as before, with \(\ell_i=3w_i\) and each \(m_i=n_i/3\) even. All endpoints of the read links are within the closed box. Some observed links lie on its tangential faces, so the strict-interior margin of Section 1 is no longer present. The exact reflection identity (6) still holds for (5) on these closed boxes. Copying a half can duplicate an observed tangential boundary variable in two factors, an allowed product under (3). Every factor belongs to its designated closed half during each reflection Cauchy-Schwarz step.

No independence or separate treatment of the shared boundary reads is necessary. Therefore the chessboard inequality (7), the parity and translation arguments, the true path product (8), and the two-level estimate (9) all hold with \(81\) in place of \(625\), and with the resulting tiling of \(M=\prod_i(n_i/3)\) boxes. If the old conditional estimate GLUE6j (8) is used to compare with this variant, one should refrain from iterating conditionals on reflected adjacent read boxes when their boundary links overlap. The chessboard argument itself is valid regardless of that comparison.

This gives another sufficient static criterion on the stated compatible periods. It can be preferable because the moment order is smaller; its dissemination density and the underlying pressure quantity differ from those in (2).

## 6. Transfer consequence and scope

With the main condition (2), or its closed-half variant, the path count in GLUE6j remains at most \(80\cdot79^{n-1}\) for \(n\ge1\). By (8), its sum of expected path products is bounded by

\[
 (80/79)(79b)^n.
\]

Substitute this in GLUE6j (7)-(9). For each fixed regular fitting spatial torus and fixed coupling, take temporal periods \(p\) tending to infinity through multiples of \(10s\) in the main theorem, or \(6s\) in Section 5. Require a common \(b<1/79\) through this return. The subsequent time-separation limit used by GLUE6j and its transfer identification gives the same lattice gap lower bound

\[
 m_{\rm lat}\ge \frac{\log(1/(79b))}{2s}.
\]

At spacing \(a\) the corresponding rate is \(\log(1/(79b))/(2as)\). A running estimate would in particular need slack in \(79b\) at fitting widths of bounded physical size. The result preserves the order of the time return and separation limit. The fitting geometry here requires regular divisible cell grids in each coordinate.

The remaining work is an actual uniform bound on the normalized disseminated moment (2), or (9), at a relevant Wilson coupling and then at growing beta. The deduction is solely a sufficient reduction from that bound, and provides no evidence of its physical value, no control on nonfitting grids, and no continuum identification beyond the inputs of GLUE6j. Independent paper review requested for the site-plane boundary factorization, even-count homogenization, anchor inversion and translated dissemination, and the use of the actual pin-path product. No measurements or hardware claims.
