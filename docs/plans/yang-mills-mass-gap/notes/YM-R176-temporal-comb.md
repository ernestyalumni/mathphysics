# YM-R176 | The matching probability vanishes in temporal gauge with any bottom tree

## Result

Double the \(i\)-th side of an ordinary, periodic, four-dimensional fundamental \(SU(2)\) Wilson torus. Use the spanning tree containing every open line in direction \(i\), completed by **any** spanning tree in the time-zero spatial slice. Let \(G\) be the active-row matching event of YM-R171 after this tree has been fixed in both copies. Even if the equations allow an arbitrary common sign on each face,
\[
 \Pr(G)\longrightarrow0
 \quad\text{if}\quad t\to\infty,\qquad
 n=\min_\mu N_\mu\to\infty,\qquad
 \max_\mu N_\mu=O(n),\qquad n/(\log t)^6\to\infty .
\]
This holds under the ordinary two-copy law and under the eight-background average of YM-R171. It includes \(N_\mu\asymp LM,\ t=a\log M+o(\log M)\) for fixed \(a,L>0\). The conclusion concerns the proposed matching probability. The partition ratio also receives contributions from unmatched terms.

## Labels

**conjectured**. Finite-volume paper argument using the Wilson cell estimate of YM-R171 and the one-link smoothing estimate of YM-R175. The tree and its bottom completion are deterministic and may vary with the box. No simulation or spectral-gap estimate enters the calculation.

## Evidence

### 1. Local tests on the fixed tree

Write \(l=N_i\) and label time \(0,\ldots,l-1\). Root the tree at a fixed site in the time-zero slice. Choose the sheet voltage on the closing time seam. The tree sets the positive time links through \(l-2\) to one. The \(l-1\) to zero links remain actual variables. A transverse center background \(b\) is supported only on this closing time seam as in YM-R171. A configuration in the tree gauge is obtained from raw Wilson links by multiplying a link \(xy\) on the left by the transport from the root to \(x\) and on the right by the inverse transport to \(y\). The lifted trees have zero sheet voltage. The raw variables will be conditioned before this transformation.

Recall the local rule. Given two independent \(b\)-Wilson fields on the base, write their tree-fixed links as \(U_e,V_e\). Put \(M_e=(U_e+V_e)/2,\ D_e=(U_e-V_e)/2\). Each even subset \(S\) of the four edges of a face \(p\) has
\[
 J_S=2t\,\operatorname{Re}\prod_{\partial p}(D_e\ {\rm if}\ e\in S,\ M_e\ {\rm otherwise}),
\]
in cyclic order with quaternion conjugation for reversed traversals. Activate the row independently with probability \(1-\exp[-2\max\{(-1)^{b_p}J_S,0\}]\). Empty rows are included. On every active row a successful set of binary edge labels \(v\) must satisfy
\[
 \sum_{e\in S}(v_e+\ell_{p,e})=h_p .
\]
Here \(\ell_{p,e}\) is the sheet at the positive tail of \(e\) in a chosen lift of the face. We allow any common bit \(h_p\), which includes all matching events in the result.

A spatial face is **rich** when differences of its active subsets span the entire three-dimensional space of even subsets. On it all four bits \(v_e+\ell_{p,e}\) must coincide. On a temporal face with two opposite spatial edges define a **connector** by requiring the indicator of that pair of edges to belong to the span of the active differences. A connector forces those two bits to coincide even if the closing time links fluctuate.

For a word \(w\) assigning each face edge to one of the two replicas, write \(F_p(w)\) for \(t(-1)^{b_p}\) times the sum of the real parts of the resulting two complementary hybrid holonomies. Failure of richness implies a nonconstant \(w\) and a bit \(r\) with \(w\cdot S=r\) on all active rows. Failure of a connector implies this for a word selecting exactly one of the two spatial edges, by binary linear algebra. At fixed fields the probability of that specified parity is at most
\[
 \min\{1,\exp[-F_p(0)+(-1)^r F_p(w)]\}.                        \tag{1}
\]
Indeed the exact probability is the exponential of \(-2\sum_{w\cdot S\ne r}\max\{(-1)^{b_p}J_S,0\}\). If both signed face prices are at most \(\gamma=30\log(t)/t\), then \(F_p(0)\ge2t(1-\gamma)\). One hybrid with \(|\operatorname{Re}|\le1-4\gamma\) makes (1) at most \(e^{-2t\gamma}\). There are at most 28 word and bit choices in either test.

We use two earlier estimates. The unnormalized twisted mass with \(r\) specified rough faces is at most \(Z_0 v(t)^r\) with \(v(t)=C t^{24}e^{-t\gamma}\), by the quarter-cell deletion in YM-R171. For the averaged pair law divide only after summing over \(b\), using \(\sum_b Z_b^2\ge Z_0^2\). The second estimate concerns raw links no two of which belong to a common plaquette. Conditional on the complement they are independent. Each has a translated central density proportional to \(e^{s\operatorname{Re}g}\), \(0\le s\le6t\), by the six staples. A product of \(m\) such factors with prescribed interleavings and possible inversions has Haar density at most
\[
 B_m=C[1+((1+t)/m)^{3/2}],\qquad m\ge1.                         \tag{2}
\]
YM-R175 gives the character proof using the Bessel ratio bound in YM-R16. Translations and inversions leave the norm bound intact by centrality. A Haar real part lies within \(h\) of either pole with probability \(O(h^{3/2})\), by the unit-three-sphere density.

### 2. A connected set on every long-time interface

Set \(s_0=\lceil(\log t)^2\rceil\). Fix a spatial coordinate plane with directions \(j,k\). The location and \(j\)-edge used to choose it will be specified in section 3. For each spatial square use its lower positive \(j\)-edge. For \(s_0\le s\le l-2\) call a square index open at interface \(s\) if its two spatial faces at times \(s,s+1\) are rich and the temporal face joining the two chosen \(j\)-edges is a connector.

Consider any \(r\) square indices with disjoint spatial vertex sets. For each failed test choose one of these three causes. Smooth failures also specify a violating word and bit. On a spatial face a mixed word has a switch vertex at which a tree transport of the second copy enters exactly once in a hybrid loop. On a temporal face with different spatial bits the selected second-copy edges form a single contiguous segment in cyclic order consisting of the chosen spatial edge together with zero, one or both adjacent time edges. Its two endpoints lie in distinct spatial columns.

For each smooth test use a switch in one of these distinct columns. Color the column bases in the chosen spatial plane with at most five colors so neighboring bases have distinct colors. Among the first \(s_0\) time steps in each chosen column, retain levels congruent to its color modulo five. There are \(m\ge\lfloor s_0/5\rfloor\) selected links in each. Two time edges from different levels on one line cannot share a face. Neighboring columns select different levels. All selected raw links in the second copy are therefore conditionally independent as in (2). No tested raw face contains a selected link.

The root-to-vertex transport at either tested time in a given column is \(B_x H_{s,x}\), where \(B_x\) uses its first \(s_0\) time steps and \(H_{s,x}\) is fixed under the conditioning. The bottom-tree transport is fixed and can be absorbed on the left. At a switch, the column factor occurs once in the hybrid after adjacent second-copy transports cancel. The chosen columns do not occur at the other tested indices. Thus the probability of a polar hybrid trace is at most \(C B_m\gamma^{3/2}\) per smooth test, independently over the disjoint selected indices under the conditioning. The test of signed smoothness only uses raw face prices in the complement.

For a rough failure specify one original replica with a rough face. One may first condition for the smooth tests and then integrate these rough marks with the unnormalized cell bound. The disjoint spatial vertex sets guarantee distinct marked faces. Summing the choices gives
\[
 \Pr(\hbox{all }r\hbox{ indices closed})\le8\epsilon_t^r,\qquad
 \epsilon_t=C\big[B_{\lfloor s_0/5\rfloor}\gamma^{3/2}
                          +e^{-2t\gamma}+v(t)\big]=o(1).         \tag{3}
\]
For an ordinary pair the prefactor eight can be omitted. The estimate is marginal at one interface at a time. The subsequent sum over interfaces is only a union bound. A column is used on many different interfaces.

Identify square centers with a nearest-neighbor square torus of area \(N_jN_k\). Except with probability
\[
 C N_jN_k\sum_{m\ge n}(8\epsilon_t^{1/36})^m,                    \tag{4}
\]
its open graph carries both generators of \(H_1(T^2;\mathbb F_2)\). Indeed, if the image is proper, some one of the three nonzero spatial cohomology classes annihilates it. Subtract a vertex coboundary to make a representative vanish on open-open edges. Its dual contains a simple winding cycle of length \(m\ge n\). Each of the \(m\) distinct crossed edges touches a closed square. Choosing one endpoint per edge gives at least \(m/4\) distinct squares and at least \(m/36\) with disjoint vertex sets. Count \(N_jN_k4^m\) walks and \(2^m\) choices, then apply (3). Two disjoint connected components cannot carry independent classes on this square torus, since representatives then have mod-two intersection one but disjoint supports. Consequently one open component carries the full image. It is unique, since two disjoint full-image components would also support representatives of independent classes with intersection one. The full-image components on two consecutive interfaces intersect by the same argument.

A specified square belongs to the full-image component with probability \(1-o(1)\), uniformly in its position. Here is the local qualification needed for this assertion. A closed specified square already costs \(O(\epsilon_t)\). Otherwise, if its open component \(A\) is disjoint from the full-image component \(C\), the dual of its edge boundary splits into simple cycles. All crossed edges touch a closed vertex. For any cycle of length at least \(n/2\), count a simple segment of length \(\lfloor n/2\rfloor\) as in (4). This costs \(O(N_jN_k(8\epsilon_t^{1/36})^{\lfloor n/2\rfloor})\). If all cycles are shorter, they are contractible. A path from the specified vertex in \(A\) to \(C\) crosses the total boundary oddly. Some short cycle separates them. \(C\) cannot lie in its disk because \(C\) carries both periods. The specified vertex lies inside. A root of such a length-\(m\) cycle lies within \(O(m)\) of the specified vertex, as seen in a lift to the square grid. The remaining count is bounded by \(C\sum_{m\ge4}m^2(8\epsilon_t^{1/36})^m=o(1)\).

Apply (4) to all the indicated interfaces by a union bound. At bounded aspect ratio their total exceptional probability tends to zero even after the factor \(l\). Apply the specified-square assertion only to interfaces \(s_0\) and \(l-2\). Consecutive interface components intersect at the shared time layer, where rich squares identify their sheet labels on shared edges. The connectors identify their chosen labels across time. This gives a path transporting the specified \(j\)-edge label from time \(s_0\) through time \(l-1\) without crossing the closing seam.

### 3. One bottom chord carries the short missing arc

The bottom grid's fundamental graph cycles associated with its non-tree edges generate its cycle space. Their spatial homology images generate \(H_1(T^3;\mathbb F_2)\). Choose a deterministic non-tree edge \(e\) with a fundamental cycle of nonzero spatial homology. Its direction is \(j\); choose the preceding plane so \(e\) is the lower \(j\)-edge of its specified spatial square. The simple bottom tree path closing \(e\) has at least \(n-1\) edges. It excludes the shared root trunk of the two endpoint paths. A raw edge is cofacial with at most 18 others. Greedy selection therefore gives at least \((n-1)/19\) mutually noncofacial edges of that path. Expose their complement in the second copy and the first copy. In the tree-fixed \(V_{0,e}\) each selected factor occurs once, with fixed interleavings; the shared root trunk conjugates their product by a fixed element. Formula (2) applies to the relative bottom chord.

Put \(\eta=(\log t)^3/\sqrt t\). Chord distance on the unit sphere and its angular distance are comparable here. With probability \(1-o(1)\), the distances from \(U_{0,e}\) to both \(V_{0,e}\) and \(-V_{0,e}\) exceed \(\eta\): the exceptional probability is at most \(C B_{\lfloor(n-1)/19\rfloor}\eta^3=o(1)\). The exponent three here uses chord radius \(\eta\), corresponding to a trace cap of height of order \(\eta^2\). This conditional bound is uniform in \(b\). Independently of how the event was proved, the probability that any early temporal face along \(e\), or its closing face, is rough in either copy is \(O((s_0+1)v(t))\), with the finite background factor absorbed.

On each early face the time links are identity and the sign is positive, so successive spatial links in each copy differ by \(O(\sqrt\gamma)\). Up through time \(s_0\) they move from their respective bottom links by \(O(s_0\sqrt\gamma)=o(\eta)\). For the temporal square from \(s\) to \(s+1\), the two possible nonzero coefficients are
\[
  2t\langle M_s,M_{s+1}\rangle,\qquad 2t\langle D_s,D_{s+1}\rangle .
\]
Both are at least \(ct\eta^2\). For instance \(2\langle D_s,D_{s+1}\rangle=|D_s|^2+|D_{s+1}|^2-|D_s-D_{s+1}|^2\); the first two squared norms are at least \(c\eta^2\), while the last is \(O(\gamma)\). The same identity applies to \(M\). The chance that either necessary row fails to activate anywhere along this arc is at most \(2s_0e^{-ct\eta^2}=o(1)\).

At the closing face, a violating word with unequal horizontal bits has its two switch endpoints in distinct spatial columns. If either endpoint is at \(l-1\), select a long set of raw time links strictly below that endpoint on its column, excluding the seam. The tree transport there enters the selected contiguous hybrid segment once and its other endpoint has a different column. Conditional integration as in (2) gives a polar cap bound \(C B_{l-1}\gamma^{3/2}=o(1)\) for this word. The closing face price is measurable in the complement. If both switches are at time zero, one part is the bottom chord and the other is the three-edge detour of the opposite replica. Signed smoothness on the closing square puts that detour within \(O(\sqrt\gamma)\) of the corresponding bottom chord, up to its orientation and the common center sign. Each hybrid is therefore separated from both scalar poles by chord distance at least \(c\eta\). This gives \(|F_p(w)|\le 2t(1-c\eta^2)\) and (1) costs at most \(e^{-ct\eta^2}\), since \(\gamma=o(\eta^2)\). A union over the finitely many words proves the closing face is a connector with probability \(1-o(1)\). These bounds allow correlations with the bulk events.

The short arc and closing connector now complete the path from section 2. It winds once in the doubled time direction. Spatial excursions do not change the sheet of this time cover. A successful assignment would transport the same bit to its opposite on returning to its starting edge. This proves the stated rarity.

## Not done / not checked

GAP: the argument does not determine the ratio of the full partition integrals or the weight carried by unmatched terms. The placement of all open temporal lines in the tree is essential to the short-arc estimate. No bound for an arbitrary four-dimensional spanning tree is claimed here.

## Resume here

Determine whether the gauge-fixed positive expansion admits a comparison that includes unmatched terms at physical tuning. For different tree geometries, check how independent conditional link products reach the switch vertices before applying a winding contour estimate.
