# YM-R175 | Column gauges and separated winding planes in sheet switching

## Result

Fix the same deterministic maximal tree in the two copies of the fundamental \(SU(2)\) Wilson torus. Suppose there is a coordinate plane detecting the time doubling whose distinct vertices are mutually far apart **in the tree**. The matching event of YM-R171 then becomes rare in a regime including the physical logarithmic trajectories. In particular this holds for every tree made of open transverse columns with any completion in their bottom slice, and also for some trees with nested paths from an endpoint root.

The new randomness comes from actual link products along the tree before fixing the gauge. This argument needs no residual symmetry under changing one vertex of a fixed tree. The rarity statement still concerns a particular sufficient event for matching the two expansions.

## Labels

**conjectured**. Paper argument developed with a parallel Codex investigation. Use YM-R171 for the positive row expansion and winding obstruction, YM-R172 for the one-link multipliers, and YM-R174 for the marked-face upper bound. No numerical measurements.

## Evidence

### 1. A precise sufficient geometry

Let \(N_1,\ldots,N_4\ge3\) be periodic lengths with bounded aspect ratios, \(n=\min_i N_i\), and let \(t\ge1\). Double direction \(i\). Use the sampling rule of YM-R171 on the base, choosing either zero background alone or the eight transverse center backgrounds with probabilities proportional to \(Z_b^2\). Use the tree-fixed version, including the common center signs and allowed backgrounds in the matching test. Denote the event by \(G\). We also bound the larger event allowing an arbitrary bit on each face in the right side of (3) of YM-R171. This enlargement only gives an upper bound on the event probability.

Let \(\mathcal T\) be the deterministic spanning tree and \(\Pi\) a coordinate \(ij\)-plane for some \(j\ne i\), with other coordinates fixed. Suppose there is an integer \(L\ge1\) such that
\[
     d_{\mathcal T}(v,w)\ge2L\qquad(v,w\in\Pi,\ v\ne w).          \tag{1}
\]
Along any family satisfying
\[
        n,t,L\to\infty,\qquad (\log t)/n\le A<\infty,             \tag{2}
\]
the conclusion is \(\Pr(G)\to0\). Any growth of \(L\) to infinity suffices. In particular (2) covers \(n\) comparable to \(M\) with \(t\sim a\log M\), \(a>0\). The labels of sections on the two-sheet cover are chosen so the cover voltage vanishes on the tree. Changing these sections does not affect its nontrivial period around \(\Pi\).

The event has an exact mass interpretation. Let \(\mathcal B\) be the background group used, including the possibility of the trivial group. For the original matched event, with the same allowed label changes on both sides, let \(P_{\rm per}\) and \(P_{\rm join}\) be its probabilities under the corresponding normalized positive expansions. The row-solution bijection gives
\[
       \left(\sum_{b\in\mathcal B}Z_b^2\right)P_{\rm per}
                  =|\mathcal B|Z_D P_{\rm join},\qquad
       \frac{Z_D}{Z_0^2}
                  = F\,\frac{P_{\rm per}}{P_{\rm join}},
       \quad F=\frac{\sum_b Z_b^2}{|\mathcal B|Z_0^2}.            \tag{3}
\]
In fact matched terms have exactly the same integrated mass in both expansions. A matching witness is independent of the active signs and gives a translation of label solutions, including if both sets are empty. Here \(P_{\rm per}=\Pr(G)\). Both probabilities are positive at finite \(t\) because all rows may remain inactive. Equation (3) is for the true translation group. It does not assign the same mass to the enlarged arbitrary-face event. It explains why even very small \(P_{\rm per}\) need not imply a small partition ratio.

### 2. Conditional smoothing on a line of tree edges

For a set of raw links such that no two occur in the same plaquette, conditioning on all other links makes these links independent. This holds with the center signs present. The conditional density of each is proportional to \(e^{u\cdot X}\) in unit quaternion coordinates, with \(|u|\le6t\) by the six incident faces. Fixed multiplications and inversions are allowed.

If a word contains \(h\ge1\) such independent links, each appearing once with fixed interleavings, the density of the word with respect to Haar is bounded above everywhere by
\[
                 B(t,h)=C[1+((1+t)/h)^{3/2}].                  \tag{4}
\]
For clarity, the sharper power here follows from keeping the dimension dependence in the Fourier proof of YM-R172 section 2. At dimension \(d\), for one link, the operator norm is at most
\[
 \rho_d(6t)\le \exp\!\left[-\sum_{s=1}^{d-1}
                      \operatorname{arsinh}\frac{s+1/2}{6t}\right]
          \le \exp[-c\min((d-1)^2/(1+t),d-1)] .
\]
The last bound follows by keeping the larger half of the summands and using \(\operatorname{arsinh} x\ge c'\min(x,1)\) for \(x\ge0\). Translations give unitary factors. For the convolution multiply the norms and sum with factor \(d^2\) for inversion. Up to \(d-1\le1+t\) the sum is bounded by \(C[1+((1+t)/h)^{3/2}]\), by comparison with the integral of \((x+1)^2 e^{-chx^2/(1+t)}\) or by dyadic shells. The remaining geometric tail is uniformly bounded. This proves (4). The probability that \(|\operatorname{Re}X|>1-\eta\) for such a word is at most \(C B(t,h)\eta^{3/2}\), by the two Haar caps.

### 3. A selection of edges and the order of integration

Root the tree so every vertex of \(\Pi\) has depth at least \(L\). For example move distance \(L\) from one plane vertex toward any other on their tree path and use the triangle inequality. The rooted tree gauge of a raw field \(V\) sends a positive edge \(e=(x,y)\) to \(G_x V_e G_y^{-1}\) with \(G_x\) the ordered transport from the root to \(x\). This sets all tree edges to identity. For any fixed root, condition first on all raw tree values in the reference law. The two multipliers of every chord are then fixed, so its transformed reference law is again Haar, independently for all chords. The Wilson weight is exactly the action with identity tree values in these new variables, independent of the raw tree values. Integrating them gives the same tree-fixed distribution for every choice of root, separately in each copy. This argument uses the product reference law before applying the Wilson weight. No plane edge belongs to the tree by (1).

For a plane vertex \(x\) write \(P_x\) for the last \(L\) edges on its root path. These segments are pairwise edge-disjoint. A shared edge would give a path between the vertices of length less than \(2L\). More generally if an edge of \(P_x\) is on the root path to another plane vertex \(y\), then \(y\) has **strictly greater** depth than \(x\). Indeed their last common ancestor is at distance at most \(L-1\) above \(x\), and the tree distance to \(y\) from that ancestor must exceed \(L\).

Given any \(s\) distinct prescribed vertices in \(\Pi\), for large \(L\) one can select at least \(s/2\) of them and, in each retained segment, at least \(cL\) edges, such that no pair of all selected edges occurs on a common plaquette. Here is an existence proof with constants independent of \(s\) and \(L\). Connect raw tree edges sharing a face into a graph of degree at most 18. Independently mark edges with probability \(1/19\) and retain only marks with no marked neighbor. In each segment greedily choose at least \(L/343\) test edges at graph distance at least three from one another, since the ball of radius two has size at most \(1+18+18^2\). The retention indicators on these test edges are independent with means at least \(\eta_0=(1/19)(18/19)^{18}\). The chance of fewer than \(\eta_0 L/686\) successes tends to zero uniformly in the segment, by the variance bound or a binomial tail. Thus the expected number of failed segments is less than \(s/2\) for large \(L\). Choose one marking with at most that many failures. Only edges of the retained segments are needed. This selection is deterministic for a given geometric list. No union bound over all marks or over all possible lists enters the estimate.

### 4. Rarity in the fixed plane

Use the pre-gauge Wilson law for both fields, then make the prescribed tree change in each copy before activation. Write \(U,V\) for the two fields. The roughness tests are gauge invariant. Choose
\[
       z=\sqrt{\min(t,L)},\qquad \gamma=z/t,
\]
so \(t\gamma\to\infty\) and \(\gamma\to0\). By (1)–(4) of YM-R174 at softening fraction \(1/2\), the unnormalized integral with \(q\) specified faces rough in one replica (signed price greater than \(\gamma\)) is bounded by
\[
                Z_0\,v^q,\qquad v=\exp(C_A-z/2).
\]
Here the left law may use a twist, while \(Z_0\) is untwisted. This is why a small twisted partition denominator is harmless after summing backgrounds.

Consider \(s\) vertex-disjoint plane squares required to be poor and smooth in both fields. For each one fix a nonconstant four-bit word \(w\) and bit \(r_p\) as in YM-R171 (6). On a smooth square, ignoring other activation constraints, the conditional chance that \(w\cdot S=r_p\) on all its active rows is bounded by
\[
      {\bf1}_{\{|\operatorname{Re}W_p(w)|>1-4\gamma\}}+e^{-2z},    \tag{5}
\]
where \(W_p(w)\) is the hybrid loop using the tree-fixed \(V\) edges selected by \(w\) and tree-fixed \(U\) elsewhere. Indeed off the cap the two-hybrid energy in absolute value is at most \(t(2-4\gamma)\), while the original signed sum is at least \(2t(1-\gamma)\). We can take the minimum with one in (5).

A switch of the word is a vertex where its two incident bits differ. Choose a deepest switch in each square, with deterministic tie breaking. They are distinct. Use the selection of section 3 on their segments, dropping constraints on the squares not retained. Condition on the full first replica and on all links except the selected raw tree edges of the second. Plane edges are in the conditioned complement. In a hybrid loop the \(G\) factors at internal vertices of each consecutive \(V\) run cancel. Each switch contributes one transport or its inverse. Only switches matter. At a deepest selected switch the last segment occurs once as a word, possibly inverted, and no other switch of that square can use any part of it by section 3. Its raw edges are also absent from the other retained loops whose deepest switches have no greater depth. Fixed interleavings are allowed, since all other links on this segment have been conditioned on.

Integrate the selected segments in **decreasing** order of switch depth. In fact, after taking (5), the bound for each retained square uses only its own chosen segment and possibly strictly shallower chosen segments. A contribution from a different chosen segment would have to enter the root path to a switch of greater depth than that segment's terminal vertex, whose depth is therefore strictly less than the depth of the deepest switch of the square in question. Before each integration the remaining segments may be fixed as parameters. Conditional independence of selected raw links holds by the face separation. No factor awaiting integration uses this segment, and the already integrated factors have been bounded uniformly in the remaining variables. Each retained face therefore contributes at most
\[
          u=C B(t,\lceil cL\rceil)\gamma^{3/2}+e^{-2z}=o(1).
\]
Indeed the cap term is \(O((z/t)^{3/2}+(z/L)^{3/2})\). This argument accommodates overlaps of the long prefixes, since a shallower chosen switch never uses the last segment of a deeper one. Raw smoothness and any other assigned plane roughness constraints do not involve the selected links. Activation variables for different faces are independent conditional on the full fields. Summing over at most \(28^s\) choices of words and bits costs at most \((28\sqrt u)^s\) for large \(t,L\). Each summand may use its own deterministic selection of edges.

For any \(a\) vertex-disjoint plane squares, assign to each either the smooth case above or roughness in one of the two replicas. Integrate the rough assignments in the original fields, using the unnormalized bound separately and \(\sum_b Z_b^2\ge Z_0^2\). Thus
\[
 \Pr(\text{all }a\text{ poor})\le8\epsilon^a,\qquad
                         \epsilon=28\sqrt u+2v=o(1).             \tag{6}
\]
The unaveraged version can omit the factor eight.

On a rich square, subtracting active rows forces the four adjusted sheet labels to agree, even with an arbitrary face bit. Since \(\Pi\) has nontrivial sheet period in direction \(i\), the dual-cycle argument of YM-R171 section 6 gives
\[
 \Pr(G)\le8 N_i N_j\sum_{h\ge\min(N_i,N_j)}
                             (8\epsilon^{1/36})^h .
\]
Briefly, add the coboundary of the common rich-square labels, extended arbitrarily, to the induced sheet changes on the adjacency graph of squares. The resulting closed cochain has nonzero period and vanishes on rich-rich edges. A simple dual winding cycle of length \(h\) must cross edges touching poor squares. There are at most \(N_iN_j4^h\) walks and \(2^h\) endpoint assignments. Each uses at least \(h/4\) distinct poor squares and therefore at least \(h/36\) vertex-disjoint ones. This proves the displayed estimate from (6) and the claimed limit under (1) and (2).

### 5. Examples of the geometry

* Choose a transverse axis \(k\ne i\), include every open \(k\)-column from coordinate 0 to \(N_k-1\), and complete the tree by **any** spanning tree at \(k=0\). Take \(j\notin\{i,k\}\). On an \(ij\) plane at \(k=\lfloor N_k/2\rfloor\), all paths between distinct vertices descend to the bottom and return, so (1) holds with \(L=\lfloor N_k/2\rfloor\).
* Again fix \(k\ne i\), \(j\notin\{i,k\}\) and a plane in \(i,j\) at fixed values of the other coordinates. Order the transverse column bases along a nearest-neighbor Hamiltonian path of the three-dimensional box cut open along its seams. Such a path is obtained recursively by traversing successive parallel layers in alternating orders. Traverse the first \(k\)-column upward, the next downward and so on, joining consecutive columns at the endpoints. This is a spanning path of the four-dimensional box. At \(k=\lfloor(N_k-1)/2\rfloor\), two successive column visits to this level are at least \(N_k-1\) edges apart. With \(Q=N_k-1\), \(r=\lfloor Q/2\rfloor\), their separation is \(2r+1\) or \(2(Q-r)+1\) depending on which end joins them. A plane containing the fast \(k\)-axis instead has adjacent vertices at tree distance one, as does every detection plane if \(k=i\). More distant visits are farther apart along the path. Thus \(L=\lfloor(N_k-1)/2\rfloor\) suffices although many of the transports from one end share long initial pieces.

## Not done / not checked

GAP: (1) need not hold for a general tree, in particular when all open time lines are in the tree. This proof rules out the lower bound from the matching event on the indicated fixed trees. It does not compare the unmatched contributions or the relative decay of the two small probabilities in (3). No physical cost estimate or mass gap follows.

## Resume here

Investigate the tree with all open time lines by joining constraints on successive spatial planes. For general trees examine winding cocycles on the chords and quantify how often distinct poor faces can depend on the same long segment.
