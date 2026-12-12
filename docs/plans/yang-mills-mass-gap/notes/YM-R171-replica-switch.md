# YM-R171 | The ungauged sheet-matching event becomes rare

## Result

For the actual four-dimensional fundamental \(SU(2)\) Wilson integral a finite positive expansion compares two independent tori with their connected double. It gives a sufficient event for switching between the boundary conditions. One may average over the eight transverse center twists at the cost of an explicit electric-flux factor. Both the unaveraged and the averaged event become **rare** at weak coupling on large boxes before tree gauge fixing, even if arbitrary common face signs are allowed in the event. The upper bound below is uniform as the bare parameter and the shortest side diverge independently at bounded aspect ratio.

This specific lower bound from exact matching of all active rows tends to zero in the unfixed expansion. It gives no upper bound on the partition ratio itself. A common lifted forest gauge gives a different positive expansion for which the present rarity proof does not apply.

## Labels

**conjectured**. Paper calculation with a parallel Codex investigation. The transfer normalizations are those of YM-R165 and the cell comparison is developed from YM-R166 section 2. No measurements. We use no thermodynamic phase assertion, mass gap, small parameter expansion or independence of physical plaquettes.

## Evidence

### 1. Geometry and prices

Take the four-dimensional torus with lengths \(N_i\ge3\), \(W=\prod_i N_i\). Let \(i\) denote the direction to double and use the same nonnegative parameter \(t\) and product probability Haar law on all the boxes. Write \(\tau(q)=\operatorname{Re}q\) in unit quaternions. For a face sign field \(b\), let \(Z_b\) be the integral with the action
\[
        S_b(U)=\sum_p[1-(-1)^{b_p}\tau(U_p)] .
\]
Sum over the six positive coordinate planes and all origins. The untwisted base integral is \(Z_0\). The ordinary integral with side \(i\) doubled is \(Z_D\). The ratio of interest is \(e^{-K_i}=Z_D/Z_0^2\). Doubling four axes successively starting at \(C_m\) gives the pure cube difference \(R(m)\) of YM-R168 as \(8K_1+4K_2+2K_3+K_4\), using the current undoubled box for each successive cost.

Use binary cochains with addition modulo two. A flat sheet assignment \(\alpha\) on base edges has value one on the positive \(i\)-edges crossing a chosen seam and zero elsewhere. It labels the connected double. Traversing an edge changes sheet by \(\alpha_e\). Around any plaquette the sum of these changes vanishes. For each face choose a lift and let \(\ell_{p,e}\) be the sheet at the **positive tail** of each of its four edges in that lift. The reversed traversal of a positive edge uses the inverse of the link from the sheet at that positive tail. Changing the chosen lift flips all four bits.

For each positive edge let \(U_e,V_e\) be the links in the two sheets. Put \(M_e=(U_e+V_e)/2,\ D_e=(U_e-V_e)/2\). On reversed traversals conjugate each quaternion linearly. For each even subset \(S\) of the four edges of \(p\), including the empty subset, define
\[
 J_{p,S}=2t\,\tau\left(\prod_{e\text{ around }p}
              \begin{cases}D_e&e\in S\\ M_e&e\notin S\end{cases}\right),
 \qquad a_{p,S}=\sum_{e\in S}\ell_{p,e}.
\]
The product is in oriented cyclic order. The binary sum is independent of the chosen lift. Swapping \(U_e,V_e\) according to edge labels \(v_e\) changes the sign of \(D_e\) alone. Apart from the common price constant \(-2t\) per face, the exponent for the two complementary lifts of a face is
\[
 \sum_{S\ {\rm even}} (-1)^{b_p+\sum_{e\in S}v_e+\zeta a_{p,S}}J_{p,S},     \tag{1}
\]
where \(\zeta=0\) denotes independent copies and \(\zeta=1\) the double. This follows by multilinearity of quaternion multiplication. Odd subsets cancel. The Haar field variables in the two descriptions have identical product reference laws.

### 2. The center average and the electric factor

Take \(\mathcal B\) to be the eight face sign patterns supported on the \(i\)-time seam obtained from the three transverse center seams. More explicitly, choose any subset of the transverse axes \(j\), and change the \(ij\)-face sign exactly when the face crosses both the \(i\)-seam and a selected \(j\)-seam. On the connected double there are two copies of the time seam. Multiplying the selected transverse seam links throughout one time half by \(-1\) produces precisely the two sets of sign changes. Spatial plaquettes are unchanged because the chosen transverse edge field is closed. Thus the pulled-back partition on the connected double equals \(Z_D\) for each \(b\in\mathcal B\).

On the base, let \(T\) be the physical positive transfer for axis \(i\). The transverse center changes act by commuting unitary involutions \(H_b\) preserving the spatial weight and commuting with \(T\). Closing the slab product with \(H_b\) changes exactly the specified crossing faces. The center moves commute with the site gauge projection because their signs are central. The kernel proof of positivity is given in section 4 with every cell retained. Hence \(Z_b=\operatorname{Tr}(T^{N_i}H_b)\) and \(Z_D=\operatorname{Tr}(T^{2N_i})\). The orthogonal character projections of this group give nonnegative normalized trace weights \(p_e\) summing to one, with \(e\) now the three-bit electric label. Therefore
\[
        F=\tfrac18\sum_{b\in\mathcal B}(Z_b/Z_0)^2=\sum_e p_e^2.        \tag{2}
\]
Indeed \(Z_b/Z_0=\sum_e p_e(-1)^{e\cdot b}\). The pure transfer ratio \(Z_D/Z_0^2\) is the sum of squares of normalized individual level weights, counting multiplicities, hence at most \(F\). It includes the purity within each sector.

### 3. A positive certificate

The following sampling rule defines a probability without simulating the joined law.

1. Pick \(b\in\mathcal B\) proportional to \(Z_b^2\) and take two independent \(b\)-Wilson fields on the base. For a version without the average just take \(b=0\).
2. Given those fields, activate each row \((p,S)\) independently with probability
\[
             1-\exp[-2\max\{(-1)^{b_p}J_{p,S},0\}].
\]
3. Let \(G\) be the event that there exist binary edge fields \(v,c\) and a background \(h\in\mathcal B\) satisfying on all active rows
\[
        a_{p,S}=\sum_{e\in S}v_e+(\delta c)_p+h_p.                    \tag{3}
\]
Here \(\delta c\) is the sum around a face. In the unaveraged version impose \(h=0\). One may impose \(c=0\) as well. For the positive comparison the allowed backgrounds in the translation range over the same group as in the sampling rule. Enlarging to arbitrary face bits will only be used to upper bound the event probability.

We claim
\[
       1\ \ge F\ \ge Z_D/Z_0^2\ \ge F\,\Pr(G) .                     \tag{4}
\]
In the version with \(b=h=0\) replace \(F\) by one in this chain.

To prove it, insert independent uniform averages over edge swaps and common edge center signs in the product Haar integral. Both are changes of variables. In (1) the common signs add \((\delta c)_p\) to **every** row of the face. The background sum is uniform before weighting by the partition integrals. For a sign \(\chi\in\{1,-1\}\),
\[
   e^{J\chi}=e^{-|J|}\{1+(e^{2|J|}-1)\mathbf 1_{\{J\chi>0\}}\}.
\]
Expand the product. At fixed link data and active set the nonnegative prefactor is independent of the binary labels and of \(\zeta\). The remaining sum counts solutions of binary affine equations. When (3) holds, translation by any witnessing triple bijects the periodic and joined solution sets. This holds even for inconsistent sets, with both counts zero. The other terms in the joined integral are nonnegative. Keep the equal terms to obtain a lower bound for \(8Z_D/\sum_b Z_b^2\).

Under the periodic expansion, absorb the auxiliary swaps and center signs back into the Haar variables. This restores exactly the independent physical fields of step 1. The coefficients have unchanged absolute values with the sign from each corresponding row. Conditional on these transformed fields the relative active weight is exactly step 2, including the empty rows. The event (3) depends only on the row set and cover data. This proves (4). The same proof without the background sum or the common signs gives the restricted variants.

For example, success in (4) with \(F\Pr(G)\ge50/53\) on \(B_m\) for the short direction would suffice for Six. We next show that before tree gauge fixing this lower bound tends to zero.

### 4. A bound on rough plaquettes with a time twist

For \(t\ge1\), \(0<\gamma<1\), call a face rough for a field if its signed price \(1-(-1)^{b_p}\tau(U_p)\) exceeds \(\gamma\). Let \(Z_b(L)\) denote the unnormalized integral with this event imposed on every face of a fixed set \(L\). Then
\[
            Z_b(L)\le Z_0\,v(t)^{|L|},\qquad
            v(t)=C t^{24}e^{-t\gamma},                              \tag{5}
\]
where \(C\) is absolute and the constant in \(v\) may be increased. We keep \(Z_0\) on the right even when \(b\ne0\).

Select the four-cells incident to none of \(L\), at least \(\max(0,W-4|L|)\) of them. Each chosen cell carries a quarter of the original signed price on each of its 24 two-faces. The total retained fraction on every face is at most one and on marked faces it is zero. Since all prices are nonnegative, one can extract the factor \(e^{-t\gamma|L|}\) and upper bound what remains by the integral of these quarter prices.

If \(k\) cells were retained this integral is at most \(Z_0^{k/W}\), also in the twisted case. Here are the details at the seam. Decompose in slabs perpendicular to \(i\). Without the twist each selected pattern in one slab has a positive semidefinite symmetric kernel \(A_j\) on spatial Haar slices. The two ends have the same internal face pattern. At time links fixed to identity each crossing edge has a positive multiple of the kernel \(e^{w\langle U,V\rangle}\) with \(w\ge0\), positive semidefinite by tensor powers. Integrating the independent time links averages over site gauges of one slice. This orthogonal projection commutes with the kernel by simultaneous gauge invariance, preserving positivity. Conjugating by the common internal weights preserves it too. At the last slab the twist amounts to evaluating at \(H_b X\) on its upper slice. The internal weights are unchanged there shape by shape since the transverse center pattern is closed. Thus the trace product has just a final unitary factor. By Schatten Hölder with \(l=N_i\) slabs the integral is at most
\[
          \prod_{j=1}^l (\operatorname{Tr} A_j^l)^{1/l}.
\]
The operators are Hilbert–Schmidt and \(l\ge2\). This bound uses unitarity without assuming commutation of the distinct slab operators. Each trace repeats the original untwisted pattern of that slab. Apply the same bound to the three remaining directions, preserving previous repetitions. The final geometric mean runs once over the original cells, giving \(Z_0\) for a retained cell and one otherwise. This proves the stated power, including odd periods.

On the event that every link is within \(t^{-1/2}\) of the identity, every plaquette has price at most \(C/t\), using the triangle inequality and the squared chord formula. The Haar measure of each such ball is at least \(ct^{-3/2}\) by the radial density on the three-sphere. Thus \(Z_0^{1/W}\ge c' t^{-6}\) since there are \(4W\) links. As \(0<Z_0\le1\), \(Z_0^{k/W}\le Z_0(Z_0^{-1/W})^{4|L|}\), also when \(4|L|>W\). This proves (5). This argument requires neither disjointness nor a twisted-sector lower bound.

### 5. Active rows determine the sheet locally

Take \(\gamma=t^{-1/2}\) and \(t\) sufficiently large. Call a face rich if the differences of its active even subsets span the three-dimensional space of all even subsets over \(\mathbb F_2\). Call all other faces poor. On a rich face (3) forces the four values \(v_e+\ell_{p,e}\) to be identical. Indeed, subtract two active rows. The common sign and background drop out. The orthogonal complement of all even vectors consists of the two constant vectors. This necessary condition still holds if the right side of (3) is allowed an arbitrary sign bit per face.

For a face smooth in both replicas let \(F_p(w)=\sum_S (-1)^{b_p+w\cdot S}J_{p,S}\), where \(w\) is any four-bit word. Thus \(F_p(0)\ge2t(1-\gamma)\). On a poor face some nonconstant \(w\) has \(w\cdot S=r\) on every active row, for some bit \(r\). This includes the empty active set. Given the fields the probability for this specified \(w,r\) is
\[
  \exp\left[-2\sum_{w\cdot S\ne r}\max\{(-1)^{b_p}J_{p,S},0\}\right]
            \le \min\{1,\exp[-F_p(0)+(-1)^r F_p(w)]\}.                \tag{6}
\]

Average over a fresh independent site gauge on the second field alone. This is a symmetry of its twisted Wilson law, and preserves both smoothness tests. Each nonconstant word forms a hybrid loop with at least one switch between replicas at a vertex. At that vertex exactly one incident traversal of this loop belongs to the second field. Conditional on the initial pair and all other rotations, that vertex rotation occurs once in the product, possibly inverted. Thus the hybrid loop is Haar. The two hybrids in \(F_p(w)\) need not be independent. The first has \(|\tau|>1-4\gamma\) with probability at most \(C\gamma^{3/2}\) by the same sphere density near both poles. Otherwise \(|F_p(w)|\le t(2-4\gamma)\), using the trivial upper bound one for the companion trace. Equation (6) and the union over at most 28 words and bits give the conditional bound
\[
              u(t)=28(C\gamma^{3/2}+e^{-2t\gamma})
\]
for the probability of being poor on a smooth face, averaged over these rotations and local row activations.

On \(r\) faces with disjoint vertex sets the rotation and activation variables used here are independent given the initial pair. Bound each smooth face by \(u\) and assign each other face to a replica on which it is rough. For a specified assignment use (5) separately on the two replicas, before normalizing. Sum over assignments and backgrounds, and use \(\sum_b Z_b^2\ge Z_0^2\). This proves
\[
  \Pr(\text{all }r\text{ faces poor})\le8\epsilon(t)^r,\quad
  \epsilon(t)=u(t)+2v(t)=O(t^{-3/4}+t^{24}e^{-\sqrt t}).           \tag{7}
\]
It also covers the unaveraged version with the factor eight omitted.

### 6. A winding obstruction

Fix one coordinate plane with axes \(i,j\), \(j\ne i\), and let \(n=\min(N_i,N_j)\). Think of the squares as vertices of their periodic nearest-neighbor graph. Its edges inherit the sheet changes from the original cover. Concretely for two squares sharing an edge \(e\), the change is \(\ell_{p,e}+\ell_{q,e}\). The sum around any elementary dual square is zero since the cover lifts the star of its central vertex to two disjoint copies. Following one period in direction \(i\) changes sheet, as on the original torus.

If \(G\) holds, the common bit of \(v_e+\ell_{p,e}\) on each rich square supplies a labeling trivializing these changes on every adjacency between rich squares. Extend the labeling arbitrarily to poor squares and add its coboundary to the sheet changes. The resulting closed one-cochain still has nonzero period in direction \(i\), and any edge with bit one touches a poor square. The dual edges crossing the ones have even degree at every vertex by closedness. Decompose them into simple cycles by splitting any repeated vertex. At least one must wind nontrivially since a contractible union has zero intersection modulo two with every period. Its length \(m\) is at least \(n\).

There are at most \(N_iN_j4^m\) candidate walks and at most \(2^m\) choices of a poor square for each crossed edge along one walk. A simple cycle crosses distinct edges, so a choice uses at least \(m/4\) different poor squares. Greedy selection leaves at least \(m/36\) vertex-disjoint ones, since a square shares a vertex with at most nine plane squares including itself. Use (7) on a deterministic such subfamily and sum:
\[
           \Pr(G)\le8N_iN_j\sum_{m\ge n}
                        (8\epsilon(t)^{1/36})^m .                  \tag{8}
\]
The integer lower bound on the disjoint family size is \(\lceil m/36\rceil\), rounded down in the exponent of (8) when \(\epsilon<1\). For convergence one needs \(\epsilon(t)<8^{-36}\), a very restrictive sufficient threshold. Write \(x=8\epsilon(t)^{1/36}\). The right side of (8) is \(8N_iN_j x^n/(1-x)\) when \(x<1\). At \(x\le1/2\), \(n^2x^n\le x^3\sup_{k\ge3}k^2 2^{3-k}\) for all \(n\ge3\). Thus the bound tends to zero even uniformly in the lengths at bounded plane aspect ratio as \(t\to\infty\). It tends to zero for \(N_i,N_j\) comparable, \(n\to\infty,\ t\to\infty\), in particular at every \(n\) proportional to \(M\) and \(t\sim a\log M\) with \(a>0\). No quantitative simulation threshold is inferred.

### 7. What changes under a tree gauge

One may choose a deterministic spanning tree in the base and set the voltage on its edges to zero by choosing lifted sections recursively along the tree. Its lifts are two trees in either geometry. Integrate in Haar coordinates setting the lifted tree edges to identity in both copies. This is exact because the normalized tree gauge variables factor out by invariance at the vertices, also for a central background. The remaining chord variables still have the product Haar reference. Use the same binary expansion on these chords. A common link sign average can be restricted to signs zero on the tree, since every edge sign field has such a representative modulo site coboundaries. The agreeing tree links have \(D_e=0\), so no nonzero active row uses such an edge in \(S\). The certificate is valid on the reduced variables.

Fresh independent site rotations of just the second copy no longer preserve the gauge choice. The proof of (7) breaks there. A square with exactly one chord is always poor. Its only possibly nonzero coefficient has empty subset, so none of its active equations constrains the swap of that chord. In particular when both inputs are gauge copies of the trivial connection, the tree-fixed inputs have all links equal, all active rows have \(S=\varnothing\) and the certificate succeeds. A field-dependent alignment would require a new proof of the reference measure and the allowed relabelings.

For a test of the unaveraged event take the first field identically one and the second identically one except for \(-1\) on all edges of a transverse \(j\)-seam. Both have zero ordinary action. In any face the only nonzero coefficient is \(2t\) on the subset of negative edges, which is even. On the \(ij\)-faces meeting that seam the active equation with \(c=h=0\) relates the two transverse seam edges on successive \(i\)-slices. Summing around a full \(i\)-line would give zero from the edge labels and one from the sheet change. Thus a complete set of these active rows on a line is impossible under \(G\). There are \(N_k N_\ell\) disjoint such lines, \(k,\ell\) the remaining axes. For this fixed pair the basic success probability is at most
\[
        [1-(1-e^{-4t})^{N_i}]^{N_kN_\ell}.
\]
At any fixed sizes this tends to zero. The example is already in tree gauge for a tree using no seam edges. For the enlarged event (3) the same pair is harmless. With \(\alpha\) supported on the \(i\)-seam the only nonzero right-hand adjustment needed is the background supported on the intersection of the two seams. Thus even all rows with nonzero coefficients can be matched at once. These statements concern specified pairs and do not predict their equilibrium weights.

## Not done / not checked

GAP: a failure of matching rows is not evidence that the corresponding terms of the joined integral vanish. Equation (8) controls the proposed lower bound in (4), not the physical cost. No estimate here controls the matching probability after tree fixing or the contribution of the unmatched sets. The electric-sector factor in (2) is separate. The physical seed and mass gap remain open.

## Resume here

For a specified tree, determine whether the remaining chord variables still force winding of rigid sheet assignments. Alternatively look for cancellations among the unmatched terms of the two partition sums. Do not infer a favorable bound from conditioning on one pair of gauge orbits.
