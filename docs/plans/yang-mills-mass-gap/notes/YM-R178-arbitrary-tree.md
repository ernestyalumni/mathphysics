# YM-R178 | Winding words and a limitation from overlapping tree paths

## Result

Fix an arbitrary deterministic spanning tree in a four-dimensional periodic fundamental \(SU(2)\) Wilson box. The active-row event \(G\) of YM-R171 obeys three constraints.

1. For each transverse mod-two holonomy, success requires a winding dual surface of faces where a specified local difference is absent. Each individual such failure has probability \(o(1)\), uniformly in the tree and face, if \(n=\min N_\mu\to\infty,\ t\to\infty,\ n/t\ge c_0>0\). This includes physical logarithmic tuning. The difference tested on a face depends on the tree.
2. For the explicit commuting pairs of flat fields in section 3 at sampling background zero, with relative transverse holonomy of order four, \(G\) has exponentially small conditional probability for **every** tree, even with the eight center backgrounds and arbitrary common face signs available to the matching equations. A fixed-radius neighborhood in the link coordinates left by the tree has the same property. There are examples with inequivalent gauge orbits and also with globally conjugate inputs.
3. A bounded-overlap hypothesis on the actual tree words gives a joint probability bound. Without such a hypothesis, a single long shared transport can give only polynomial suppression for many faces under a partial conditioning. The single-face bound alone does not control the probability that some winding surface occurs in the ordinary ensemble.

## Labels

**conjectured**. Finite-volume paper derivations for the active-row expansion. The single-face argument uses the ordinary Wilson one-link conditional density and the rough-face estimate of YM-R171. The convolution estimate is given in YM-R175. No measurements or model of a continuum phase enter the argument.

## Evidence

### 1. A cohomological obstruction for any fixed tree

The periods are at least three. Take binary cochains on the torus and use positive edges for their coordinates. The cover voltage \(\alpha\) doubles direction \(i\). Choose a closed binary one-cochain \(d\) representing the class dual to a transverse direction \(j\ne i\). Add vertex coboundaries to each cochain so it vanishes on the chosen tree. Fix a lift of a face \(p\) and denote the sheets of its vertices by \(\ell_x\). Thus \(\alpha_e=\ell_x+\ell_y\) on each positive boundary edge \(e=xy\). Define
\[
 D_p=\{e\in\partial p:d_e=1\},\qquad
 a_p(\alpha,d)=\sum_{e=xy\in\partial p}\ell_x d_e .
\]
The set \(D_p\) is even, so interchanging the two lifts leaves \(a_p\) unchanged. This use of \(D_p\) as an edge set is distinct from the quaternion difference \(D_e=(U_e-V_e)/2\) of YM-R171.

Changing \(d\) by \(\delta h\) changes \(a\) by the coboundary of \(e\mapsto\alpha_e h_y\). Indeed, the sum over the face of \(\ell_x(h_x+h_y)+\alpha_e h_y\) is the sum of \(\ell_v h_v\) twice over its four vertices. Changing \(\alpha\) by \(\delta g\) changes \(a\) by the coboundary of \(e\mapsto g_x d_e\); the possible change of lift adds \(\sum_{\partial p}d_e=0\). In the ordinary coordinate seam representatives \(a_p\) is one precisely on the \(ij\)-faces crossing both seams. This is a closed two-cochain whose evaluation on a coordinate \(ij\)-torus is one. Thus \(a\) is closed with nonzero class \([\alpha]\smile[d]\) in every tree convention.

Recall that on each activated even row \(S\) a necessary matching condition is
\(\sum_{e\in S}(v_e+\ell_x)=h_p\), allowing a single arbitrary \(h_p\) per face. Call \(p\) deficient if \(D_p\) is outside the binary linear span of **differences** of active rows. An empty \(D_p\) is always in this span. Where \(p\) is not deficient, success implies \(\sum_{e\in D_p}(v_e+\ell_x)=0\), since the common right side drops from every difference. Consequently
\[
 q_p=a_p(\alpha,d)+(\delta(dv))_p
\]
vanishes outside the deficient faces. Here \(dv\) means the pointwise product \(d_e v_e\) on edges. The dual of \(q\) is a mod-two cycle of dual plaquettes representing a nonzero two-dimensional homology class. Components under adjacency by shared dual edges are separately closed. One component is nontrivial and has at least \(n^2\) plaquettes. Indeed some projection onto a coordinate dual two-torus has nonzero top homology, so its projected chain contains all elementary faces of that two-torus. In four dimensions a dual plaquette has at most 20 other plaquettes sharing an edge. A connected set of \(m\) through a given anchor is counted by at most \(20^{2(m-1)}=400^{m-1}\) walks, traversing a spanning tree and returning to its start. There are \(6W\) possible anchors with \(W=\prod_\mu N_\mu\).

### 2. Rarity of one deficient face in the ordinary Wilson law

Use the two-copy sampling of YM-R171, either at \(b=0\) or averaged with probability proportional to \(Z_b^2\) over the eight allowed backgrounds. Given the tree-fixed edge fields \(U,V\), the even rows activate independently with probabilities \(1-\exp[-2\max\{(-1)^{b_p}J_{p,S},0\}]\), where \(J_{p,S}\) is the real quaternion coefficient in the replicated plaquette. Set \(F_p(w)\) equal to \(t(-1)^{b_p}\) times the sum of the two complementary hybrid traces specified by the binary edge word \(w\). If \(p\) is deficient, there is a word \(w\) with \(w\cdot D_p=1\) and a bit \(r\) such that \(w\cdot S=r\) on every active row, including the possibility that no row is active. At prescribed fields, the probability of that parity is at most
\[
             \min\{1,\exp[-F_p(0)+(-1)^r F_p(w)]\}.                \tag{1}
\]
This is the nonnegative row expansion in YM-R171. If both signed face prices are at most \(\gamma=30\log t/t\), then \(F_p(0)\ge2t(1-\gamma)\). In that case one hybrid with \(|\operatorname{Re}|\le1-4\gamma\) gives the bound \(e^{-2t\gamma}\).

Fix \(w\) with \(w\cdot D_p=1\), and in its first hybrid take the \(V\)-edges to be those with \(w_e=1\). Expose the first replica and work in raw unfixed links of the second replica. Each non-tree \(V_e\) in tree coordinates is the raw word \(P_x e P_y^{-1}\), with the two fixed combinatorial paths from the root to its endpoints; reverse the whole word for a negative traversal. Discard identity tree factors. Ignoring the first replica and adding these based second-copy loops modulo two gives a base one-cycle. It evaluates to \(w\cdot D_p=1\) against \(d\), since \(d\) vanishes on the tree. It therefore uses at least \(n\) distinct raw edges an odd number of times, by projection onto the transverse \(j\)-circle. At most four of these are non-tree edges of the face.

The tree paths lie in the minimal subtree for the root and at most four face vertices. Mark its terminals and all its branch points. After suppressing unmarked degree-two vertices it has at most seven segments: a tree with at most five terminals needs at most three additional branch points. Each root-to-terminal path uses a whole marked segment or none of it. Some odd-traversed segment has length at least \((n-4)/7\). Its ordered raw transport \(X\), and its inverse on reversed traversals, occur at most eight times in the hybrid, since there are at most four based edge factors with two tree paths each. The number of occurrences is odd. All factors outside this segment can be kept fixed.

Each raw edge is cofacial with at most 18 other edges. Select at least one nineteenth of the edges of this segment greedily so that no two share a face. Under the Wilson law, conditional on every other raw link, the selected links are independent translates of central single-link weights \(k_s(g)\propto e^{s\operatorname{Re}g}\), with \(0\le s\le6t\). This includes signed backgrounds. If \(m\) links were selected, the conditional law of \(X\) has density at most
\[
                      B_m=C[1+((1+t)/m)^{3/2}]                    \tag{2}
\]
relative to Haar, by YM-R175. The fixed intervening links do not alter the bound. All occurrences of this segment in the hybrid use the **same** \(X\).

Here repeated occurrences need their own estimate. Its real trace \(f(X)\) is a polynomial in the four real coordinates of \(X\) of degree at most eight, with \(|f|\le1\). For unit quaternions inversion is linear conjugation. Odd multiplicity gives \(f(-X)=-f(X)\). Uniformly in the other unit quaternions,
\[
       \Pr_{\mathrm{Haar}}\{|f(X)|>1-h\}\le C h^{1/16},
                       \qquad 0<h<1.                               \tag{3}
\]
To see this, average first along \(X=e^{\mathbf i\theta}Y\) for a fixed unit imaginary quaternion \(\mathbf i\). On each circle, \(1\pm f\) are trigonometric polynomials of degree at most eight, both with mean one by antipodal oddness. If one is at most \(h\) on a set of length \(s\), some semicircle contains a portion of length at least \(s/2\). Choose 17 points there separated in angle by at least \(c s\), successively deleting intervals of total length less than \(s/2\). Their chord distances are at least \(c' s\). Multiplication by \(z^8,\ z=e^{\mathrm i\theta}\) in the complex scalar interpolation variable, makes an ordinary polynomial of degree at most 16. Lagrange interpolation bounds its supremum on the circle by \(C h s^{-16}\), whereas its supremum is at least one. Apply this to both signs and integrate the uniform circle estimate in Haar \(Y\).

At a smooth face the joint indicator of the parity failure and smoothness, after taking the conditional expectation over activations, is bounded by \(\mathbf1_{\{|f|>1-4\gamma\}}+e^{-2t\gamma}\). This inequality permits dropping the smoothness indicator before integrating selected links. No conditional independence between the original face price and \(X\) is required. The rough-face estimate of YM-R171 gives \(O(v(t))\) for either signed price exceeding \(\gamma\), where \(v(t)=C t^{24}e^{-t\gamma}\), after the prescribed background average. Summation over the at most 28 possible words and bits proves
\[
 \Pr(p\ {\rm deficient})\le
 C\big[v(t)+e^{-2t\gamma}+B_{\lfloor(n-4)/133\rfloor}\gamma^{1/16}\big] .
                                                                    \tag{4}
\]
This is asserted with the displayed integer at least one. For \(n/t\ge c_0>0\) its right side tends to zero uniformly over all trees. There is no implication from this marginal estimate alone to a small probability for an entire dual surface.

### 3. Order-four obstruction at the ordinary sampling component

Begin with \(U\) trivial and \(V\) a flat connection taking the value \(\mathbf i\) on a transverse \(j\)-seam and one elsewhere. In any common tree gauge every \(V_e=\mathbf i^{k_e}\) for a closed \(\mathbb Z/4\)-valued cochain, with \(d=k\bmod2\) the desired transverse cochain zero on the tree. Work at ordinary \(b=0\) in the sampling law. In each face \(F_p(0)=2t\). When \(w\cdot D_p=1\), the first hybrid has an odd power of \(\mathbf i\), even accounting for inversions. Its complementary hybrid has the opposite power since the total holonomy is trivial. Both real traces are zero. By (1) the conditional probability of deficiency at any face is at most \(28e^{-2t}\). Activations on distinct faces are independent at this **fixed pair**, including faces sharing an edge.

A successful match, even with arbitrary face offsets, needs the dual surface in section 1. Hence whenever \(11200 e^{-2t}<1\),
\[
 \Pr(G\mid U,V,b=0)
  \le {6W\over400}\,
       {(11200e^{-2t})^{n^2}\over1-11200e^{-2t}}.                  \tag{5}
\]
For the background-averaged test this is the conditional law at its ordinary component; its matching equations still allow the entire set of candidate backgrounds. This differs from the removable relative central holonomy of YM-R171. Equation (5) does not bound the probability averaged over sampling components at this pair. Along varying boxes the displayed decay requires \(W(11200e^{-2t})^{n^2}\to0\), as holds at bounded aspect for growing \(t,n\).

One can instead assign transverse holonomies \(e^{\mathbf i\pi/4}\) and \(e^{-\mathbf i\pi/4}\) on the same seam to the two replicas, all other holonomies trivial. These are conjugate by a single constant quaternion. In any common tree gauge they lie in the same circle, and the edgewise relative powers form the same order-four cocycle up to sign. Flatness allows shifting from the first to the second on a subset by multiplying its relative powers. Thus the same hybrid traces and bound apply even to this globally conjugate pair. For an actual pair of arbitrary global orientations we make no such assertion.

The obstruction is stable on an open set. If every chord in both replicas stays within geodesic distance \(\eta\le1/64\) of its prescribed value, then any original or hybrid real trace changes by at most \(4\eta\). For \(w\cdot D_p=1\) this gives \(F_p(0)-|F_p(w)|\ge(2-16\eta)t\). Leave \(d\) fixed at the representative from the reference toron. It is a test cochain and does not have to be reconstructed from the perturbed fields. Replacing \(2t\) in (5) by \((2-16\eta)t\) gives the neighborhood bound. Positive Wilson density gives every such open set positive measure at a fixed volume. Its probability along a growing sequence is not bounded below here.

### 4. A sufficient joint hypothesis and an overlapping-path control

Here is one precise way to obtain a surface bound when the geometry permits it. For every connected dual plaquette set of size \(m\ge n^2\) which can carry an obstruction, and every assignment of words \(w_p\cdot D_p=1\) to its faces, suppose at least a fixed fraction \(c>0\) admit designated odd segments as in section 2 of length at least \(L\). Suppose each raw link of each such segment occurs in the expanded second-copy hybrid words of at most \(D\) faces of the set. Count all occurrences as participation, even if their parity cancels. Uniform bounded \(D\) and \(L\ge c_1t\) suffice below. These are additional hypotheses on a family of trees and tested surfaces.

If at least \(cm/2\) of the designated faces are rough, assign them to original replicas and apply the **joint** unnormalized rough-face bound of YM-R171 (5) separately to the two assigned sets \(L_1,L_2\). It gives \(Z_b(L_1) Z_b(L_2)\le Z_0^2 v(t)^{|L_1|+|L_2|}\) without any disjointness requirement on adjacent faces. The denominator in the background sum is at least \(Z_0^2\). Even after the finite choices of assignment, this costs at most \(C_0^m v(t)^{cm/2}\), with the fixed eight-background factor outside the exponential. Otherwise at least \(cm/2\) designated faces are smooth. Fix the choices of smooth faces and violating words. Retain candidate smooth faces independently with probability \(1/(4D)\) in a combinatorial selection argument. Conditional on retaining one face, each edge of its designated segment is also used by another retained word with probability at most \(1/4\). By Markov's inequality, with probability at least \(1/2\) at least half its segment edges are private among the retained words. By expectation some deterministic subfamily of size at least \(cm/(16D)\) has this property. Dropping other words preserves privacy.

Color the cofacial graph of raw links with at most 19 colors. Every retained segment has at least \(L/38\) private links of one color. At least one nineteenth of the retained faces share their chosen color. Condition on all raw links except these private, mutually noncofacial second-copy links, and on the complete first replica. Their products occur in only their own selected hybrids. Bound each smooth parity by a polar-cap indicator plus \(e^{-2t\gamma}\) as in section 2 and discard all other failure requirements. Integration over the private links now factors. Including the choices of witnesses, smooth subsets and bits, one obtains for each such surface a bound of the form
\[
 8 C_0^m\left[v(t)^{cm/2}+
    \big(C B_{\lfloor L/38\rfloor}\gamma^{1/16}
                    +e^{-2t\gamma}\big)^{cm/(304D)}\right].        \tag{6}
\]
Absolute counting constants can be enlarged. The combinatorial selection is used only to prove existence for each fixed word assignment. A union over all choices of private subfamilies is unnecessary. For bounded \(D,\ L\ge c_1t\), both terms beat \(400^m\) for sufficiently large \(t\). Summing from \(m=n^2\) gives rarity on bounded-aspect boxes. YM-R175 and YM-R176 obtain joint bounds for concrete tree families by different spatial-plane arguments; (6) does not presume that its overlap hypothesis holds for an arbitrary tree.

To see what a shared long transport by itself can cost, span each three-dimensional slice perpendicular to \(j\) using the same geometric tree rooted at transverse coordinate zero. Join the roots by the \(N_j-1\) consecutive positive \(j\)-edges of one open line. In raw coordinates, fix \(U\) to identity and all of \(V\) except this line to identity. This is a support point for the other links. The explicit conditional kernels there are \(k_{6t}\) independently along the line at zero background, since no plaquette contains two line links. At the closing \(j\)-seam all second-copy \(j\)-chords become the **same** product \(H\), up to a common orientation; the spatial links within either end slice are one. If \(N_j/t\to\infty\), this product has Haar density uniformly at least \(1/2\) eventually. For example its nontrivial character sum is bounded in absolute value by \(\sum_{d\ge2}d^2e^{-(d-1)(N_j-1)\operatorname{asinh}(1/(4t))}=o(1)\), by the convolution multiplier estimate of YM-R175.

The transverse seam representative vanishes on this particular tree. On every closing \(ij\)-face the only potential nonconstant row uses the two \(j\)-edges and has \(J=2t\sin^2(\angle H/2)\). Its absence implies \(D_p\)-deficiency for the transverse seam representative. For any \(r\) distinct such faces the chance all these rows are absent after integrating the common word is
\[
  \mathbb E_H e^{-4tr\sin^2(\angle H/2)}
       \ \ge\ c(1+tr)^{-3/2},
\]
by integrating a Haar ball of radius comparable with \((1+tr)^{-1/2}\). This can be much larger than a product of \(r\) small failure probabilities. The conditioning data have zero measure as exact configurations, but the displayed conditional kernels are continuous in the data, giving arbitrarily close finite-volume values on neighborhoods of positive measure. This example refutes a uniform conditional product estimate obtained by retaining just the common line. It gives no comparable lower bound after restoring the actual endpoint-field law.

## Not done / not checked

GAP: trees can force many candidate faces to use the same long transport. Neither the cohomological criterion nor the single-face estimate controls the full probability for every tree. The fixed flat-pair obstruction is conditional. None of the estimates bounds the actual Wilson partition ratio from above or proves a mass gap.

## Resume here

Determine whether the joint endpoint-chord law supplies suppression on a winding surface when its long tree paths have high overlap. Compare with the explicit shared-line conditional calculation before using any product bound.
