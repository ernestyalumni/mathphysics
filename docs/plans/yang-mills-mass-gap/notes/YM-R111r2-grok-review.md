# YM-R111 review (Grok 4.7): the pinned-layer argument

Independent reading of `YM-R111-pinned-layer-long-range-order.md`, against `YM-R111g-grok-pinned-layer.md` (Section 5.2), the layer digest `YM-R109-layer-reduction.md`, and the plain-text extracts of Friedli–Velenik, Chapter 10, and of Timár, arXiv:0711.1713v2. The field was reimplemented from Section 1 of the note. Nothing was taken from `pinned_field.rs`.

## Verdict

The argument is correct. Theorem 1 and Corollary 2 hold for the field of Section 1, for periodic boundary conditions on the tori \((\mathbb Z/8N)^2\), and for every weak limit of those measures, at the stated couplings. Lemma 1 is the vertex-reflection criterion. The chessboard estimate extends to the overlapping blocks used here, the block-energy and contour bounds are valid, and the comparison with hypothesis (1.35) is the one the corollary states.

## Findings

1. **Minor.** The constant \(1/2144\) is sufficient and stricter than the constant produced by the displayed inequalities, which is \(1/1340\). The same arithmetic already gives \(\log w\le\log(1/2144)\) at \(\kappa=6.2\times 10^5\), so the theorem's \(6.3\times 10^5\) may be lowered to \(6.2\times 10^5\) with no new estimate. Repair: replace \(2144\) by \(1340\), or leave it and cite \(6.2\times 10^5\). The inequality \(\langle c_xc_y\rangle\ge 1/8\) is unaffected at either value.

2. **Minor.** The sentence "since \(i\) and \(j\) do not commute" is not the property that pins the spin. After transport to \((0,0)\) the holonomies are \(i\) and \(-j\), and these group elements do not commute. Their adjoint actions do commute, and the pinning comes from the intersection of the fixed spaces. Repair: say that a spin fixed by both \(\operatorname{Ad}(\pm i)\) and \(\operatorname{Ad}(\pm j)\) has vanishing imaginary part. Lemma 3 does not depend on the sentence.

3. **Minor.** The title says that (1.35) fails, and the Result states the boundary conditions. The proof gives the failure for periodic boundary conditions and for weak limits of the periodic states. Free boundary conditions are excluded in the note and are not proved here. Repair: none inside the corollary; the title is read with that restriction.

No fatal gap and no substantive gap were found.

## 1. Lemma 1, rederived

Let \(L=8N\) and let \(\Theta\) be the reflection through the planes \(x_k=a\) and \(x_k=a+L/2\) with \(a\) even, the map in Friedli–Velenik (10.1). On the torus the two planes determine one involution. Write \(P\) for the sites on the planes and \(H\) for the closed half \(\{a\le x_k\le a+L/2\}\).

A nearest-neighbor bond cannot meet both open halves: a step of length one does not jump over a site of \(P\). Every bond is interior to one open half, meets \(P\) in one endpoint, or lies in \(P\). The bonds in \(P\) are the bonds parallel to the plane. For a reflection in a vertical line they are vertical, hence trivial for this field. For a reflection in a horizontal line \(x_2=a\) with \(a\) even they are the horizontal bonds of that row, and those rows carry the nontrivial values \(i\), \(i^{-1}\), \(j\) or \(j^{-1}\).

The bond energy is \(e_{xy}=1-\langle S_x,\operatorname{Ad}(b_{xy})S_y\rangle\). Condition (F2) is \(b_{\Theta x,\Theta y}=b_{xy}\). Conjugation by \(-b\) equals conjugation by \(b\), so the energy identity uses only the adjoint action. Exact equality of the quaternions is what (F2) gives, and it is what was checked. It is the hypothesis (10.7) of Friedli–Velenik, Example 10.9, for the pair potential \(\Phi=\kappa e\): the potential on a bond equals the potential on the reflected bond evaluated on the reflected configuration. Example 10.9 then writes
\[
-\kappa E=A+\Theta A,\qquad
A=-\kappa\Bigl(\tfrac12\sum_{e\subset P}e+\sum{}'e\Bigr),
\]
the second sum running over bonds that meet \(H\) and are not contained in \(P\). The same splitting is the one in the note. There is no sum \(\sum_\alpha C_\alpha\Theta(C_\alpha)\). That sum is the edge-reflection identity of their Example 10.10, and it is the step that forces every crossing coupling to be nonnegative.

The sign of a coupling is not an extra hypothesis. A bond in \(P\) contributes a function of the spins on \(P\), split in half between \(A\) and \(\Theta A\), whether or not \(\operatorname{Ad}(b)\) has negative diagonal entries. A bond off \(P\) is matched to its mirror by (F2). For this field the horizontal bonds on the rows \(x_2\in 4\mathbb Z\) lie in the reflection lines \(x_2\in 4\mathbb Z\) and carry \(\operatorname{Ad}(i)=\operatorname{diag}(1,-1,-1)\). Those negative component couplings sit in \(A\) and do not affect the argument. The program records that such a bond occurs.

Product Haar measure is reflection positive for a reflection through vertices by Friedli–Velenik, Lemma 10.7: conditionally on \(P\), the two open halves are independent, so \(\langle f\,\Theta f\rangle\) is an integral of a square. Their Lemma 10.8 promotes the splitting \(A+\Theta A\) to the Gibbs measure. The square written in the note is that computation for real \(f\). Invariance of the measure under \(\Theta\), which is the symmetry \(\langle f\,\Theta g\rangle=\langle g\,\Theta f\rangle\), follows from (F2) and from the invariance of Haar measure under relabeling of sites.

Lemma 1 is correct for every \(a\in 2\mathbb Z\), hence for the reflections between blocks, \(a\in 4\mathbb Z\).

## 2. The field

The bonds were coded from the four families in Section 1. On every side \(8\), \(16\) and \(24\) the field has period four, fails to have period two, and satisfies \(b_{\Theta x,\Theta y}=b_{xy}\) for every reflection in a line \(x_k=a\) with \(a\) even (1024, 8192 and 27648 comparisons). The plaquette holonomies in one cell are
\[
\begin{array}{cccc}
-i&+1&+1&+i\\
+1&+j&-j&+1\\
+1&-j&+j&+1\\
+i&+1&+1&-i,
\end{array}
\]
eight of them flat. The four plaquettes at \((0,0)\) are \(+i,-i,-i,+i\). The four at \((2,2)\) are \(-j,+j,+j,-j\).

The block \(\{0,\dots,4\}^2\) has 40 bonds, six of them nontrivial, the two \(i\)-bonds of the bottom row and of the top row and the two \(j\)-bonds of the middle row. The graph of trivial bonds connects all 25 sites, and the distance from \((0,0)\) is at most 8. The three paths of Lemma 3 are trivial and have length 3. The same trivial graph connects the \(16\times 16\) torus, so a zero-energy configuration is constant on the torus.

The holonomy based at \((0,0)\) is \(i\). The holonomy based at \((1,1)\) is \(-j\). The path \((1,1)\to(0,1)\to(0,0)\) is trivial, so the transport is the identity and the second element arrives at \((0,0)\) as \(-j\). The products are \(i(-j)=-k\) and \((-j)i=k\). The two holonomies do not commute. A vector fixed by both adjoint actions is fixed by \(\operatorname{diag}(1,-1,-1)\) and by \(\operatorname{diag}(-1,1,-1)\), hence has imaginary part zero. The only unit vectors are \(\pm e_0\), and both constant configurations have energy zero because every \(\operatorname{Ad}(b)\) fixes \(e_0\). Combined with connectivity, they are the only zero-energy configurations.

On the \(16\)-torus each geometric bond receives total weight \(1\) when the block energies are summed with weight \(1/2\) on faces \(x_k\in 4\mathbb Z\). Thus \(\sum_t E_t=E\).

The transverse quadratic form of \(E_0\) at \(S\equiv e_0\) has smallest eigenvalues \(0.060634\), \(0.081644\) and \(0.185722\) on the three imaginary axes. Positive definiteness is a local stability statement. The global identification of the zero-energy set is the holonomy argument above. The quadratic form is not an input to Lemma 3.

## 3. The chessboard estimate

Friedli–Velenik, Section 10.4.1, say that both the statement and the proof of Theorem 10.11 adapt to reflections through vertices. The theorem, as printed, assumes reflections through edges, disjoint blocks \(\Lambda_B+Bt\), and invariance under translation by \(B\). The note uses reflections through sites, blocks of 25 sites that share faces, and a field of period four. The adaptation is as follows.

**Placement.** Index blocks by \(t\in\mathbb T=(\mathbb Z/2N)^2\). The site of template coordinate \(z\in\{0,\dots,4\}^2\) in block \(t\) is \(4t_k+z_k\) when \(t_k\) is even and \(4t_k+4-z_k\) when \(t_k\) is odd. Crossing the face between \(t\) and \(t+e_k\) reverses the \(k\)-th template coordinate. Reflections in the two lattice directions commute. A path that winds once around the torus crosses \(L/B=2N\) faces, an even number, so the placement is independent of the path. This is the same parity condition as in the edge case.

**One-dimensional functional.** Along one axis, \(N=L/(2B)\) and the blocks are \(t=0,\dots,2N-1\). Set
\[
F(f_0,\dots,f_{2N-1})=\Bigl\langle\prod_{t=0}^{2N-1}f_t^{[t]}\Bigr\rangle.
\]
The one-dimensional chessboard estimate is \(|F(f_0,\dots,f_{2N-1})|\le\prod_t F(f_t,\dots,f_t)^{1/2N}\).

**The shift (10.12).** Let \((\tau S)_x=S_{x-4}\). Period four makes the measure invariant under \(\tau\). Following the five sites of each block shows that \(\prod f_t^{[t]}(\tau S)\) is the product, in template order, for the cyclically shifted tuple of reversed functions \((\bar f_1,\bar f_2,\dots,\bar f_0)\), where \(\bar f\) reads the template backwards. After \(2N-1\) shifts one recovers the order printed as (10.12). Reversal is an involution. The identity uses translation by \(4\). It does not use translation by \(2\).

The field is not invariant under translation by \(2\): the bond \((0,0)\to(1,0)\) carries \(i\), and its translate by \(2\) is \((2,0)\to(3,0)\), which is trivial. The reflections through the block faces generate translations by \(8\), not by \(4\). Period four is supplied by (F1) directly. Reflections through the intermediate lines \(a\in 2\mathbb Z\setminus 4\mathbb Z\) are true by (F2) and are not used as chessboard reflections.

**Cauchy–Schwarz (10.13).** Let \(\Theta\) be the reflection through the mid-planes, between blocks \(N-1\) and \(N\). Blocks \(0,\dots,N-1\) fill the closed half, including the plane. For \(t\ge N\), the placement of \(f_t\) on block \(t\) is \(\Theta\) applied to the placement of the same function on the mirrored block. Hence
\[
F(f_0,\dots,f_{2N-1})=\langle g\,\Theta h\rangle
\]
with \(g\) and \(h\) functions of the closed half. Friedli–Velenik, Lemma 10.6, gives
\[
F(f_0,\dots,f_{2N-1})^2
\le F(f_0,\dots,f_{N-1},f_{N-1},\dots,f_0)\,
F(f_{2N-1},\dots,f_N,f_N,\dots,f_{2N-1}).
\]
The shared face lies in the closed half, so both functions may depend on it. Lemma 10.6 is stated for the algebra of the closed half and allows that dependence. Disjointness of the blocks is not required.

**Positivity of the denominators, and the maximization.** If \(F(f_0,\dots,f_{2N-1})\ne 0\), the doubling argument of their Lemma 10.13, which uses only the shift and the Cauchy–Schwarz relation, yields \(F(f_t,\dots,f_t)>0\). The normalized functional \(G\) satisfies the same two relations and equals \(1\) on constant tuples. Let \((g_0,\dots,g_{2N-1})\) maximize \(G\) and, among maximizers, have the longest run of equal entries, the run being allowed to wrap around by the shift. Rotate that run to the front. If its length \(k\) were smaller than \(2N\), Cauchy–Schwarz at the midpoint would produce another maximizer whose run has length \(\min(2N,2k)>k\). Thus \(k=2N\), so \(G\le 1\).

**Induction on dimension.** A slab of \(B+1\) consecutive slices is one site of a one-dimensional system whose single-spin space is a slice. Reflection positivity in that direction is Lemma 1, and periodicity by \(B\) is (F1). The one-dimensional result disseminates in the first coordinate. Reordering the product writes each factor as the expectation of a tube function, supported on one transverse block and on every slice, and depending on the shared transverse faces. The transverse system, with a full line as its single-spin space, is reflection positive for the transverse vertex reflections and periodic of period \(B\). The induction hypothesis is the overlapping-block theorem in one lower dimension. The base is the one-dimensional argument.

The two places that looked as if they might break the argument do not. Shared face spins belong to the closed half and are already covered by Lemma 10.6. Failure of translation by two is real and is not an input: the shift uses translation by four, which holds.

The estimate is applied only to the bad-block indicator and to the constant function \(1\), both invariant under permutation of the 25 sites, so the template orientation does not matter. Lemma 2 follows.

An exact Ising test with the same overlap is recorded in the program section. It is a check of the algebra, not a substitute for the argument above.

## 4. Lemma 3, and the energy of a bad block

Let \(\varepsilon=E_0(S)\). Every weight is \(1/2\) or \(1\), so \(e_{xy}\le 2\varepsilon\). Since \(e_{xy}=\frac12|S_x-\operatorname{Ad}(b_{xy})S_y|^2\), one has \(|S_x-\operatorname{Ad}(b_{xy})S_y|\le 2\sqrt\varepsilon\).

The bond \((0,0)\to(1,0)\) carries \(i\), and \((0,0),(0,1),(1,1),(1,0)\) is a path of three trivial bonds, so \(|S_p-S_q|\le 6\sqrt\varepsilon\) and
\[
|S_p-\operatorname{Ad}(i)S_p|\le 8\sqrt\varepsilon.
\]
The left side is \(2\bigl((v_p^{(2)})^2+(v_p^{(3)})^2\bigr)^{1/2}\), hence \((v_p^{(2)})^2+(v_p^{(3)})^2\le 16\varepsilon\). The same estimate on \((1,2)\to(2,2)\), with field \(j\) and path \((1,2),(1,1),(2,1),(2,2)\), gives \((v_{p'}^{(1)})^2+(v_{p'}^{(3)})^2\le 16\varepsilon\). The path \((0,0),(0,1),(1,1),(1,2)\) gives \(|v_p^{(1)}|\le 4\sqrt\varepsilon+6\sqrt\varepsilon=10\sqrt\varepsilon\), so \(|v_p|^2\le 116\varepsilon\).

Every site of the block is reached from \((0,0)\) by at most eight trivial bonds: one step to the row \(x_2=1\), at most four steps along that row, and at most three steps along the final column. All vertical bonds are trivial, and every horizontal bond of the row \(x_2\equiv 1\pmod 4\) is trivial. Thus \(|S_z-S_p|\le 16\sqrt\varepsilon\) and
\[
|v_z|\le\bigl(\sqrt{116}+16\bigr)\sqrt\varepsilon.
\]
The square of the coefficient is \(716.650\ldots\le 718\). If \(\varepsilon<\eta/718\) with \(\eta\le 1/2\), then \(|v_z|^2<\eta\le 1/2<1\), so the comparison \(|v_z|\le(\sqrt{116}+16)\sqrt\varepsilon\) lies below \(1\) and may be squared. Then \(|c_z|=\sqrt{1-|v_z|^2}\ge 1-|v_z|^2>1-\eta\), because \(\sqrt{1-u}\ge 1-u\) on \([0,1]\).

On a trivial bond, \(|c_x-c_y|\le 2\sqrt\varepsilon\). For \(\varepsilon<1/1436\) one has \(2\sqrt\varepsilon<1\). Opposite signs with both absolute values greater than \(1-\eta\ge 1/2\) would give \(|c_x-c_y|>1\). The trivial graph connects the block, so all twenty-five signs agree. This is Lemma 3. The passage from a bad block to \(E_t\ge 1/1436\) is the contrapositive at \(\eta=1/2\).

A separate bound covers one part of the bad set. If every \(|c|\ge 1/2\) and the signs are not constant, connectivity of the grid produces a bond whose endpoints have opposite signs. On that bond
\[
\langle S,\operatorname{Ad}(b)S'\rangle\le -|c||c'|+|v||v'|\le\tfrac12,
\]
so the bond energy is at least \(1/2\). The weight is at least \(1/2\), and the block energy is at least \(1/4\). The search did not approach this floor.

**Numerical search.** Coordinate descent on \(S^3\), with one site held at a fixed value of \(c\), from random and near-constant starts: 60 starts at each of the 25 sites for \(c=\pm 1/2\), and 15 starts for \(c\in\{0,\pm 1/4\}\). Eighty further runs held two sites at opposite values. The least energy found on a bad block is \(0.282054\), at a corner site with \(c=1/2\) and every other first component positive. The same value, to all six digits, is the corner minimum reported from the author's descent. The least opposite-sign energy found is \(1.085081\). Both lie above \(1/1436\approx 0.000696\). The search is not a certified global minimum. It is far enough above the lemma's floor that the floor is not an artifact of an arithmetic slip in the path estimate.

## 5. Lemmas 4 and 5

The normalized surface measure of \(S^3\) has density \(\frac2\pi\sin^2\psi\) in the polar angle from \(e_0\). The cap \(|S-e_0|\le\epsilon\) contains the cone \(\psi\le\epsilon\), because \(|S-e_0|=2\sin(\psi/2)\le\psi\). On \([0,\pi/2]\), \(\sin\psi\ge 2\psi/\pi\). For \(\epsilon\le 1\),
\[
\sigma(C)\ge\frac2\pi\int_0^\epsilon\Bigl(\frac{2\psi}{\pi}\Bigr)^2\,d\psi=\frac{8}{3\pi^3}\epsilon^3=a\epsilon^3.
\]
If every spin lies in \(C\), then \(|S_x-\operatorname{Ad}(b_{xy})S_y|\le 2\epsilon\) and \(e_{xy}\le 2\epsilon^2\). The torus has \(2L^2\) bonds, so \(\kappa E\le 4L^2\) when \(\epsilon=\kappa^{-1/2}\). Hence \(Z\ge(a\epsilon^3)^{L^2}e^{-4L^2}\). With \(L^2=16|\mathbb T|\) and \(\epsilon^{48}=\kappa^{-24}\),
\[
Z\ge\bigl(a^{16}\kappa^{-24}e^{-64}\bigr)^{|\mathbb T|}.
\]
Lemma 4 follows for \(\kappa\ge 1\).

Lemma 5 is the chessboard estimate applied to the bad-block indicator on \(\gamma\) and to the constant \(1\) off \(\gamma\). The right-hand side reduces to \(\langle\prod_s f^{[s]}\rangle^{|\gamma|/|\mathbb T|}\). On the event that every block is bad, \(\sum_s E_s=E\ge\delta|\mathbb T|\), so the expectation is at most \(Z^{-1}e^{-\kappa\delta|\mathbb T|}\). Lemma 4 turns this into \(w^{|\mathbb T|}\), and the root produces \(w^{|\gamma|}\). The permutation invariance of the indicator makes the template orientation irrelevant. Given Lemma 2, Lemma 5 is correct.

## 6. Lemma 6

Timár's visible outer boundary, in the extract, is the set of vertices adjacent to \(C\) that can be joined to the exterior point by a path missing \(C\). Lemma 2 of that text assumes a generating set of the cycle space that is chordal in a larger graph, and concludes that the visible boundary is connected in the larger graph. The sentence after the lemma states the case of a box: if \(C\subset B_n\), the outer boundary of \(C\) in any component of \(B_n\setminus C\) is \(*\)-connected.

The note cuts the torus of blocks to the grid \(Q=\{0,\dots,2N-1\}^2\). That graph is a box. Its cycle space is generated by the unit squares, and the four vertices of a unit square are pairwise \(*\)-adjacent, so the generating set is chordal in the \(*\)-grid. The set \(\gamma\) in the note is the visible boundary, in \(Q\), of the \(Q\)-component \(C\) of the sign of \(B_u\), seen from \(v\). Timár's box sentence applies.

A point of \(\gamma\) shares a side with a block of sign \(s\). It therefore shares a site with that block, so it is not of sign \(-s\). It is not of sign \(s\), or it would lie in \(C\). It is bad. The same site-sharing forbids opposite signs for blocks that meet only at a corner; those pairs are not needed to build \(\gamma\).

Cutting the torus deletes the wrap-around edges. The implication used in the proof is internal to \(Q\): if \(B_u\) and \(B_v\) have opposite signs, then \(v\notin C\), the grid is connected, and the component of \(v\) in \(Q\setminus C\) meets \(C\), so \(\gamma\) is nonempty and separates \(u\) from \(v\) in \(Q\). A cluster that wraps around the torus may split into several \(Q\)-components. The visible boundary of the component that contains \(u\) still separates \(u\) from \(v\) inside \(Q\), and its vertices are bad for the geometric reason above. A non-contractible interface has at least \(2N\) blocks and is included in the sum. The deleted edges are not required for the covering of the event.

A \(*\)-connected set of \(n\) vertices has \(\ell_\infty\) diameter at most \(n-1\) in the coordinate geometry of \(Q\), which does not wrap, so it lies in some \(n\times n\) window \(W\subset Q\). If \(n\ge 2N\), every point of \(Q\) is within distance \(n\) of every other point. If \(n<2N\), the window fails to span \(Q\) in either coordinate. The complement of a rectangle with that property is connected in the grid: a point outside the window lies on a free row or a free column, and those lines meet. A connected complement cannot contain both \(u\) and \(v\) while \(\gamma\subset W\) separates them, so one of \(u,v\) lies in \(W\), within distance \(n-1\) of every point of \(\gamma\). The counting uses the weaker distance \(n\).

The number of \(*\)-connected \(n\)-sets containing a given vertex is at most \(8^{2(n-1)}=64^{n-1}\): a spanning tree has a tour of \(2(n-1)\) steps, and the \(*\)-grid has degree \(8\). The number of centers within distance \(n\) of \(u\) or of \(v\) is at most \(2(2n+1)^2\). Lemma 5 and the union bound give
\[
\sum_{n\ge 1}2(2n+1)^2\,64^{n-1}w^n
=\frac1{32}\sum_{n\ge 1}(2n+1)^2(64w)^n.
\]
For \(64w\le 1/2\), \((64w)^n\le(64w)\,2^{-(n-1)}\), and
\[
\sum_{n\ge 1}(2n+1)^2 2^{-n}=33,
\]
by the standard generating functions \(\sum x^n=x/(1-x)\), \(\sum nx^n=x/(1-x)^2\) and \(\sum n^2x^n=x(1+x)/(1-x)^3\) at \(x=1/2\). The prefactor is \((64/32)\cdot 2\cdot 33=132\). The probability is at most \(132w\).

Lemma 6 is correct, and the cut is legitimate.

## 7. The threshold and Corollary 2

Let \(G\) be the event that the blocks of \(x\) and of \(y\) are both plus or both minus. On \(G\), \(c_xc_y>1/4\). Off \(G\), \(c_xc_y\ge -1\). The complement of \(G\) is covered by the bad event at the first block, the bad event at the second, and the opposite-sign event, with probabilities at most \(w\), \(w\) and \(132w\). Thus
\[
\langle c_xc_y\rangle
\ge\tfrac14\mu(G)-\bigl(1-\mu(G)\bigr)
=\tfrac14-\tfrac54\cdot 134\,w
\]
whenever \(64w\le 1/2\). The coefficient \(\tfrac54\cdot 134=167.5\) gives the value \(1/8\) at \(w=1/1340\). At the note's smaller threshold \(w=1/2144\),
\[
\tfrac14-\tfrac54\cdot 134/2144=0.171875>1/8.
\]
Both thresholds imply \(64w\le 1/2\). With \(\delta=1/1436\),
\[
\log w=16\log(1/a)+64+24\log\kappa-\kappa/1436,
\]
and \(16\log(1/a)=39.253766\). The derivative \(24/\kappa-1/1436\) is negative for \(\kappa>24\cdot 1436=34464\). The values are \(\log w(6.2\times 10^5)=-8.401714\) and \(\log w(6.3\times 10^5)=-14.981494\), against \(\log(1/2144)=-7.670429\). The bound \(\langle c_xc_y\rangle\ge 1/8\) holds at both couplings, for every \(N\ge 1\) and every pair of sites. Theorem 1 follows, with room in the constant.

For \(SU(2)\) in the fundamental representation, \(\frac12\operatorname{tr}U(g)=\frac12\operatorname{tr}U(g)^{-1}=c\), and
\[
c_xc_y=\frac14\sum_{m,k=1}^2 U(g_x)^{-1}_{mm}\,U(g_y)_{kk}
\]
holds configuration by configuration. The weight \(\exp(-\kappa E)\) differs from the layer weight of Durhuus–Fröhlich (1.19) for the diagonal pair \((b,b)\) by the constant factor coming from the \(1\) in each bond energy. Their coupling and the note's coupling are related by \(\kappa=2\beta\), because \(\operatorname{Re}\chi(g_x^{-1}bg_yb^{-1})=2\langle S_x,\operatorname{Ad}(b)S_y\rangle\). This is the normalization recorded in YM-R109, Section E2.2.

Hypothesis (1.35) bounds every one of the sixteen matrix elements by \(e^{-V(y-x)}\), uniformly in the external field. The identity then yields \(|\langle c_xc_y\rangle|\le e^{-V(y-x)}\). Theorem 1 gives \(\langle c_xc_y\rangle\ge 1/8\) at every separation on every torus \((\mathbb Z/8N)^2\). Hence \(V\le\log 8\). No function with \(V(j)\to\infty\) satisfies (1.35) for the pair \((b,b)\). One pair is enough, because the hypothesis is uniform in the field.

The same lower bound passes to every weak limit of the periodic measures: for each fixed pair of sites, \(c_xc_y\) is a continuous function of those two spins, and the finite-torus expectations are at least \(1/8\) for all large \(N\). Limit points exist by compactness of \((S^3)^{\mathbb Z^2}\). The corollary claims these limits and no others. It does not claim free boundary conditions, and it does not claim that every infinite-volume Gibbs state has long-range order. The symmetry \(S\mapsto -S\) forces \(\langle c_x\rangle=0\) on each torus, so the theorem is a two-point statement. Remark 4 of the note, which declines to identify the pure states, matches what the proof gives.

The largest modulus among the sixteen expectations is at least \(1/8\): if all four diagonal contributions had modulus strictly less than \(1/8\), their sum could not have real part \(4\langle c_xc_y\rangle\ge 1/2\). The sentence in the Result is correct.

The averaged hypotheses of YM-R109, Section E4, are expectations over the Yang–Mills measure of a slice. A lower bound at one periodic field does not bound those expectations. The note does not claim that it does.

## Revision of yesterday's conclusion

Section 5.2 of `YM-R111g-grok-pinned-layer.md` has to be revised in its scope, and it stands inside that scope.

The criterion used there is Friedli–Velenik, Example 10.10: for a reflection through edges, the crossing bond is written as \(\sum_m C^{(m)}\Theta(C^{(m)})\) only when every component coupling is nonnegative, hence only when \(R(b)=I\). Under that restriction, a field symmetric under edge reflections between neighboring blocks carries curvature only inside the blocks, and the search recorded there found only commuting holonomies. Reflections through every nearest-neighbor line still force every bond into the center. Those statements are about reflections through edges.

They do not forbid reflection positivity for reflections through sites. Example 10.9 has no crossing bond and no sign restriction. The field of the present note is invariant under the site reflections in every even line, has period four, and has holonomies \(i\) and \(-j\) at a common site. Curvature and a two-direction chessboard estimate are compatible for this interaction. The obstruction was the edge-reflection representation of the Hamiltonian, not the presence of curvature.

## Programs

From this directory:

```text
rustc -O grok_review_check.rs -o grok_review_check && ./grok_review_check
```

The run writes the same text as `grok_review_check.txt`. The last line is `ALL REVIEW CHECKS PASSED`. The binary uses only the Rust standard library.

The program checks (F1), (F2) and (F3); the three paths and the distances; non-commutation of the transported holonomies \(i\) and \(-j\); connectivity of the trivial graph on the block and on the \(16\)-torus; the weight partition; the quadratic form; the arithmetic of \(a\), of \(718\), of the sum \(33\) and of the coefficient \(132\); and the logarithms of \(w\). It then tests the overlapping chessboard on two Ising systems, by exact enumeration of \(2^{16}\) configurations:

- one dimension, \(L=16\), blocks of five sites, couplings of period four and not of period two, including the pattern \([1.2,-0.8,-0.8,1.2]\);
- two dimensions, \(L=4\), blocks of three by three sites, couplings of period two and not of period one, with negative values.

In both systems the reflection-positivity samples are nonnegative, the shift identity holds to rounding error, and the chessboard ratio \(|\mathrm{LHS}|/\mathrm{RHS}\) stays below \(1\) (worst ratios \(0.720\), \(0.536\) and \(0.637\)). A coupling that breaks the reflection gives \(\langle f\,\Theta f\rangle=-0.582\) for \(f=s_1-2s_2\). The block-energy search is the coordinate descent described in Section 4.

`ym-mon -1` exited with a bash subscript error before producing a CHECK line. Memory was read from `/proc/meminfo` (about 15 GB available). The run is a short Rust process.

## Not proved, not checked

- The global minimum of the block energy on the bad set. The value \(0.282054\) is the least energy the search found.
- Free, plus, and other boundary conditions; the decomposition of a periodic limit into pure states; uniqueness.
- Hypothesis (1.35) for a limit that is not a limit of these periodic tori.
- The averaged hypotheses (AH), (A2) and the block criterion of YM-R109.
- Groups other than \(SU(2)\), and representations other than the fundamental representation.
- Remark 3 of the note, on period two, was not re-proved by a program. It is not used in Theorem 1.
- Friedli–Velenik was read in the extract through Theorem 10.11, Lemma 10.13 and Examples 10.9 and 10.10. The original article of Fröhlich, Israel, Lieb and Simon was not opened.
- Timár was read in the extract through Lemma 2 and the box sentence. Theorems 3 and 4 of that paper are not used.
- The two-dimensional Ising test used polynomial functions of the block; the one-dimensional test used arbitrary tables. Neither is the \(SU(2)\) measure.
- The original papers of Durhuus–Fröhlich were used through the digest in `YM-R109-layer-reduction.md`.
