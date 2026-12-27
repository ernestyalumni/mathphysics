# YM-GLUE6n. Mask-dependent costs and weighted Wilson reveal trees

## Result

For the GLUE6j variance recursion one may test **each** pin mask against the number and weights of its own continuations. In particular the uniform sufficient bound on the reflected moment roots improves from \(1/79\) to \(2/131\) with strict slack, using only the geometry of earlier siblings. One may instead use the actual mask inequalities (4) or the two directional inequalities (6). These admit large costs on sufficiently sparse rows. GLUE6m supplies a finite integral test for each budget.

For ordinary Wilson links there is exact zero propagation for masks missing all twenty possible source neighbors, including 60 of the 80 singleton geometries. The opposite-sign singleton lower bound at GLUE6l is different. Near the displayed pins the two vector tests there survive projection to the stabilizer of the actual revealed links almost surely. This does not establish that far physical predictors realize those tests.

## Labels

**Conjectured** pending independent review. The path input is conditional. No target-coupling contraction, measurement or continuum identification.

## Evidence

I used GLUE6j (8a32c425f) for the conditional variance and returns, GLUE6ja (be48653eb) for reflection, GLUE6m (1f32c5f13) for thermal ratios and GLUE6l (614d69032) for the free-source control.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
sed -n '70,123p' "$N/YM-GLUE6j-martingale-shells.md"
git show be48653eb:"$N/YM-GLUE6ja-static-chessboard-odds.md" | sed -n '110,143p'
sed -n '80,108p' "$N/YM-GLUE6m-shell-pressure.md"
git show 614d69032:"$N/YM-GLUE6l-corner-odds.md" | sed -n '24,51p'
~~~

### 1. Keeping the mask in the cost

Work on uniform cells of side \(s\ge2\) in the ordinary SU(2) Wilson torus. Use the fitting periods and one common coloring of GLUE6ja. Write \(P\) for previously revealed whole cells, \(C\notin P\) for the current cell, \(B(C)\) for the closed unit box in cell indices, and \(N=B(C)\setminus(P\cup\{C\})\) for free neighbors. The local mask \(M\) records \(N\) relative to \(C\). Let \(q_M\) be the odds of GLUE6j (3), with the full free-source weight, evaluated at the actual values in \(P\cap B(C)\).

Assume, for every deterministic reveal path \(\pi\) of \(k\) transitions under consideration,
\[
             E_\mu\prod_{j<k}q_{M_j}\ \le\ \prod_{j<k} b_{M_j}.    \tag{1}
\]
Here \(\mu\) is the original periodic law. Use the same configuration throughout. For example it suffices that the GLUE6ja disseminated root of \(q_M^L\) is at most \(b_M^L\), individually by mask. Indeed in each color the chessboard product retains the separate factor at each visited box. Hölder with exponent \(L\) then gives (1) without taking a maximum over masks. One may use \(L=81\) on the closed three-cell grid or \(625\) on the five-cell grid, with the corresponding block counts even throughout. A budget certified on a different grid cannot simply be inserted at a single node of this argument.

Use \(B(m)=\prod_i 2m_i\) blocks at the base size in GLUE6m. For \(d\) growing axes and \(F_M=q_M^L\), a sufficient test for a chosen positive \(b_M\) is
\[
       U_{F_M}(m)\, U_1(m)^{\,2^d-1}
                    \le b_M^{L B(m)} D_1(m^{(d)}).                \tag{2}
\]
Here \(U\) bounds the indicated partition function above, \(D_1>0\) bounds the pure partition function below, and \(m^{(d)}\) doubles exactly those axes. Both pure factors are shared across masks. One can use the sharper GLUE6m (7) instead. Zero costs can be certified structurally.

### 2. A finite test retaining the actual sibling order

Before observing link values, choose orders of the time band and of free neighbors at every node. They may depend on the known combinatorics. If the ordered list is \(Y_1,\ldots,Y_n\), the child at \(Y_i\) sees
\[
                     P_i=P\cup\{C,Y_1,\ldots,Y_{i-1}\}.            \tag{3}
\]
In particular it has no access to later siblings as pins. Let \(\sigma\) be a finite state specifying at least the mask, optionally the incoming displacement and additional pin geometry. Let \(w(\sigma)>0\) be finite weights bounded above and below uniformly through the time return. A sufficient test on every possible row of states is
\[
              b_{M(\sigma)}\sum_{i=1}^n w(\sigma_i)
                                      \le\lambda w(\sigma),
              \qquad 0<\lambda<1.                                \tag{4}
\]
The empty sum is zero. The initial step can be exempt at the price of a bounded factor, since there are at most 80 initial choices and the finite local costs at fixed coupling and mesh are bounded. One then imposes (4) only on noninitial rows.

To verify a row for mask-only weights it suffices to record the radius-two pin bitmap at the parent. All child radius-one masks follow exactly by (3), so take the maximum of the **sum** over common allowed completions. If weights use radius \(r\) data, radius \(r+1\) is sufficient for that transition when the order, incoming step and any extra labels are specified. Arbitrary completions give a conservative finite test. Reachability restrictions must include every actual history. On a small torus identify offsets representing the same site, or enlarge the family by allowing independent copies of old pin statuses with the actual assignment among the possibilities.

For fixed states with allowed successor rows, the best strict contraction test of this form uses the map \(Tw(\sigma)=\max_{\rm rows} b_M\sum_i w(\sigma_i)\). For a given \(\lambda\), (4) is a finite family of linear inequalities with normalization \(w\ge1\). If one is free to choose one order per state, one may require existence of such an order before maximizing over the completions invisible to that state. Any chosen order must be used in (3). An equivalent strict test for a fixed set of allowed rows is \(T^h{\bf1}\le\delta{\bf1}\) for some finite integer \(h\ge1\), \(\delta<1\). Indeed (4) gives this for large \(h\) by monotonicity. Conversely for \(\delta\le\lambda^h<1\) take \(w=\sum_{j=0}^{h-1}\lambda^{-j}T^j{\bf1}\) and use subadditivity and positive homogeneity. This equivalence is for the specified row envelope, which may allow more histories than the torus.

The path sum in GLUE6j (7) is bounded using (1). Multiply each terminal path weight by its final state weight, sum from the leaves by (4), and divide by the minimum weight. This gives a constant times \(\lambda^k\). With unit weights the test is simply \(|N| b_M\le\lambda\). In particular for a singleton row this asks only \(b_M\le\lambda\).

### 3. A uniform improvement without enumerating masks

Take \(n=|N|\), and \(n_i=|B(Y_i)\setminus(P_i\cup\{Y_i\})|\). For a displacement \(Y_i-C\) with \(j\) nonzero coordinates, there are \(d_j=81-2^j3^{4-j}\) potential child neighbors outside the parent box. Inside that box only adjacent **later** siblings can remain free. Use the graph on the 80 nonzero offsets \(\{-1,0,1\}^4\setminus\{0\}\) joining pairs at maximum distance one. Write \(e(S)\) for the number of induced edges in a subset. Counting the later sibling exactly once per edge gives
\[
    \sum_i n_i\le H(N):=\sum_{Y\in N}d_{\mathrm{type}(Y-C)}+e(N)
                      \le {131\over2}n.                          \tag{5}
\]
Here is a fractional edge count proving the second inequality. The number of vertices of each type is \(8,24,32,16\), and \(d_j=27,45,57,65\). The matrix of numbers of neighbors by type has rows indexed by the type of the vertex. The second matrix assigns the indicated fraction of each incident edge to that vertex according to the type of its neighbor.
\[
 G=\begin{pmatrix}6&18&20&8\\6&12&12&4\\5&9&6&2\\4&6&4&0\end{pmatrix},
 \qquad
 S=\begin{pmatrix}
 1/2&5/12&1/10&1/8\\
 7/12&1/2&1/3&0\\
 9/10&2/3&1/2&0\\
 7/8&1&1&1/2
 \end{pmatrix}.
\]
For \(G_{ij}\) take the \(t^j\) coefficient of \((1+t)^i(1+2t)^{4-i}\) and subtract the vertex itself if \(i=j\). Opposite signs are forbidden where the first offset is nonzero. The two shares of each edge add to one and \(\sum_j G_{ij}S_{ij}=27/2\) for every type. Thus \(e(A)\le(27/2)|A|\) for any subset \(A\). For the entire graph \(e=1080\) and \(H=4160+1080=5240\). Deleting a set \(A\) lowers \(H\) by \(79|A|-e(A)\) because \(d_i+\sum_jG_{ij}=79\). This proves (5).

In fact \(w=n\) works directly, as pointed out by the PI. At depth \(D-1\) of the fixed-distance recursion the support is still free and at least one step away. If \(n=0\), the pinned neighbors isolate the source from all other free cells and its conditional variance increment is zero. Otherwise \(n\ge1\) pays the trivial terminal bound. Thus sum terminal paths with the terminal factor \(n\) and use (5) backwards. For \(b_M H(N)\le\lambda n\) on nonempty rows the initial factor is at most 80 and the variance decays as \(\lambda^{D-1}\). This estimates the needed variance even if the original unweighted sum over all formal terminal paths is larger.

For strictly positive weights take \(w=n+\eta\), \(\eta>0\). In (4) one may budget
\(b_M[H(N)+\eta n]\le\lambda(n+\eta)\).
In particular a common \(b<2/131\) suffices with \(\eta\) small enough. The bound with unequal \(b_M\) retains the dependence on the graph. Unit weights may be much better for sparse rows. One must use a single consistent weight function throughout the tree.

### 4. A directional alternative

There is a more flexible rate test. Let \(\tau_i\in\{-1,0,1\}\) be the signed cell time step to child \(i\) on the periodic lift. For **both** signs \(\epsilon=\pm1\), suppose there exist positive bounded state weights with positive minima and the same \(\gamma>0\) such that
\[
        b_M\sum_i e^{\epsilon\gamma\tau_i} w_\epsilon(\sigma_i)
                             \le w_\epsilon(\sigma).              \tag{6}
\]
This includes (4) with \(\gamma=\log(1/\lambda)\). It need not assign the same exponential price to a spatial step as to a time step.

For a real bounded test on a spatial slice, stop each path the first time its center is within one cell of the test support. A node with no children before then contributes zero by GLUE6j (6). The tree is finite because no center repeats. No earlier reveal meets the support. Expand the variance inequality on this deterministic tree and use the trivial terminal bound \((\operatorname{osc} f)^2/4\). Formula (1) applies to each stopped path regardless of its length. For initial time-band distance \(D\) from the test **in the time coordinate**, the absolute lifted time displacement on a terminal path is at least \(D-1\). For either sign, (6) sums the weighted paths with the exponential of the signed displacement to at most the initial weight. Split terminal paths by displacement sign, then sum the two bounds. The resulting expected variance per initial cell is at most
\[
 {(\operatorname{osc} f)^2\over4}\, e^{-\gamma(D-1)}
               \sum_{\epsilon=\pm1}
                    {\max w_\epsilon\over\min w_\epsilon}.
\]
As in GLUE6j, the time-band martingale sums over initial cells only once. Cauchy then loses half the exponent. First take the full time return through fitting periods at fixed spatial volume and separation, then the separation to infinity. Positivity and density for the normalized transfer give \(m_{\rm lat}\ge\gamma/(2s)\). In physical units the bound is \(\gamma/(2as)\). Its use along a running family needs the indicated rates on the appropriate volumes, as well as a separate match to the intended continuum limit.

### 5. Exact absent channels and a possible pruning

Distinct anchors in a plaquette differ by one coordinate step or by a difference of two positive steps, up to sign. Consequently a source can have a plaquette partner in at most twenty neighboring cells, namely \(\pm e_i\) and \(e_i-e_j\) for \(i\ne j\). If \(N\) misses all twenty, no free variable outside the source shares an exponent term with it. Its density (2) of GLUE6j is independent of the separator and \(q_M=0\) for all common pins and every coupling. This covers 60 singleton offsets, and even a mask with all 60 of those neighbors free and no others.

There is a finer exact check. Form the graph of source and hidden links joined by common plaquettes, omitting shell vertices. Retain components meeting a source link. Only shell links sharing a plaquette with a retained component can affect the conditional source law. Indeed the other components integrate to factors independent of the source that cancel in its normalization. Denote the relevant shell by \(S_0\). If it is empty the cost vanishes. Otherwise it suffices in GLUE6j (6) to reveal any list of free neighboring cells covering \(S_0\).

To justify this last reduction, \(E[f\mid P,X,\Sigma]=E[f\mid P,\Sigma]\) for a distant test and the conditional law of \(X\) given \(P,\Sigma\) depends only on \(P,S_0\). Thus \(g_0=E[f\mid P,S_0]\) satisfies \(E[g_0\mid P,X]=E[f\mid P,X]\) and \(E[f\mid P,X,S_0]=g_0\). The same correlation bound applies by restriction. Absorb the variance as in GLUE6j. Revealing whole cells covering \(S_0\) after \(X\) can only increase the conditional variance of the terminal prediction given \(P,X\), by nested projection. This gives the claimed upper recursion. If using this variant, update (3) and (4) with the actual revealed list. The full-list count (5) was proved for revealing all \(N\), since omitted cells can remain free.

### 6. Stabilizers and the lower-corner control

For an invariant distant test, the conditional predictions in GLUE6j are invariant under every site gauge fixing the already revealed links pointwise. This follows from the normalized density and Haar change of variables. It applies at each node with its own \(P\), and after revealing a cell one must use the new stabilizer. Fixing more links can shrink the group.

For the singleton mask in GLUE6l the graph of pinned edges contains a connected component through the vertices of every pinned cell of the local box. Indeed all cells at cell times \(-1,0,1\) other than \(C,Y\) are pinned. The negative layer is face-connected, every pinned middle cell touches it, and the upper layer minus \(Y\) connects to the middle layer, including via a lateral step for the cell over \(C\). Union of face-adjacent pinned cells connects their vertices by positive outgoing links. A pinned cell of width two already contains two elementary loops in disjoint coordinate planes sharing just the base vertex. Their holonomies almost surely do not commute, since the finite Wilson law has a density relative to product Haar and the two independent Haar loop products under that reference have a null commuting event. Thus the stabilizer there is a single common center sign almost surely. Propagation along pinned edges extends this sign throughout the component.

In GLUE6l notation the beginning \(b=(1,0,0,0)\) of \(D\) is incident to the pinned incoming link from \(b-v\), and its end belongs to the pinned cell \(Q\). The beginning \(h+t=(3,-1,0,0)\) of \(V\) is incident to the pinned incoming link from \(h+t-v\), and its end also lies in \(Q\). Hence \(D,V\) themselves are fixed by the generic stabilizer. At the exactly central assignment there is extra conjugation symmetry. Nevertheless the strict covariance test of GLUE6l survives in an open neighborhood by continuity, where the generic conclusion holds almost surely. For each such fixed pin configuration the auxiliary separator prior can also be averaged over its stabilizer. The conditional channel is covariant and the joint \(D,V\) law is unchanged under that averaging. Thus restricting both tests to stabilizer-invariant functions alone does not remove this obstruction to a uniform arbitrary-prior bound.

No assertion follows that the vector tests can be generated by actual far invariant predictors. Their smaller span, the actual exterior law, and the frequency of the neighborhood in a reflected product are separate questions.

## Not done / not checked

**GAP:** no contraction at the benchmark or along a running family. With unit weights the GLUE6l row would require a root below one, and its lower bound above \(1/79\) on the pointwise cost does not decide that question. No measured sample, formalization or independent review of this note is claimed.

## Resume here

Check the fractional charges, both signs of the stopping estimate and the stabilizer on the two endpoints. The remaining singleton channels split into the eight axial and twelve mixed-sign candidates by direct plaquette geometry, with a further possible distinction by orientation. A useful next calculation would bound the actual root for one such channel with its free-source weight retained.
