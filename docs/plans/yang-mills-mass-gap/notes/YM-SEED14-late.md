# YM-SEED14. A late Wilson link and the information carried by cell walls

## Result

A local change of reveal order separates a sparse early set from a dense late set of chords on the actual two skins of SEED13. For all sufficiently large integers H take
\[
 R=H^{10},\qquad S=H^9,\qquad
 s\ge (10R)^4,\qquad \beta\ge(10R)^{80}.                            \tag{1}
\]
Keep both physical labels fixed. Let \(I_e\) be the conditional information on a fresh chord given its exact prefix and label, as in SEED13 (3). In either direction we obtain the following.

* With all nearby tangential links already revealed, a last bulk chord costs at most
\[
 I_e\le \frac32\log(1+\Delta_H/\lambda_\infty)+O(H^{-5})
     =\frac{\pi^2}{240\lambda_\infty H^4}+O(H^{-5}).                 \tag{2}
\]
The constants are defined in (11). One may take such a last chord in each of \(\asymp(s/R)^3\) tiles in one legal order.
* For any integer \(2\le b\le H\) there is an order with at most \(C s^3/b\) early chords. For the late chords,
\[
 \boxed{\displaystyle
    \sum_{e\ {\rm late}} I_e\le C s^3\,\frac{b\log(2b)}{H^4},
       \qquad I_e\le C b^{15}H^{-4}\quad(e\ {\rm late}).}            \tag{3}
\]
The sum uses the joint conditional entropy of each tile. It is substantially smaller than the count times the individual bound.

For example \(b=\lfloor H/\log^2 H\rfloor\) leaves an \(O(\log^2 H/H)\) fraction of the chords early. At the intermediate width H this fraction carries \(1-O(1/\log H)\) of the inner skin information even after conditioning on the original outer label. That lower statement concerns the intermediate skin only. The upper estimates (2)–(3) also hold at the full separation.

## Labels

**Conjectured** pending independent review. **Source-claims** for the earlier Wilson inputs. Three parallel same-family readers contributed checks and arguments on the ordering, the inverse precision and the transverse wall estimate. Paper only.

## Evidence and dependencies

Use SEED4 (6), the pointwise R161b (1) input as in SEED11, SEED10 §3 and SEED11 §§1–4 for the local Wilson comparison. The label and cost are those in SEED12 §§4–6 and SEED13 §1. The modified order below uses the same fresh-square rule.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show c7e82a795:"$N/YM-SEED6-signed.md" | sed -n '177,194p'
git show c7e82a795:"$N/YM-SEED11-propagated.md" | grep -n '^###'
git show c7e82a795:"$N/YM-SEED13-attenuation.md" | grep -n '^###'
~~~

### 1. Two labels and one exact prefix

Use the periodic \(4s,8s,8s,8s\) probability law with density proportional to
\(\exp[-\beta\sum_f(1-\operatorname{ReTr}U_f/2)]\) against product probability Haar. Let \(\partial_k\) contain the positive links anchored on the one-anchor boundary of \([-k,s-1+k]^4\). Use \(X=\partial_i,\ i=\lfloor s/4\rfloor\) and \(Y=\partial_j,\ j=\lceil3s/4\rceil\). The fixed A and C are the clipped, rounded, squared sine-weighted flux readings of the framed 12-faces on the positive time facets of X and Y, respectively, with all paths, normalization and rounding as in SEED12 §5.

Use either \((L,O,P,Z)=(X,Y,C,\partial_{i+H})\) or \((Y,X,A,\partial_{j-H})\). Let B consist of all L links previously revealed, and let U be either the next link or a consecutive group. For a chord, changing to its fresh square is a Haar isometry given B. With \(\mathfrak h\) denoting entropy against probability Haar, separation gives
\[
 I(U;O\mid B,P)\le I(U;Z\mid B,P)
       =\mathfrak h(U\mid B,P)-\mathfrak h(U\mid B,Z).              \tag{4}
\]
Indeed the conditional law on the L side given Z is unchanged by the O side, also after conditioning on B. P is a function of O. All entropies here are averaged, including over the true B and P. No worst-case flag or reweighting of B enters. When an edge attaches a fresh vertex, the gauge there fixes the earlier links and the entire other reading and pin support. This step costs zero on both sides of (4).

### 2. A reachable late set

Translate the cube of L to \([0,m-1]^4\). Subdivide every coordinate into b-edge intervals with a possible shorter final interval, \(K=\lceil(m-1)/b\rceil\) in total. We expose all edges of the two-dimensional walls of this coarse surface grid before working in the interiors of its three-cells.

1. Build the coarse surface one-skeleton in the bottom, side and top order of SEED6 §6. A coarse tree attachment uses the entire subdivided path. For a coarse chord, three sides of one coarse rectangle are available. Its interior has never been filled, since that would have exposed the missing side. Sweep rows parallel to the missing side, starting from its opposite. The endpoints on the two side walls are present. Attach new row vertices by perpendicular stems from the last row, then add the parallel unit links by fresh squares. This also fills the missing side.
2. For any unfilled wall rectangle with all four sides present, stop that sweep at the penultimate row. Fill the last perpendiculars in order from a side rim using its perpendicular and the two parallel rows. The procedure also works at width one. Different wall interiors do not overlap.
3. Choose one tangent direction as vertical on each facet. In every three-cell attach the interior vertices in vertical columns from its bottom through the penultimate layer. Postpone the last vertical jumps to the top wall. All horizontal edges inside the cell off the walls can now be added layer by layer by vertical squares. The terminal jumps can then be added by squares in order of increasing transverse distance from the rim. Call these horizontal chords and jumps the cell list. In a cell of lengths \(a,d,c\) with height c there are
\[
 (c-1)[a(d-1)+d(a-1)]+(a-1)(d-1)=2adc-ad-ac-dc+1
\]
such chords. Summing over all cells gives \(8[2(m-1)^3-3K(m-1)^2+K^3]\).
4. The extra links of the one-anchor convention can be finished before the cell lists. Outward links from positive faces are leaves. An interior endpoint reached from multiple lower faces has the additional squares of SEED6 §6, using surface links near the facet intersections. Finish any needed rim cells first. Use the first incoming attachment as a tree link and add the others as chords.

Take disjoint tiles of \(R^3\) tangent vertices on each facet with six-site gaps as in SEED11 §2, increasing the margins from the facet edges to \(2R\). This costs \(O(R/s)\) in relative volume. In particular when revealing Y the perpendicular facets of the smaller Z and their one-link extensions miss each prism below. Use a Cartesian array of whole tiles up to the end strips. Retain only cells of lengths \((b,b,b)\) at distance at least S from the rim inside one tile. Finish **all** excluded cell lists early. All walls and all interior stems are early as well. A fraction at most \(C((S+b)/R+R/s)\) of the facet volume is lost to discarded cells, gaps, margins and end strips. The cycle rank of L is \(16m^3+O(m^2)\). Together with the count above this gives the early count in (3). The remaining lists can be processed one tile at a time. Place a central cell last in each tile, ending with one jump. Its other tangential neighbors out to distance \(c_0R\) for an absolute \(c_0>0\) are now known. This gives (2) at one chord per tile. For the dense bound we keep the actual remaining holes throughout.

### 3. Scalar energies in a tile

Write t for the coordinate normal to the facet directed toward Z. Denote the still unrevealed list within a tile by E, and embed E by zero into the tangential plane, using \(J_E\). In each of the following domains set the tangent field at \(t=0\) to \(J_E x\) and minimize the sum of squared scalar linear curls. This defines \(x^*Q x\). Use the following subscripts.

* F uses the open R-vertex tangent grid with \(-R\le t\le R\) and every internal link free apart from the plane prescription.
* A uses the infinite lattice, with square-summable potentials and zero plane data off E. The subscript A on matrices is unrelated to the physical label.
* D uses the prism \([-1,R]^3\) tangentially and \([-R,H]\) normally. Allow only links incident to at least one strictly interior vertex. Prescribe the plane **including** the extra tangential attachments to the rim. All other fixed values are zero. These are fluctuation boundary conditions.

An edge outside E on the prescribed plane always has value zero. Removing holes takes principal submatrices. By restriction, extension by zero and the curl norm bound,
\[
          0\prec Q_F\preceq Q_A\preceq Q_D\preceq16 I.              \tag{5}
\]
For the floor, write \(a_k\) for horizontal components at height k within each retained b-cell and j for the terminal jumps, all extended by zero on their corresponding walls. The vertical face rows are \(a_{k+1}-a_k\) except for the last row where one subtracts the transverse gradient of j. Here \(a_0=a_b=0\). Summing rows gives minus that gradient. Partial sums up to the last interior layer control \(\sum_k\|a_k\|^2\) by \(b^2\) times the squared face norm. Cauchy and the path inequality from the zero rim give the analogous bound with \(b^3\) for \(\|j\|^2\). Shared wall faces vanish. Hence
\[
           Q_F^{-1}\preceq C(b^2 P_a+b^3 P_j)\preceq C b^3 I,        \tag{6}
\]
with the two coordinate projections onto horizontal links and jumps. This holds for every subset of the original holes. When one edge remains the floor is absolute by an incident tangent square.

### 4. A two-sided conditional entropy comparison

Take \(T=E\) for the whole remaining tile or \(T=\{e\}\) for its next edge. Write
\(V_*=(Q_*^{-1})_{TT}\). In (4) use \(U=U_T\), with all other unrevealed edges left unobserved. Then
\[
 \boxed{\displaystyle
 I(U_T;Z\mid B,P)
       \le \tfrac32\log\frac{\det V_F}{\det V_D}
                      +C(b^6R^{-1/2}+R^{-8}).}                      \tag{7}
\]
The error here is for the group, and the power of b can be dropped if E is a singleton. We give the details because conditioning on a common *additional* list in both entropies would not in general give an upper bound.

**Lower bound with Z.** Let \(L_\beta=(3/2)\log\beta+\log(2\pi^2)\). In the second entropy on the right of (4) condition further on the exterior of D, meaning all links other than those allowed in D, and on a full forest rooted at boundary vertices. Within the allowed list, the actual prefix includes every plane tangent except E, including all tangential attachments to the lateral rim at \(t=0\). The tile margin keeps other facets out. The normal links of L here are spikes from plane vertices to distinct vertices at \(t=1\) or \(-1\), depending on the facet and direction. Pins of Z that are free in D, if any, are normal spikes from its endpoint at H into \(H-1\). This covers both signs of the facets and the inward direction. Other B and Z readings are already exterior.

Use an observed plane tree of depth \(O(R)\) spanning the tile, one observed pendant to the boundary at \(t=0\), and all the indicated spikes in the forest. Indeed the observed wall grid connects with paths of length \(O(R)\) by following walls to the coarse axes, then the vertical stems reach all interior vertices. The completed outer strips are connected to this grid. A shortest-path tree in the observed graph thus suffices. The two spike sets are disjoint for \(H\ge3\). Complete by shortest paths to the existing rooted set or boundary. Let M be the observed nonforest plane links, including the extra lateral attachments not in the forest.

At given exterior and forest, remove the forest by interior gauge after setting a boundary tree to one. This acts separately on the remaining links by Haar isometries. At good exterior the shifted Gaussian comparison of SEED10 (11)–(12) applies exactly as in SEED11 §3. All paths have length \(O(R)\), the volume is \(O(R^4)\), and we take the sixteenth moment in the boundary loop argument. Each scaled loop angle has sixteenth norm \(O(R^2)\) by SEED4 (6) and \(O(R^2)\) elementary swaps. Hence bad exterior, with any scaled boundary residual exceeding \(R^3\), has probability \(O(R^3 R^{-16})=O(R^{-13})\). For either marginal on \(M\cup T\) or on M, in scaled shortest logs, the entropy error from the shifted Gaussian is \(O(R^{-8})\). Indeed the normalized density ratio is within \(C R^{-12}\) of one on the central chart, the expected squared marginal Mahalanobis norm in the Gaussian is its dimension at most \(C R^4\), and the tails with this factor are negligible by SEED10 (11). Marginal KL is at most the full \(O(R^{-12})\). The expected log Jacobian after separating \(-L_\beta\) per edge has the same small bound. Subtract the two entropies **before** averaging over extra observed chords. This uses no uniform approximation at fixed values of M.

In the Gaussian conditional covariance set the fluctuations of M and the forest to zero. Its three color blocks on T are \(V_D\). To see this, any potential in D with the prescribed plane data can have all its forest values removed by a gradient zero on the boundary. The pendant and the plane tree already vanish, so the gradient potential is zero on every plane vertex. This preserves all plane values including the attachments. The same gradient removes the spikes. Minimizing over everything else gives \(Q_D\) on E and marginalizing gives \(V_D\) on T.

On bad exterior we can still use \(-|T|(L_\beta+C)\) by the one-link cap and the chain rule, since the exterior event does not involve the unobserved links. The lost Gaussian term is at most \(C|T|\log(2b)\) there by (5)–(6), giving less than \(O(R^{-8})\) after averaging. Consequently
\[
 \mathfrak h(U_T\mid B,Z)\ge
 -|T|L_\beta+\tfrac32\log\det(2\pi\mathrm e V_D)-C R^{-8}.           \tag{8}
\]

**Upper bound with the exact label.** Drop all conditioning except the observed internal tangent links of this tile. Choose the observed tree above to set its links to one using only those readings. Write z for the scaled shortest logs of the resulting internal plane links. Let \(D_s\) be the scalar tangent curl and \(C_F\) the open F curl projection compressed to **all** internal tangent faces at \(t=0\). We use
\[
 E[(D_s z)(D_s z)^*]\preceq C_F\otimes I_3 + W,\qquad
                     W\succeq0,\quad \operatorname{tr} W\le C R^{-1/2}.  \tag{9}
\]
All maps on colored arrays act identically on the three colors.

First use the scaled logs of the actual plaquettes transported by this tree. The proof of SEED11 (13) applies to this full face list. For clarity, in a larger box of side \(6R\) join the tree root to the boundary along the normal and complete the forest. Its pinned curl projection \(C_{\rm big}\) on the list obeys \(C_{\rm big}\preceq C_F\) by restriction. The actual second moment minus \(C_{\rm big}\otimes I_3\) is bounded below by \(-C R^{-6}I\) by the central chart comparison, allowing dependent faces. Its trace is at most \(C R^{-1/2}\), since each face costs \(O(R^{-7/2})\) by the internal diagonal lower and the pointwise bulk-action bound in SEED11 (13). Adding \(C R^{-6}I\) costs \(O(R^{-3})\) in trace.

Replacing a transported face log by the oriented sum of edge logs costs \(O(R^4/\sqrt\beta)\) per face in second norm. Each tree loop has length \(O(R)\), so the fourth norm of its angle is \(O(R^2/\sqrt\beta)\) by sorting and SEED4 (6). For four factors the log error is bounded globally by a constant times the sum of squared angles, using Taylor near one and bounded shortest logs elsewhere. The resulting outer-product change in trace norm is at most \(C R^7/\sqrt\beta\) by Cauchy and the bounded scaled second moments of faces. Add its absolute matrix value to W. This gives (9).

In the open box,
\[
 Q_F=J_E^*D_s^* C_F^\dagger D_s J_E,\qquad
             \|C_F^\dagger D_s\|\le4,                               \tag{10}
\]
with the inverse on the tangent curl range. The first identity minimizes squared full curl subject to prescribed tangent curl on the plane. A discrepancy in plane potential is a gradient on this open grid and can be removed by an extended gradient. For the bound use the open sine and cosine basis of SEED11 §4. At \(k_j=\pi n_j/R,\ 0\le n_j<R\), put
\(\kappa=\sum_j4\sin^2(k_j/2)\) and \(\omega=2\operatorname{arsinh}(\sqrt\kappa/2)\). Each transverse mode has curl multiplier \(\sqrt\kappa\) and the corresponding face eigenvalue of \(C_F\) is
\(\kappa/[2\sinh\omega\,\tanh((R+1/2)\omega)]\).
Thus the norm in (10) is bounded by \(\sqrt{4+\kappa}\le4\).

Let \(J_T\) now inject T into E. The test matrix
\(W_T=C_F^\dagger D_s J_E Q_F^{-1}J_T\)
has norm at most \(C b^3\), and \(W_T^* C_F W_T=V_F\).
By (10), \(W_T^* D_s z=z_T+\) a shift known from the retained readings. In Euclidean entropy we can subtract or add that shift before dropping those readings. By (9) the resulting second moment is bounded by \(V_F\otimes I_3\) plus a positive matrix of trace at most \(C b^6 R^{-1/2}\). Gaussian maximum entropy, \(V_F\succeq I/16\) and the Haar log Jacobian at most \(-L_\beta\) per link give the upper analog of (8) with F and error \(C b^6R^{-1/2}\). The trace estimate avoids multiplying this error by the number of holes. This proves (7).

### 5. The single-link response

Use normalized measure \(d\mu= d^3k/(2\pi)^3\) on \([-\pi,\pi]^3\) and the same dispersion as in §4. Define
\[
 \lambda_\infty=\tfrac23\int 2\sinh\omega\,d\mu,\qquad
 \Delta_H=\tfrac23\int \frac{2\sinh\omega}{e^{2H\omega}-1}\,d\mu
            =\frac{\pi^2}{360 H^4}+O(H^{-6}).                      \tag{11}
\]
The last asymptotic follows by replacing \(\omega\) with \(|k|\) and \(\sinh\omega\) with \(|k|\). The absolute error in the integrand is bounded by \(C |k|^2(1+H|k|)^2 e^{-cH|k|}/H\) using the cubic Taylor errors and \(\omega\ge c|k|\). The radial integral uses \(\int_0^\infty u^3/(e^u-1)\,du=\pi^4/15\), by series expansion.

Introduce \(Q_L\) on the same open tangent grid as F, with normal interval \([-R,H]\), zero tangent potentials at both endpoints and free normal links. This slab subscript is independent of which skin is being revealed. We have \(Q_F\preceq Q_L\preceq Q_D\), by zero extension in t and restriction in the tangent directions, respectively. For every retained edge e,
\[
 \begin{split}
 (Q_A)_{ee}&=\lambda_\infty,\qquad
 (Q_F)_{ee}\ge \lambda_\infty-C/S,\\
 (Q_L)_{ee}&\ge\lambda_\infty+\Delta_H-C/S,\qquad
 (Q_D)_{ee}\le\lambda_\infty+\Delta_H+C/S .                          \tag{12}
 \end{split}
\]
Diagonals always prescribe just one unit edge with **all** other plane values zero, regardless of E.

To verify this, write \(g_j=e^{ik_j}-1\) and \(\Pi=I-gg^*/\kappa\) off zero. The infinite plane symbol for \(Q_A\) before restriction is \(2\sinh\omega\,\Pi\). Indeed for plane data x the minimizing transverse extension is \(e^{-|t|\omega}\Pi\widehat x\), solving the three-term recurrence in SEED11 §1. Normal links remove the longitudinal differences. By symmetry the diagonal takes \(2/3\) of the scalar integral. With a zero plane at H instead, the multiplier becomes
\[
                 f_H=2\sinh\omega/(1-e^{-2H\omega}).
\]
For a single edge take tangent Fourier values \(a_t=h_t\widehat x\) with \(h_t=e^{t\omega}\) for \(t\le0\) and \(h_t=\sinh((H-t)\omega)/\sinh(H\omega)\) for \(0\le t\le H\). Set the normal values to \(g^*(a_{t+1}-a_t)/\kappa\). Substitution in the energy gives \(f_H\Pi\), also by the jump of the recurrence at zero. These potentials have bounded total squared norm uniformly in H since \(\sum h_t^2\le C(1+\kappa^{-1/2})\), \(\sum|h_{t+1}-h_t|^2\le2\) and \(1/\kappa\) is integrable in three dimensions. The same construction works on both infinite halves for \(Q_A\). Multiply the one-ended trial by a cutoff equal to one near e, vanishing beyond distance \(S/3\) laterally or toward negative t, with differences at most \(C/S\). It lies in D, including its zero terminal tangent plane. The product rule on each face gives energy at most the original plus \(C/S\) by the norm bound. This proves the last upper bound of (12).

For the lower bounds restrict tangentially to a subbox centered on the edge with numbers of vertices \(N,N-1,N-1\), taking the edge along the first axis and even \(N\asymp S/4\). For F also restrict the normal range to \([-N,N]\). In the open basis of §4 the weight of the central edge in the first coordinate is \(2/N\) for odd indices and zero otherwise. The other coordinates have weights \(2/(N-1)\) for even indices, half that at zero, and zero for odd indices. The transverse diagonal factor is \(1-|g_1|^2/\kappa\) on these indices, including when only the first axis is active. The free multiplier is \(2\sinh\omega\,\tanh((N+1/2)\omega)\), differing uniformly from \(2\sinh\omega\) by \(O(1/N)\). For L extend the lower normal end by zero to negative infinity. This gives the lower multiplier \(f_H\).

Both weighted sums approximate their octant means with error \(O(1/N)\). The midpoint rule in the first coordinate and the half initial cell in each of the other two are precisely the indicated weights for the normalized octant. The free integrand extends to a Lipschitz function at zero. For the pinned one the product is bounded and has gradient at most \(C(1+1/|k|)\) away from zero, uniformly in H, by differentiating \(f_H\). The cells within \(C/N\) of zero cost \(O(N^{-3})\) and the first derivative bound summed on the rest costs \(O(N^{-1})\). This proves (12). For \(E=\{e\}\), (7) and (12) now give (2).

### 6. Paying for many holes together

With \(T=E\) in (7) the log ratio equals
\[
 \log\det Q_D-\log\det Q_F
 \le\operatorname{tr}\big[Q_F^{-1}(Q_D-Q_L)\big]
       +\operatorname{tr}\big[Q_F^{-1}(Q_L-Q_F)\big].               \tag{13}
\]
The first trace is at most \(C b^3R^3/S\) by (6), positivity and (12). For the second trace we need only transverse control. Let \(\mathcal P\) project onto the transverse tangent subspace of the open grid, in the mode convention of SEED11 §4. For \(a=J_E x\),
\[
 \|\mathcal P a\|^2\le 3 b(3/2+\log b)\, x^*Q_F x.                 \tag{14}
\]

Here are details of the wall estimate. Write
\(f(\kappa)=2\sinh\omega\,\tanh((R+1/2)\omega)\), increasing from zero. In the product sine and cosine basis take, for each permutation \((i,j,k)\) in cyclic order, the scalar profile
\[
     u_i=\frac{d_j a_k-d_k a_j}{\sqrt{d_j^2+d_k^2}},
          \qquad d_j=-2\sin(k_j/2),
\]
interpreted as zero at zero denominator and using zero for missing edge modes. Each profile is a transverse unit projection or zero. The sum of their squared norms dominates \(\|\mathcal P a\|^2\) by replacing the denominators squared by \(\kappa\) and summing all curl components. Inverting just the vertex cosine transform in coordinate i, for fixed other indices, gives a profile zero on each i-wall of the b-grid. This holds because every tangential edge lying in such a wall is observed. Tile strips without cells are fully observed too. By the per-mode bound and \(d_i^2\le\kappa\),
\[
 \sum_i\sum_{\text{other indices}}\langle u_i,f(\Delta_i)u_i\rangle
    \le 3 x^*Q_F x ,
\]
where \(\Delta_i\) is the free path Laplacian. The expression on the right is three times the energy with multiplier \(f(\kappa)\) on the transverse part.

Split each i-line into intervals of at most b vertices each containing a zero. For example take each full span from its left wall up to but excluding the next wall. Before the first and after the last active complete span use the zero strips, with singletons if needed. Replacing the line Laplacian by the direct sum of free interval Laplacians can only decrease the profile energy. Indeed this energy minimizes a scalar extension with rows at \(t=-R,\ldots,R\), prescribed row at zero, squared line differences and squared normal differences. The free recurrence gives multiplier f, and deletion of the crossing terms proves the comparison.

On an interval of length l the nonconstant cosine modes have eigenvalues \(\lambda_n=4\sin^2(\pi n/(2l))\), with \(f(\lambda_n)\ge 2 n/l\). Use \(\sqrt{\lambda_n}\ge2n/l\), \(\omega_n\ge\operatorname{arsinh}(1)\sqrt{\lambda_n}\) on this range and \(R\ge l\). For profile energy E' the squared norm off the mean is at most \(l E'/2\). At the zero vertex the nonconstant modes cancel the mean, so the squared mean is at most \(\sum_{n=1}^{l-1}1/n\) times E' by Cauchy and the normalized cosine bound \(\sqrt{2/l}\). Singletons give zero. Summing proves (14).

The difference \(Q_L-Q_F\) is the compression by \(\mathcal P J_E\) of the nonnegative transverse multiplier difference
\[
 \delta f=\sinh\omega[\coth(R\omega)+\coth(H\omega)]
                  -2\sinh\omega\,\tanh((R+1/2)\omega).
\]
This follows from the diagonal Dirichlet and free Green functions of SEED11 §4. On nonzero indices it is at most \(C H^{-1} e^{-cH|k|}\), by the exponential formulas and \(R\ge H\). Its full transverse trace is at most \(C R^3/H^4\) by geometric sums. Equation (14) bounds the squared operator norm of \(\mathcal P J_E Q_F^{-1/2}\). Cycling the second trace in (13) therefore bounds it by \(C b\log(2b) R^3/H^4\).

Since \(S=H^9,\ b\le H\), both the lateral price \(C b^3 R^3/S\) and the group error of (7) fit in this bound. There are \(O(s^3/R^3)\) tiles. Apply the conditional chain rule inside each consecutive tile list, keeping its own true B and P at entry. This proves the sum in (3), with no independence assumption across tiles.

### 7. A bound for each actual remaining prefix

For the other assertion in (3), put \(u=Q_A^{-1}\delta_e\) on the current E. With \(\lambda=c b^{-3}\le1\) a lower spectral bound, we have
\[
                         \|u\|_1\le C\lambda^{-5/2}.                \tag{15}
\]
Use multiplication \(X_j\) by the jth displacement of the positive link anchor from the anchor of e. These multipliers commute with compression to any E. The infinite symbol from §5 has bounded first derivatives off zero and second derivatives bounded by \(C/|k|\). These bounds follow from \(\kappa\asymp|k|^2\) and differentiating \(2\sinh\omega\,\Pi\), and also give the weak derivatives since the boundary terms on a shrinking sphere vanish. Thus the commutator with \(X_j\) has bounded second-norm operator norm. The double commutator applied to v has second norm at most \(C(\|v\|_2+\||X|v\|_2)\). Indeed extend v by zero, Fourier transform in the displaced coordinates and use
\(\|\widehat v/|k|\|_2\le C(\|\widehat v\|_2+\|\nabla\widehat v\|_2)\).
Near zero integrate \(\operatorname{div}(k/|k|^2)=1/|k|^2\) against the squared norm of a cutoff times the polynomial and apply Cauchy. Away from zero the denominator is bounded below.

Commuting \(Q_A u=\delta_e\) once gives \(\||X|u\|_2\le C\lambda^{-2}\), using \(\|u\|_2\le\lambda^{-1}\). Commuting twice gives \(\||X|^2 u\|_2\le C\lambda^{-3}\), since \(Q_A X_j^2u\) is a sum of twice the first commutator on \(X_j u\) and the double commutator on u, up to signs. Split the first norm inside and outside radius \(\lambda^{-1}\). Cauchy bounds the parts by \(C\lambda^{-3/2}\|u\|_2\) and \(C\lambda^{1/2}\||X|^2u\|_2\), proving (15).

Write \(B_D=Q_D-Q_A,\ B_F=Q_A-Q_F\), both positive by (5). By the resolvent expansion about \(Q_A\), dropping a negative quadratic correction on the D side, for \(T=\{e\}\) we get
\[
 0\le V_F-V_D
 \le u^*(B_D+B_F+B_F Q_F^{-1}B_F)u
 \le C\|u\|_1^2(H^{-4}+b^3/S).                                     \tag{16}
\]
For the last bound use (12) on the diagonals, the geometric mean bound on positive matrix entries in absolute value, and \(B_F^2\preceq16B_F\). Since \(V_D\ge1/16\), (15)–(16) and (7) prove the individual estimate in (3). For instance \(b=\lfloor H^{1/32}\rfloor\) makes the late fraction tend to one with every late cost \(o(H^{-3})\). For the larger choice of b following (3) the individual estimate loses usefulness and the joint estimate is essential.

### 8. What the remaining chords carry

For either direction the SEED13 (10) estimate, with its original history and the auxiliary density centered at the fresh face, gives
\[
        \sum_{\rm late} r_e(1/8)^8
                  \le C s^3 b\log(2b)/H^4.                          \tag{17}
\]
The same bound holds with \(r_e(1/2)^{18}\). The proof is local to one fresh square and does not require the original order of the other links. These powers bound directional prediction costs. The direct information bound (3) can be used without taking roots of (17).

For the inner order let \(I_e(H)\) use the intermediate skin Z in (4), still with the original outer label C. SEED13 (14) and SEED11 give
\[
  \sum_{e\ {\rm in}\ X} I_e(H)
  =I(X;Z)-I(X;C)
  =4(s+2i)^3\left[\frac{\pi^2}{120H^3}+O(H^{-5})\right]+O(1).       \tag{18}
\]
The fixed alphabet bounds \(I(X;C)\) independently of s. For the late terms the proof of (3) already bounds \(I_e(H)\). Thus if \(b\log(2b)=o(H)\) the early chords carry all but a vanishing fraction of (18). The average cost on those early chords is at least \(c b/H^3\) at this width. An attempted uniform \(O(H^{-4})\) bound on all chords in this order would fail already at Z. The chain rule localizes information differently for different prefixes, while its total is unchanged.

### 9. A smaller input for the physical comparison

Let \(B_X,B_Y\) be the two early prefixes, stopped just before the first retained tile. Put \(\widetilde X=(B_X,A)\) and \(\widetilde Y=(B_Y,C)\). Write \(D=I(X;Y)-I(A;C)\) as in SEED12 and \(\widetilde D=I(\widetilde X;\widetilde Y)-I(A;C)\). Then
\[
 \begin{split}
 0\le D-\widetilde D
  &\le I(X;Y\mid B_X)+I(Y;X\mid B_Y)
          \le C s^3 b\log(2b)/H^4,\\
 0\le G(X;Y)-G(\widetilde X;\widetilde Y)
  &\le (32/27)(D-\widetilde D).                                     \tag{19}
 \end{split}
\]
Indeed the exact difference in the first line is
\(I(X;Y\mid\widetilde X)+I(Y;\widetilde X\mid\widetilde Y)\).
A deterministic refinement of the conditioning prefix **on its own side** reduces the corresponding residual by the chain rule, after enlarging the second target to X. For each remaining term apply (4) and (7)–(14) with a constant opposite pin. This is a separate application of the proof, since generally one cannot discard the opposite label in an upper bound by monotonicity. The second line is SEED12 (1) and the projection identity with the enlarged channels. It applies also with both early prefixes unaugmented if the right side uses the corresponding information difference.

The continuous coordinates needed in these enlarged channels can be reduced to the early chords. The tree attachments in each early prefix form a spanning tree. Transform all early chords to the frame of this tree with one fixed root. At fixed values of these framed chords the raw tree links are independent Haar even given both labels and the opposite reading. Indeed independent vertex gauges away from the root act transitively on the raw tree assignments, preserving all the named data. The two trees have disjoint vertices. Thus deleting their raw values preserves both information and the binary experiment. Equation (19) needs at most \(C s^3/b\) group coordinates per side plus the original finite labels, with no independent gauge chosen at the two ends of a *single* chord.

## Not done / not checked

**GAP:** Equation (18) supplies no lower bound at Y. Nor does (3) make the late sum absolutely small in (1). The width H is microscopic compared to s. A massless slab has the same one-link fourth power in (11). The two unresolved issues are the full-separation cost of the early list and a stronger propagation estimate for the remaining late sum. The physical table in SEED12 and the other masks still need their own controls.

For \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) keep the exact issued fit where required by SEED2. The integer H can increase when both s and the issued coupling increase, as in SEED13 (1). The estimates are finite and simultaneous at those indices. Any passage to a physical seed requires the remaining estimates jointly in the issued order, for example eventual cutoff success at frequently returned outer indices, with matching, reconstruction, parity and divergence hypotheses unchanged. No continuum gap follows.

## Resume here

The late bound pays for all cell interiors simultaneously by testing the transverse part of a constrained field. A next question is whether the remaining **wall** readings admit a second such comparison using their actual conditional precision after eliminating the interiors. One must pay the early prefix, including intersections and short end cells, and keep (18) as a control at H. Reapplying the one-link estimate with all interior links declared observed would use a different history.
