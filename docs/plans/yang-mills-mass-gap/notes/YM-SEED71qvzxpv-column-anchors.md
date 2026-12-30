# YM-SEED71qvzxpv. One spatial prediction per column

## Result and scope

Use the homogeneous four-dimensional SU(2) Wilson transfer T with coupling \(t\ge1\), spatial side \(2m\), even time period m and \(\log m\asymp t\). Let \(\rho=T^m/\operatorname{Tr}T^m\), and write \(P_d=1_{[d,1]}(\rho)\) for \(0<d\le1\). On any spatial patch P contained in a cube of side \(\ell\ge2\) the following bound is proposed for sufficiently large t:
\[
 \begin{split}
   \ell^4&\le c\log t,\quad
                   \psi\in{\rm ran}\,P_d,\quad\|\psi\|=1\\
   &\Longrightarrow\quad
   \left\|\operatorname{Tr}_{P^c}
              (|\psi\rangle\langle\psi|-\rho)\right\|_1
        \le C d^{-1/2}\exp(-c'\log t/\ell^3).                     \tag{1}
 \end{split}
\]
The constants are independent of d and of the location. The conclusion includes all bounded measurements on this patch. It does not estimate the absolute excited weight, the dimension of the indicated spectral space, or correlations on a region of fixed physical size.

**Conjectured** paper argument. **Source-claims** are PU at b86f7c3f7, in particular (60), §§16–18, (80) and §§20.1–3. The PI proposed the Green form estimate for the unaveraged rectangles in the review note on fully coupled two-cut mixing, then suggested spreading the exterior returns of the last edges. Here we combine that averaging with a separate compression of the coarse comparison in PU §20.2. No new lattice data enter the argument.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show b86f7c3f7:"$N/YM-SEED71qvzxpu-weak-seam-window.md"
~~~

## 1. Templates of low dimension

Enlarge P to all edges having an interior endpoint in the spatial cube with vertices \(\{0,\ldots,b\}^3\), where \(b\asymp\ell\). The enlargement can be traced out at the end. Keep the exterior z including every tangential shell link unchanged. As in PU §20, use gauge transformations at the interior vertices to set the edges to the predecessor in direction one to identity. The untransformed forest coordinates are independent probability Haar under the original Haar reference. The positive-eigenvalue wave functions are constant in those coordinates in this representation, giving a common rank-one factor. Write x for the remaining \(k\asymp b^3\) link variables, with product chord distance
\[
                         D(x,y)^2=\sum_{i=1}^k|x_i-y_i|^2 .
\]
For every remaining link start with the template \(v_i(z)\) of PU §20.1. Call a transverse edge one in direction two or three. A transverse link returns to the bottom shell via the thin first-coordinate rectangle, with the other three sides fixed by the forest or the shell. An outgoing last edge in direction one returns along the top to second coordinate zero, down that side, and back along the bottom.

For every transverse pair of neighboring columns of interior vertices, all the corresponding transverse edges along the first direction have **the same template**. It is the bottom shell link, in a common positive orientation, since both long sides of each rectangle consist solely of forest edges. The transverse edges with a shell endpoint need separate templates, but there are only \(O(b^2)\) such edges. Section 3 changes the last-edge templates by averaging over exterior routes. The last edges in direction one also number \(O(b^2)\). Thus there is a fixed list of \(a\le C b^2\) groups of sizes \(n_j\ge1\) with \(\sum n_j=k\), on each of which \(v(z)\) is constant. These groups include singleton exceptions.

Let \(\mathcal C\) be the subset of column-constant lists for this grouping. It is a product of \(a\) copies of SU(2) with distance
\[
                      D_{\mathcal C}(u,v)^2
                              =\sum_{j=1}^a n_j |u_j-v_j|^2 .
\]
We use only that the prediction belongs to \(\mathcal C\). Recovering z from the x variables is unnecessary.

## 2. The smaller coarse comparison

Put \(L^2=\lambda_*\log t\) with a sufficiently small fixed \(\lambda_*>0\). Write
\[
      \epsilon_{\rm ext}=\Pr_\rho\{D(x,v(z))>L/\sqrt t\}
\]
under the true thermal diagonal law. Let K denote the difference of the two x-reductions in (1). Delete this exceptional event in both purifications as in PU (72), obtaining \(K_0\). Since \(d|\psi\rangle\langle\psi|\preceq\rho\),
\[
          \|K-K_0\|_1\le C d^{-1/2}\sqrt{\epsilon_{\rm ext}} .       \tag{2}
\]
The kernel of \(K_0\) vanishes unless both points lie within \(L/\sqrt t\) of a common element of \(\mathcal C\). This follows by tracing the purifications over the same z. No state is normalized again after deletion.

Take product Haar cells in x of mesh \(\Delta/\sqrt t\) per link, with \(0<\Delta\le1\), as in PU §18.2. Let F be the projection onto their normalized indicators. Their diameters in D are at most \(C\sqrt{k}\Delta/\sqrt t\), at most \(L/\sqrt t\) in our range at large t. By PU (73)–(74),
\[
                       \|K-FKF\|_1\le C d^{-1/2}\sqrt{k}\Delta .   \tag{3}
\]

### 2.1. Assigning fine cells to coarse groups

For each fine cell choose one center x. Choose a nearest element \(u(x)\) of \(\mathcal C\), which exists by compactness. Drop the cell if \(D(x,u(x))>2L/\sqrt t\). All remaining cells are sorted by the coarse cell of \(u(x)\) in \(\mathcal C\), using product meshes
\[
                             L/\sqrt{a n_j t}
\]
in the j-th factor. Coarse diameters in \(D_{\mathcal C}\) are at most \(C L/\sqrt t\). Quantization concerns just the finite list of chosen centers, so ties can be settled arbitrarily.

Two coarse groups are neighbors when the distance of their coarse cells is at most \(8L/\sqrt t\). Keep only the blocks between neighboring groups. This operation, denoted \(\mathcal M\), includes deletion of the dropped cells.
* It fixes \(FK_0F\). Indeed a pair contributing to that matrix element has a common template. Each cell center is within \(2L/\sqrt t\) of it and its nearest point is within \(4L/\sqrt t\) of it. Neither cell is dropped.
* Every pair of actual points in retained neighboring fine cells has distance at most \(C_0 L/\sqrt t\) in D for an absolute \(C_0\). This follows by the triangle inequality through their centers, nearest points and the coarse cells. It does not require a common template for these points.
* Each coarse group has at most \(C^a\) neighbors. In the weighted distance the volume of a ball of radius h is at most
\[
              (C h/\sqrt a)^{3a}\prod_j n_j^{-3/2}.
\]
To see this integrate \(\exp(3a-3aD_{\mathcal C}^2/h^2)\) using the one-link radial bound of PU §20.2. The neighboring coarse cells fit in such a ball with \(h=C L/\sqrt t\). Divide by the lower cell volume \((c L/\sqrt{a t})^{3a}\prod_j n_j^{-3/2}\). This comparison concerns cells in the full anchor space, regardless of which of them are occupied.
* The induced trace-norm bound is \(C^a\). Use the orthogonal sum over the occupied groups of fine indicators, as in PU §19.4. Each retained block has operator norm bounded by the original operator norm. The scalar matrix of block norms therefore has row and column sums bounded by \(C^a\) times that norm. Duality gives the trace-norm estimate.

Projection onto the nearest list is only used to classify centers. In particular no assumption about the derivative or conditioning of that projection enters the gradient estimate (3).

### 2.2. Returning to the fine projection

Since \(\mathcal M(FK_0F)=FK_0F\), (2) and (3) imply
\[
 \begin{split}
 \|K\|_1\le C d^{-1/2}\left(
 \sqrt k\,\Delta+e^{C b^2}\sqrt{\epsilon_{\rm ext}}
       +t^{-3/8}(C L/\Delta)^{3k}\right).                         \tag{4}
 \end{split}
\]
For the last term, bound the trace norm of \(\mathcal M(FKF)\) by its entrywise absolute sum in the **fine** basis. All these pairs have D at most \(C_0 L/\sqrt t\), so PU (75) applies to \(y=xg\). Indeed the sum of squared speeds times t is at most \(C L^2\) and the translations of the residual links preserve the forest variables as required in PU §17.3. Take \(\lambda_*\) small after fixing \(C_0\). The graph including the forest and all incident faces has \(O(b^3)\) links and lies within the graph budget of PU (67) at exponent one. The cell volume factors and integration in g give at most \((C L/\Delta)^{3k}\), by even the crude product of one-link ball bounds. The middle term of (4) uses \(C^a\) only on the difference \(F(K-K_0)F\), and also covers the unmasked deletion error from (2).

Throughout take \(\Delta=\exp(-\eta\log t/b^3)\) with \(\eta\) sufficiently small. We have \(k\log\log t=o(\log t)\) on the range of (1). Thus the last term in parentheses is \(O(t^{-1/4})\). Also \(\log k=o(\log t/b^3)\), so the first term is at most \(C\exp(-c'\log t/b^3)\).

**The exceptional mass matters.** For clarity, PU (85) gives \(\epsilon_{\rm ext}\le \exp(C b^3-c_1 L^2/b^3)\). Inserting that estimate directly would keep the old restriction \(b^6\lesssim\log t\) from the \(C b^3\) term itself. The smaller mask cannot remove this term. For the original rectangles, to obtain a \(b^5\) range without the sharper operator estimate in §3 one can instead use PU §16 and the trace bound in §3.2 below, together with the crude area estimate for the covariance norm: each rectangular filling has at most \(C b^2\) faces and overlap at most \(C b\), so its linear map has squared operator norm at most \(C b^3\). The curl covariance is a projection. The Gaussian tail argument of §3.3 then gives \(\epsilon_{\rm ext}\le C\exp(-c_2\log t/b^3)+C t^{-1/2}\) when \(L^2\ge C b^4\). This suffices for (4) when \(b^5\le c\log t\). The next estimate further enlarges the range.

## 3. The exterior estimate

### 3.1. Spreading the long returns

Keep the thin rectangles. For a last edge with transverse coordinates \((j,k')\), \(1\le j,k'\le b-1\), use the entire first-coordinate column leading from \((0,j,k')\) to \((b,j,k')\), whose product in the forest frame is that edge. A return to the starting point can use the following five runs, at fixed third coordinate.
\[
 (b,j)\longrightarrow(u_+,j)\longrightarrow(u_+,v)
 \longrightarrow(u_-,v)\longrightarrow(u_-,j)\longrightarrow(0,j).
\]
Average the **inverse** return quaternions over independent uniform
\(u_+\in\{b+1,\ldots,2b\}\) and \(u_-,v\in\{-b,\ldots,-1\}\).
Every edge on each return lies in z. Normalize the average to unit length to define the new prediction. In case of a zero average use any one fixed inverse return. This is equivariant under rotation at the two endpoints. For a unit quaternion x and any average w, the normalized prediction satisfies
\[
                     |x-\operatorname{norm}(w)|\le2|x-w| .
\]
This follows by the reverse triangle inequality and also holds with the stated tie rule. Equivalently \(|x-w|\) is the chord length of the **average** of the closed products from identity, since \(|x-w|=|1-x\bar w|\). In particular one must average before using a quadratic estimate, to keep the gain from the many returns. The resulting exceptional event in (2) is a function of a graph of size \(O(b^3)\), including the surrounding shell of thickness b. It is invariant under site rotations.

### 3.2. A correlated Gaussian estimate

In the centered Gaussian of PU §16 on a connected graph including all these links, take one color of the linear loop readings. For a last edge use the average of the linear loop readings on its returns, and for the other edges use the thin loop. Write G for the covariance of this vector. Then
\[
                 {\rm Tr}\,G\le C b^4,\qquad \|G\|\le C b^2 .      \tag{5}
\]
Indeed linear circulation around any closed path is the signed sum of the fundamental circulations in the tree frame of that graph. Thus PU (80), by linearity, expresses the variance of a combination as the inverse-Laplacian quadratic form of its edge current. The fillings can all be taken in the center of the larger full comparison cube. This identifies the covariance for the actual choice of graph tree without assuming that each template is a fundamental loop.

Use the torus extension in PU (80), with zero at frequency zero. Each original rectangular loop has a bounded number of straight segments of length \(O(b)\), also for each of the long returns. Along a straight segment the absolute Green row sum is bounded by \(C\sum_{l\ge0}(1+l)^{-2}\). The Green form of each loop is at most \(Cb\) by Cauchy on its segments. Averaging cannot increase this bound by convexity. There are \(O(b^3)\) loops in the list, giving the trace estimate. This part holds for ordinary returns as well.

For the operator estimate take real coefficients of squared sum one on the list. Split the combined current into the following fixed number of families, using Cauchy in the Green form to add them at the end. On an \(O(b)\)-side three-dimensional cube at a single time the absolute Green row sum is \(O(b)\) by the four-dimensional decay \((1+\mathrm{dist})^{-2}\). On a two-dimensional plane it is \(O(\log(2b))\). For these estimates one can treat the boundedly many reflected copies separately.

* The transverse edges of the thin rectangles have squared coefficient norm at most one on the three-dimensional cube. Their opposite edges on the bottom plane have squared norm at most \(C b\) by Cauchy in the first coordinate.
* The other two sides of the thin rectangles, taken together, have current a transverse first difference of a prefix sum, separately for each transverse direction. More explicitly, for a transverse edge based at y in the transverse plane let \(h(i,y)\) be the sum of its coefficients at heights strictly above i. The contributions on the two first-coordinate columns have opposite signs and give \(h(i,y)-h(i,y-e_j)\) up to a common sign for direction j, extending h by zero. Its squared norm before differencing is at most \(C b^2\) by the one-dimensional prefix estimate. The Green cost of the difference is at most this squared norm by the Fourier bound
\[
        |e^{\mathrm i p_j}-1|^2/\sum_l|e^{\mathrm i p_l}-1|^2\le1 .
\]
The same estimate holds on each reflected copy, allowing a shift and sign.
* For the long rectangles write \(a_{j,k'}\) for the coefficients of the last edges. The first-coordinate paths at the original transverse positions include the column through the cube and its continuations. At each height the averaged coefficient has magnitude at most \(|a_{j,k'}|\). Squared norm over all heights is at most \(C b\).
* The long side paths at the exterior positions v have coefficient at most \(b^{-1}|\sum_j a_{j,k'}|\) in absolute value. The height indicator is independent of j and v. Summing squares over \(O(b)\) heights and b choices of v costs at most \(C b\) by Cauchy in j.
* At a fixed height \(u_+\) the transverse paths have coefficients equal to \(1/b\) times the average over v of interval sums of \(a_{j,k'}\) in j. Before the \(1/b\) factor each interval map has squared norm at most \(C b^2\) by Cauchy, also after averaging. Summing over the b heights gives at most \(C b\) in squared norm. The same proof holds at \(u_-\).

All three long-path families are now supported in three spatial dimensions. Their Green costs are at most \(C b^2\) by the row bound, giving (5). Without spreading, the shared side returns and the top and bottom interval sums of the long rectangles can instead have squared norm \(C b^2\) on two-dimensional sets. The corresponding argument gives \(C b^2\log(2b)\).

### 3.3. From the reference to the actual marginal

Let X be the full three-color linear loop vector in the centered Gaussian, with the averages in §3.2. Diagonalizing its covariance, (5) and the real Gaussian square moment give
\[
       \log E\exp(\delta |X|^2/b^2)\le C\delta b^2
\]
for a small fixed \(\delta>0\). Indeed at this parameter each variance eigenvalue contributes at most a fixed multiple of itself times \(\delta/b^2\) to the log moment. Consequently
\[
                  \Pr\{|X|>L/4\}\le C e^{-c_3 L^2/b^2}
                            \quad\text{if}\quad L^2\ge C b^4.      \tag{6}
\]

To use this under PU §16, keep its fundamental log variables on the comparison ball in that section. The connected spatial graph can be the whole enlarged rectangular grid, still of size \(O(b^3)\), centered inside the full comparison cube. Its size is within the allowed power for the entropy estimate with exponent one. In the reference tree frame every link is identity or the exponential of a scaled fundamental vector. All scaled vectors on this ball are bounded by a fixed polynomial in \(b,\log t\). Thus for each template loop the scaled quaternion displacement from one differs from its signed linear circulation embedded in the imaginary quaternions by at most
\[
                  C(1+b+\log t)^C/\sqrt t .
\]
This follows by expanding the product of \(O(b)\) links, using their total angle \(o(1)\). The same error holds for each average before the normalization inequality in §3.1. The Euclidean error across the \(O(b^3)\) outputs is \(o(1)\). The displacement norms and the norms of the averaged displacements are unchanged by the final site rotations, since each average has a common basepoint. Hence on the retained ball the exceptional event implies \(|X|>L/4\) for large t. The ball restriction and the cubic density correction of PU (65)–(67) cost only a bounded factor in (6), and the Haar mixture has mass \(e^{-t}\). Finally (60) for the full graph and the total variation bound from relative entropy yield
\[
                \epsilon_{\rm ext}
                    \le C\exp(-c_3 L^2/b^2)+C t^{-1/2}.           \tag{7}
\]
Only the **thermal** spatial law was compared to the reference. Passage to an arbitrary superposition in (1) is by (2), with its explicit d dependence.

Now choose the side constant of (1) sufficiently small that both \(L^2\ge C b^4\) and \(C b^2\le c_3 L^2/(4b^2)\) hold with the constants of (4) and (7). The exceptional term in (4) is then at most \(C\exp(-c_4\log t/b^2)\), since \(b^2=o(\log t)\) also absorbs the contribution from \(t^{-1/2}\). Section 2.2 bounds the other two terms. This proves (1). The same argument allows the factor \(d^{-1/2}\) to be replaced for an individual superposition by the quantity \(D_\psi\) of PU §20.3.

The increase in side from PU (83) concerns lattice units. Since \(m\) grows exponentially in t, these patches still have vanishing size as a fraction of the box. In particular (1) is compatible with a family of states carrying large total thermal mass that cannot be distinguished on those patches.
