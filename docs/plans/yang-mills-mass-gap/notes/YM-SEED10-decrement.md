# YM-SEED10. A growing first decrement for the ordinary Wilson posterior

## Result

For the empty mask, the fraction of the initial SEED9 squared force that survives to lattice width \(h\) tends to zero as \(h,\beta,s\to\infty\). The bound is uniform over the permitted skins. More precisely let \(W(h)\) be the force norm squared in (4) below. There are absolute constants such that for large integer \(R\),
\[
 \begin{gathered}
  s\ge R^3,\qquad \beta\ge R^{80},\qquad 4R\le h\le j-i,\\
  I(X;H_h)\ \le\ C s^3/R,\qquad
  W(h)\le 2I(X;H_h),\qquad W(2)\ge c s^3 .                         \tag{1}
 \end{gathered}
\]
Here \(H_h=\partial_{i+h}\), so the subscript measures distance from X. This gives a positive answer to the first directional test of SEED9 (5) on a growing annulus. Its fractional decrement from 2 to h is at least \(1-C/R\). No fitted score, artificial boundary law or uniform mixing assumption enters this estimate.

The growing near-flat probes of SEED8b give a complementary bound. For sufficiently large integer r, a fixed sufficiently large \(C_0\), and a fixed sufficiently small \(c_0>0\),
\[
 2\le d\le r,\qquad s\ge C_0 r^3,\qquad r^5/\sqrt\beta\le c_0
 \quad\Longrightarrow\quad
 W(d)\ge c(s/r)^3-2\eta .                                           \tag{2}
\]
Thus the integrated force can still have large squared norm over growing microscopic widths. When both sets of hypotheses hold, with \(d<h\) and r fixed large enough or growing, the fraction surviving from d to h is at most
\[
                         C r^3/R.                                    \tag{3}
\]
For example one can start at \(d=r=\lfloor R^{1/4}\rfloor\). This test concerns the integrated ordinary force. The terminal binary cost still requires an absolute bound of order \(10^{-5}\) on the first mask. Even a vanishing fraction of the surface cost in (1) can exceed that budget.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for dependencies. Three parallel same-family analyses contributed patch and boundary arguments, the determinant comparison and checks on the probe conditioning. They are part of the derivation. Paper only, no measurements or proof assistant run.

## Evidence and dependencies

Use SEED9 at cb91f99db, SEED6 at 20dbe2794, SEED4 at 87a1416d0 with clarification 51ce10b78, and SEED8b at 7ae33e762. The bulk action input is **only** the first, pointwise estimate of R161b (1), reviewed in R161r. Its interval estimate on specific heat would not suffice here. The pinned prism calculation below adapts the tree and logarithmic coordinates of R161b to a conditional distribution, keeping the pin-dependent Gaussian mean.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show cb91f99db:"$N/YM-SEED9-two-ended.md" | sed -n '67,107p'
git show cb91f99db:"$N/YM-R161b-joint-heat.md" | head -25
git show cb91f99db:"$N/YM-SEED6-signed.md" | grep -n '^###'
git show cb91f99db:"$N/YM-SEED8b-growing.md" | grep -n '^###'
~~~

### 1. The true force and its endpoints

Use the ordinary periodic pure SU(2) Wilson law on \(4s,8s,8s,8s\), with density proportional to \(\exp(-\beta S)\) against product probability Haar on positive links. In unit quaternions \(S=\sum_f P_f,\ P_f=1-\operatorname{Re}U_f\), once per face. Write \(\theta_f\) for the angle in \([0,\pi]\). The skin \(\partial_k\) reads every positive link anchored on the one-anchor boundary of \([-k,s-1+k]^4\). Take \(0\le i\le\lfloor s/4\rfloor,\ \lceil 3s/4\rceil\le j\le s\), \(X=\partial_i\) and \(2\le l\le j-i\). The X observation \(Z_u\) uses independent round \(\Delta/2\) heat on these links. Put
\[
 \begin{split}
 \eta&=10^{-6},\quad n_*=108s^3,\quad u_0=\eta/(18\beta n_*),\\
 U&=\max\{(26/3)\log2,\ (126\log2+\log(n_*/(\eta\beta^2)))/12\},\\
 A&=\nabla_X(-\beta S),\qquad
 F_l=E[A\mid Z_u,H_l]-E[A\mid Z_u],\\
 W(l)&=\int_{u_0}^U E\|F_l\|^2\,du
      =2[I(Z_{u_0};H_l)-I(Z_U;H_l)] .                             \tag{4}
 \end{split}
\]
The gradient uses three unit left multiplications per link. Mutual information uses natural logs. The equality follows from heat dissipation as in SEED9 §2. The force is supported strictly inside \(H_l\), so for \(l<l'\) the squared distance from \(F_l\) to \(F_{l'}\) in the same integrated law is \(W(l)-W(l')\).

For \(\beta\ge1\),
\[
             2I(X;H_l)-2\eta\le W(l)\le 2I(X;H_l).                 \tag{5}
\]
Indeed the cost below \(u_0\) is at most \(u_0 E\|A\|^2\le\eta\) by orthogonal projection and SEED4 §2. Above U, each conditional observation is a mixture of the heat-smoothed orbit laws \(P_X\) of SEED4 §4, since \(H_l\) and X have disjoint vertex sets. Comparison with the flat orbit density gives
\[
 I(Z_U;H_l)\le E_X D_{\rm KL}(P_X\Vert P_*)
 \le 2^{45}|X|(1024 e^{-3U/2})^8/\beta^2\le\eta/2 .
\]
Here the first step uses the KL chain rule and convexity, and the next uses SEED4 §5 before its triangular-discrimination comparison. The upper half of (5) follows by data processing.

For clarity, the starting bound \(I(X;H_l)\le21r_X\) of SEED6 (12) uses \(\beta\ge1\), where \(r_X\) is the cycle rank. At \(0\le\beta\le1\) the X tree is still Haar given \(H_l\), and every conditional chord density is bounded by \(e^{12\beta}\) by the six incident faces and mixing. Thus \(I\le12\beta r_X\) by comparison to Haar. Sections 2–6 below use growing \(\beta\).

### 2. The entropy budget on the surface

Write \(\mathfrak h\) for differential entropy against probability Haar, with conditioning averaged unless specified. It is nonpositive. Put
\[
                   L_\beta=\tfrac32\log\beta+\log(2\pi^2).
\]
At any fixed regulator all marginals used in the entropy chain have finite entropy. For one raw link given any other raw readings, the entropy is at least \(-L_\beta-C\), by the one-link cap \(16e^{1/2}(6\beta)^{3/2}\) of SEED6 §6. For a single unconditioned elementary plaquette, conjugated in any of the fresh frames below, the entropy is at most \(-L_\beta+C\), by comparison with density proportional to \(e^{-\beta P_f}\) and SEED4 (6). We will use
\[
         E e^{\beta P_f/2}\le512,\qquad
         \|\sqrt\beta\,\theta_f\|_{L^p}\le C_p                     \tag{6}
\]
in the original ensemble. Neither assertion in (6) will be imposed conditionally.

Translate the skin to a cube with \(m=s+2i\) vertices per side. The surface graph has \(8m^3+O(m^2)\) vertices and \(24m^3+O(m^2)\) internal edges. The outward positive links add leaves. Inward links reach new vertices with just one incoming link except where two or more coordinates are 1, an \(O(m^2)\) exception. Hence \(r_X=16m^3+O(m^2)\).

Tile the interiors of the eight facets by disjoint tangential cubes with R vertices per side. Use a six-vertex gap between cubes and at least six vertices of margin from each rim, leaving less than one further period at the end of each coordinate. Write P for a patch of all internal tangential links of one such cube. Its cycle rank is
\[
 p=3R^2(R-1)-R^3+1=a+b,\qquad a=2R(R-1)^2,\qquad b=(R-1)^2.
\]
The a vertical squares use one designated tangential direction and one of the other two. There are b further squares in the bottom plane perpendicular to that direction. Choose vertical along the last extrusion of the bottom three-cube in SEED6 §6, the fourth coordinate on the six side facets, and direction 1 on the top. For N patches,
\[
     N\le Cs^3/R^3,\qquad 0\le r_X-Np\le r_X-Na
                       \le C(s^3/R+R s^2)\le C s^3/R .             \tag{7}
\]

For the **unconditional upper entropy**, use the fresh squares of SEED6 §6. Its order builds the bottom cube by layers, ascends on the sides, then completes the top from direction 1, with additional squares at the far rim and the multiply attached inward vertices. Every selected vertical square occurs in that order. In each P choose a tree in the bottom plane by coordinate paths from the lower corner, and all vertical lines up from that plane. Use a small change in the order to include the b bottom squares as well.

At the layer where P begins, all normal attachments from the preceding layer are in place. Here normal means normal to the growing layer within the facet. Add the bottom-plane tree edges using their squares to the preceding layer as usual. For each remaining internal bottom-plane edge, **replace** its square to the preceding layer by a bottom-plane square. Indeed take the plane tree along the first row and up every column, then complete rows successively from their predecessors. Each new horizontal edge closes one fresh square. All such edges in the original order were tangential additions with a preceding layer, by the rim margins. This works on the side facets too since the growing layers there are complete copies of the spatial boundary, and the patch modifications have disjoint edges. The top completion uses only interior transverse points where the same rule applies. Nothing changes in the total chord count or in the later availability of edges.

Let \(V_P\) be the p square products (vertical and bottom) transported to this root along the tree, using the lower starting corner of each square. The conjugating paths of bottom squares use only the tree already read. At each subsequent height the vertical paths are also in place before filling the next horizontal edges. Thus the list of \(r_X\) fresh products is independent Haar **under reference product Haar**. Each product conditionally translates, inverts if needed, and conjugates a fresh Haar link. Relative entropy decreases under the map to the products. Subadditivity and (6) give
\[
 \mathfrak h(X)\le \sum_P\mathfrak h(V_P)
                               +(r_X-Np)(-L_\beta+C).              \tag{8}
\]

For the **conditional lower entropy**, use a different order. Center a prism B on each P, with tangential vertex intervals \([-1,R]^3\), patch vertices \([0,R-1]^3\) at normal coordinate 0, and normal interval \([-R,R]\). Free links are those incident to a strictly interior vertex. All plaquettes incident to the free links are internal to B. Write E for all remaining links on the torus, in particular the boundary links. The strictly interior vertices of B on the surface are exactly the vertices of P. This uses the tangential margins, including when the prism extends inward toward a perpendicular facet. The links \(H_h\) are among E.

First expose a spanning tree of the surface after deleting all patch vertex sets, plus **one** pendant edge per patch from an adjacent tangential boundary vertex of B to the root of P. The remaining surface is connected since each excursion through a deleted patch can be replaced along the boundary of its one-site enlargement. These tree readings are jointly Haar given \(H_h\) by vertex gauge invariance. Expose the P in sequence. Conditioning further on E and the pendant edge \(\alpha_P\) for the current prism includes all prior readings. Finally extend the exposed connected graph to all X vertices by tree edges, which are Haar by rotations at the new vertices, and then expose the \(r_X-Np\) remaining chords. The entropy chain gives
\[
 \mathfrak h(X\mid H_h)\ge
       \sum_P \mathfrak h(P\mid E,\alpha_P)
                              +(r_X-Np)(-L_\beta-C).               \tag{9}
\]
Here and below E in a patch sum depends on P. No free relative rotation of two patches already read is required.

### 3. A pinned prism calculation

On B take the scalar linear curl D from the free edges (extended by zero) to all internal positive faces. Denote the orthogonal projection onto its range by \(\Pi_B\). On a patch face list J write \(C_J\) for the principal submatrix there tensored with the identity on three colors. Let \(\mathcal P\) list the p faces of \(V_P\), and let \(\mathcal A\) add all other horizontal faces in P. Write \(A_J\) for the uncentered second moment matrix of the corresponding **scaled shortest logs** in the common patch frame, that is \(\sqrt\beta\log\) of each transported product in the original Wilson law. We claim
\[
 \begin{split}
 \mathfrak h(P\mid E,\alpha_P)&\ge
   -p L_\beta+\tfrac{3p}2\log(2\pi e)+\tfrac12\log\det C_{\mathcal P}-C,\\
 A_{\mathcal A}&\succeq C_{\mathcal A}-C R^{-6} I .                 \tag{10}
 \end{split}
\]
The second statement allows dependent faces. Constants in this section are uniform in the ambient volume.

Gauge the fixed boundary edges along a tree with paths of length \(O(R)\), for example a breadth-first tree on the boundary graph. This is a change of coordinates using the exterior data. Include the pendant and the P tree in a forest rooted at boundary vertices, with each strictly interior vertex assigned one parent. Complete it using shortest paths to the existing forest or boundary, so paths still have length \(O(R)\). At given pendant value the root frame of P can be set deterministically to remove that edge. The other forest values are independent Haar, with the same remaining density after setting them to one. Indeed one can first fix every forest value. The vertex transformations from the boundary inward translate the nonforest link variables separately on both ends and preserve the action with the transformed boundary. Integration of those variables is independent of the forest values. Consequently the entropy of the P tree given the pins is zero. For a lower bound on the remaining P entropy we may condition on all forest values. The change of coordinates on those P chords preserves Haar.

Use one orientation for every underlying edge. Write z for scaled shortest logs of the free nonforest edges, and w for scaled boundary logs in the boundary gauge. The gauge-fixed forest is zero in these coordinates. Call the pins good when \(\max |w_e|\le R^3\). Each boundary residual closes a path of length \(O(R)\). Sorting its steps by coordinate and canceling opposite steps in the lifted box costs \(O(R^2)\) elementary faces. The swaps stay in the box since each coordinate follows its original subsequence. By (6) and the triangle inequality each scaled angle has every fixed moment norm bounded by \(C_p R^2\). The union bound over \(O(R^3)\) edges gives bad probability \(O(R^{-10})\), using for example moment 14. This event is measured by E alone.

In scaled Euclidean coordinates the pinned quadratic action is
\[
 q(z)=\tfrac12\|D_T z+d_\partial w\|^2 ,
\]
where \(D_T\) uses the nonforest columns of D, \(d_\partial\) the boundary columns, with the three-color convention. The density proportional to \(e^{-q}\) defines a Gaussian G. The following coercivity bounds justify this and the comparison to the true conditional law. Write \(S_B\) for the sum of internal prices, including any constant boundary faces. Closing a nonforest link by two forest paths and a boundary path gives length \(O(R)\). In this gauge all forest factors are one. Sorting as above, and using the scaled angles of the boundary path, gives on good pins
\[
 \max|z_e|\le C\left(R^2\sqrt{\beta S_B}+R^4\right),\qquad
 \max|z_e|\le C\left(R^2\sqrt{q(z)}+R^4\right).                    \tag{11}
\]
The second statement uses the additive path identity, also valid for unrestricted real z. With zero boundary the additive bound drops the \(R^4\) term. Hence \(D_T^*D_T\succeq c R^{-8} I\). The forest columns add no curl range, since subtracting a vertex gradient vanishing on the boundary removes arbitrary values on the forest. In particular the covariance of the linear face array in G is precisely \(\Pi_B\) per color, independent of the fixed shift.

We detail the entropy error because a small exceptional probability times an unbounded \(\log\beta\) would be insufficient. In Euclidean volume remove the common factor \(\exp(-L_\beta)\) per nonforest edge from the Haar measure. The remaining unnormalized density is \(e^{-\beta S_B}J\) on the chart, zero elsewhere, where
\[
       J=\prod_e j_e,\qquad j_e=\operatorname{sinc}^2(|z_e|/\sqrt\beta),
       \qquad \operatorname{sinc}(x)=\sin(x)/x .
\]
On \(\max|z_e|\le R^8\), Taylor expansion of each four-link product at the identity gives
\[
   |\beta S_B-q|\le CR^{28}/\sqrt\beta,\qquad
   |\log J|\le CR^{20}/\beta .                                     \tag{12}
\]
There are \(O(R^4)\) faces, and the price has quadratic term one half the squared linear curl and cubic remainder. Both errors together are \(O(R^{-12})\).

On the complementary region, (11) implies that each exponential is bounded, on its respective domain, by
\[
             \exp(-cR^{12})\exp(-c\|z\|^2/R^8).
\]
The two integrals for normalization are at least \(\exp(-C R^{10})\) by restricting all scaled coordinates to a small fixed cube. Integrating the tail envelope even with fixed polynomial factors in \(R,\|z\|\) costs at most \(\exp(O(R^4\log R))\) in addition to the first exponential. In particular q is an allowed factor. Thus the normalized Euclidean law M of z has density ratio to G satisfying \(|dM/dG-1|\le CR^{-12}\) on the central region. Its KL to G is \(O(R^{-12})\), since on the tail the upper log ratio is at most q plus the log normalizer ratio. Also \(E_M[-\log J]\le CR^{-12}\) by (12) and \(0\le-J\log j_e\le1/e\) in the tail integral. The tail estimates do not grow with \(\log\beta\).

Let T denote just the p free P chords. For Euclidean differential entropy,
\[
 h(M_T)=h(G_T)+\tfrac12(E_M\chi_T^2-3p)-D_{\rm KL}(M_T\Vert G_T),
\]
where \(\chi_T^2\) is squared Mahalanobis distance using the **actual shifted** Gaussian marginal. It is at most \(2q(z)\) by minimization over the other coordinates. Its expectation differs from \(3p\) by at most \(O(pR^{-12})\) plus a negligible tail, and the KL is bounded by data processing. Converting to Haar adds \(-pL_\beta+E_M\sum_{e\in T}\log j_e\). In the linear model the p chords give the p square curls by a triangular map with absolute determinant one per color, completing the bottom rows and then the successive heights. Thus \(h(G_T)=(3p/2)\log(2\pi e)+(\log\det C_{\mathcal P})/2\), and this covariance is positive definite. On bad pins the same \(-pL_\beta\) is still present in the lower bound from the one-link cap, with remainder at least \(-Cp\). Since \(C_{\mathcal P}\preceq I\), averaging loses at most \(Cp\,\Pr(\text{bad})\) beyond the good-pin error. This proves the first line of (10).

For the second line, still on good pins and at fixed forest values, the scaled logs on \(\mathcal A\) differ from the linear curls on the central region by at most \(C R^{16}/\sqrt\beta\) per face. The tree paths there have product one in the chosen gauge. Undoing the gauge applies one common color rotation at the root, under which the linear covariance is invariant. For each unit linear combination the squared error is at most \(C R^{35}/\beta\). Lower-bound its nonlinear second moment on the central region using
\((x+y)^2\ge(1-R^{-8})x^2-R^8 y^2\).
The central density ratio and Gaussian tail bound recover the linear second moment up to a relative \(O(R^{-8})\) and an additive \(O(R^{-8})\). The shifted linear second moment dominates its covariance. Discarding the nonnegative bad-pin contribution proves (10). This argument also applies to a single face in the center of any such prism, in any orientation.

### 4. Boundary deficit and the unconditioned diagonal

For a face f in P let l be one plus the minimum distance of its vertices to the patch rim. Then
\[
  0\le\tfrac12-(\Pi_B)_{ff}\le C l^{-7/2},\qquad
     E\beta\theta_f^2\le\tfrac32+C R^{-3}.                         \tag{13}
\]
To prove the projection bound, extend free edges by zero to the infinite lattice. All their incident faces are present. The infinite curl projection \(\Pi\) has diagonal \(1/2\) by its symbol in SEED8b §4, or by rank three among six equally averaged components. Use the lazy walk \(P_0=1-\Delta_4/32\) of SEED8b §2, with positive scalar lattice Laplacian on components, and \(S_m=32^{-1}\sum_{k<m}P_0^k\). For \(m=\lfloor l^{7/4}\rfloor\), \(v=d_1^*S_m\delta_f\) gives
\[
 d_1v=\Pi(1-P_0^m)\delta_f,\qquad
 \|\Pi P_0^m\delta_f\|_2^2\le C m^{-2}.
\]
The last estimate follows by integrating the symbol bound \(\exp(-c m |k|^2)\) over four frequencies. For l large, truncate v to edges within max distance \(l/3\) of f. They are free. The discarded one-norm is at most \(C m\exp(-c l^2/m)\) by the bounded-step walk tail on each coordinate, since a first difference uses two translates. Curl is bounded on square-summable cochains. The **squared** error in approximating \(\Pi\delta_f\) by this free curl bounds \((\Pi-\Pi_B)_{ff}\), proving the first inequality after enlarging C for small l.

To get the second, place a representative of each of the six orientations at depth comparable to R by choosing an auxiliary prism and patch axes for that orientation. Use (10) and the first half of (13), then translation invariance. This gives \(E\beta\theta_f^2\ge 3/2-C R^{-7/2}\) for each orientation. R161b (1) at \(T=t=\beta,\ b_{\rm torus}=4s\) gives \(\beta E S/|\Lambda|\le9/2+C/R^3\) under (1). Since \(\theta_f^2=2P_f+O(P_f^2)\), (6) gives an upper bound \(9+C/R^3\) on the sum of the six second moments. Subtract the other five lower bounds. This avoids assuming time-space interchange symmetry on unequal periods.

By global conjugation invariance, each individual transported log has isotropic second moment. Define
\[
     S_+=A_{\mathcal A}-C_{\mathcal A}+C_1 R^{-6} I\succeq0,\qquad
     (S_+)_{ff}\le C(l^{-7/2}+R^{-3}) .                             \tag{14}
\]
Here \(C_1\) is large enough in (10) and the diagonal is per color. A trace comparison alone would not give the positive matrix in (14).

### 5. The determinant on the vertical squares

We will show
\[
              \log\det A_{\mathcal P}
                   -\log\det C_{\mathcal P}\le C R^2 .             \tag{15}
\]
First restrict to the vertical squares, indexed by V. Since \(\|D\|^2\le16\) by the infinite curl symbol, \(\Pi_B\succeq DD^*/16\). Retaining only the horizontal edge columns of D on the patch gives
\[
                    C_V\succeq T/16 ,
\]
where T is a direct sum of tridiagonal matrices \(T_0=\operatorname{tridiag}(-1,2,-1)\) of size \(R-1\). Each string of vertical squares over one horizontal edge gives the differences of its R horizontal copies, all free, independently for each color. Put \(S_V=(S_+)_{VV}\). Then
\[
 \begin{split}
 \log\det A_V-\log\det C_V
 &\le \log\det(I+S_V^{1/2} C_V^{-1} S_V^{1/2})\\
 &\le \log\det(I+16T^{-1/2} S_V T^{-1/2})\\
 &\le \sum_j\log\det(I+16T_0^{-1/2} S_j T_0^{-1/2}) .              \tag{16}
 \end{split}
\]
The middle step uses monotonicity and \(\det(I+AB)=\det(I+BA)\). In the last step take diagonal blocks by column and color, writing \(S_j\) for each corresponding principal submatrix.

Let t be one plus the distance to the horizontal rim for the base edge and \(k=\min(u,R-u)\) for the square between heights \(u-1,u\). By (14) the diagonal is at most \(C(t^{-7/2}+k^{-7/2}+R^{-3})\). Split each column at \(k<t\) versus \(k\ge t\). The positive matrix \(S_j\) is bounded above by twice the sum of its two principal restrictions extended by zero, by the squared triangle inequality. The cost \(\log\det(I+X+Y)\) for positive matrices is at most the sum of the two separate costs, by factoring out \(I+X\) and using \(Y^{1/2}(I+X)^{-1}Y^{1/2}\preceq Y\).

* For \(k<t\) use the trace bound on the log determinant. The diagonal of \(T_0^{-1}\) is \(u(R-u)/R\le k\), as follows by solving the one-dimensional difference equation. Bounding the off-diagonals of both positive matrices by geometric means of their diagonals, this part costs at most
\[
         C\left(\sum_{1\le k<t}\sqrt k\,(k^{-7/4}+R^{-3/2})\right)^2
            \le C .
\]
Both ends are counted, at most twice at each depth.
* For \(k\ge t\) the restricted matrix has trace at most \(C R\zeta,\ \zeta=t^{-7/2}+R^{-3}\). In the eigenbasis of \(T_0\), let \(x_i\) be the diagonals of 32 times this restriction. For eigenvalues \(\lambda_i=4\sin^2(\pi i/(2R))\) and \(\tau>0\),
\[
 \log(1+x_i/\lambda_i)
       \le x_i/\tau+[\log(\tau/\lambda_i)]_+ .
\]
The number of eigenvalues below z is at most \(C R\sqrt z\), so the sum of the log terms on the right is at most \(C R\sqrt\tau\) by integration against \(dz/z\) from 0 to \(\tau\). Hadamard's determinant bound with \(\tau=\zeta^{2/3}\) now costs at most \(C R\zeta^{1/3}\le C(Rt^{-7/6}+1)\).

There are at most \(C R\) columns at each t, including colors. Summing (16) costs \(O(R^2)\).

### 6. Recovering the base squares

For the other b squares a direct bound by the worst small eigenvalue would lose a logarithm. Use the same invertible linear change on the two moment matrices in (15). Label the two horizontal directions 1 and 2 and the vertical direction 3, with signs for positive oriented faces in this local order. Leave V unchanged. For each bottom 12-face replace its coordinate by
\[
 \sqrt R\,B_{12}(0)+
    \frac1{\sqrt R}\sum_{u=0}^{R-2}(R-1-u)
               (\nabla_2 B_{13}(u)-\nabla_1 B_{23}(u)).             \tag{17}
\]
Here B in this display denotes the face entries and \(\nabla\) forward differences. This change has the same determinant in both comparisons. On a linear curl the discrete Bianchi identity makes (17) exactly \(R^{-1/2}\sum_{u=0}^{R-1}B_{12}(u)\).

For \(C_{\mathcal P}\), the Schur complement of V in the transformed matrix is bounded below by \(D_2D_2^*/16\) per color, where \(D_2\) is the two-dimensional curl on the full base grid. In the variational formula for this Schur complement, add an arbitrary vertical combination to a given combination of (17). Use \(\Pi_B\succeq DD^*/16\) and restrict the free input to horizontal edges constant up each column with factor \(1/\sqrt R\), zero elsewhere. This is an isometry of the base edge space. All vertical differences vanish and (17) gives exactly the base curl. The lower bound survives minimization. The base curl has full row rank by the bottom-tree construction and integer entries, so its Gram determinant is at least one. The Schur log determinant is at least \(-3b\log16\).

For \(A_{\mathcal P}\), first use (14) for the actual sum of horizontal faces with factor \(1/\sqrt R\) in one column and color. The projection contributes at most one. The correction, by positive matrix Cauchy–Schwarz, is at most
\[
 \frac{C}{R}
 \left[\sum_{u=0}^{R-1}\left(t^{-7/4}
                +(1+\min(u,R-1-u))^{-7/4}+R^{-3/2}\right)\right]^2
 \le C(1+R t^{-7/2}),
\]
where t is the horizontal depth of the square. We must still compare (17) with that sum in the nonlinear field. Gauge along the P tree. Every remaining P link in this frame is a loop of length \(O(R)\), hence differs from one in fourth norm by at most \(C R^2/\sqrt\beta\) by (6) and path sorting. For each plaquette its shortest log differs from the additive curl of the imaginary link parts by at most C times the sum of squared link deviations. This is Taylor's bound near the identity and follows from boundedness away from that neighborhood. Thus each scaled face error is \(O(R^4/\sqrt\beta)\) in second norm. The sum of the absolute coefficients of (17) and of the comparison average is \(O(R^{3/2})\). Their difference in second norm is \(O(R^{11/2}/\sqrt\beta)\), negligible here, since the linear curls agree exactly. The true second moment of (17) is at most \(C(1+R t^{-7/2})\).

The Schur complement for A is bounded above by its transformed base block. Hadamard thus bounds its log determinant above by \(O(R^2)\). Indeed the \(O(R^{3/2})\) entries at \(t\le\sqrt R\) cost \(O(\log R)\) each and all other entries cost at most a constant. Together with (16) this proves (15).

Finally in scaled shortest logs, Gaussian maximum entropy with the uncentered second moment as comparison, and \(j_e\le1\), give
\[
 \mathfrak h(V_P)\le -pL_\beta+\tfrac{3p}2\log(2\pi e)
                                  +\tfrac12\log\det A_{\mathcal P}.
\]
All selected raw products have densities by their Haar construction, so these nonredundant matrices are nonsingular. Subtract (9) from (8), using (10), (15) and (7). The common \(L_\beta\) terms cancel even for the uncovered chords. This gives
\[
         I(X;H_h)\le C(N R^2+r_X-Np)\le C s^3/R ,                  \tag{18}
\]
as claimed. The argument used only one conditional prism at a time. Overlap of the different prisms does not entail multiplying conditional probabilities.

### 7. Testing the decrement against growing local probes

We prove (2) in the clean field and then use (5). The large lift used to control an unconditional characteristic function in SEED8b need not be kept empty of all earlier probe readings.

Use the positive time facet of X at local time zero. For \(t=0,d\) take the SEED8b §§1–4 test
\[
 h_t(t,x)=r^{-1}(r^2 A_{\rm sp})^3\psi(x/r),\qquad
 L_t=\int_{S^2}\cos(n\cdot F(h_t))\,d\sigma(n).
\]
Here \(A_{\rm sp}\) is the positive spatial lattice Laplacian, \(\psi\) is a fixed smooth nonnegative nonzero bump inside the unit cube, and \(h_t\) weights 12-faces only, zero off time t. The curvature field F in this section is \(\sqrt\beta\) times the imaginary part of the plaquette in the coordinate frame going first in time and then in spatial order. The common time transporter drops out of the spherical average. Thus \(L_0\) is a function of X and \(L_d\) of \(H_d\), with spatial support of radius \(O(r)\) in each. Let
\[
 b=(h_0,\Pi h_0),\qquad m=e^{-b/2},\qquad
             e_r=r^{-1/2}+r^5/\sqrt\beta .
\]
SEED8b (5), (8) and §4 give \(0<c\le b\le C\), \(|E L_0-m|\le C e_r\), and \(\operatorname{Cov}(L_0,L_d)\ge\gamma-C e_r\) for a fixed \(\gamma>0\) and \(d\le r,\ s\ge C_0r^3\).

We need a conditional mean estimate for the chain rule. Fix a large constant K. For any sigma field \(\mathcal G\) of readings outside max radius \(3Kr\) from the first center,
\[
 E|E[L_0\mid\mathcal G]-m|
       \le C/K+C_K r^5/\sqrt\beta+C e_r .                          \tag{19}
\]
This controls the mean over pins. Here is a compactly supported variation proving it.

Include any fixed unit color n in \(g=h_0 n\). On the infinite lattice put \(v_\infty=d_1^*\Delta_4^{-1}g\) by Fourier multiplication. Then \(d_1v_\infty=\Pi g\) and \(\|v_\infty\|_2\le Cr\). Indeed its squared norm is at most the integral of \(|\widehat h_0(k)|^2/(\kappa(k)+2-2\cos k_0)\) in normalized frequencies, with \(\kappa(k)=\sum_{j=1}^3(2-2\cos k_j)\). Integrating time frequency gives at most \(C/|k|\) for the inverse factor, and \(|\widehat h_0(k)|\le C_N r^2(1+r|k|)^{-N}\) by SEED8b §4. Multiply \(v_\infty\) on edge bases by a cutoff equal to one within radius \(Kr\), zero beyond \(2Kr\), between zero and one with differences at most \(C/(Kr)\). For the result v,
\[
 (d_1v,g)=b,\qquad b\le a:=\|d_1v\|_2^2\le b+C/K,\qquad
       \|v\|_1\le C_K r^3,\quad \|d_1v\|_1\le C_K r^2 .             \tag{20}
\]
The lower inequality is Cauchy–Schwarz against \(\Pi g\). The upper follows by commuting the cutoff through the derivative, at second-norm cost \(C/K\). The last two estimates use the support volume. Take \(C_0\) large enough for the support and paths to lift as well as for SEED8b.

Write \(B_0=F(g)\) and \(B_1=F(d_1v)\) with color contraction. Use the divergence-free link variation \(D_v\) of SEED8b §3, in the same coordinate frames. Each summand multiplies on the left in the color transported back to the link tail. If the tail path uses the inverse edge last, this becomes right multiplication with a coefficient independent of that link. In this region (6) and the \(O_K(r)\) coordinate path swaps give fourth-norm link deviations \(O_K(r/\sqrt\beta)\) in frame. Consequently
\[
 \begin{split}
 E|\sqrt\beta D_v S-B_1|&\le C_K r^4/\sqrt\beta,\\
 E|\beta^{-1/2}D_v B_0-b|+E|\beta^{-1/2}D_v B_1-a|
                              &\le C_K r^5/\sqrt\beta .             \tag{21}
 \end{split}
\]
For the first line the scalar face price is frame invariant. Direct insertions cost \(C_K r/\sqrt\beta\) times a bounded second-norm scaled plaquette deviation, summed with \(\|v\|_1\). In the second line the direct error costs \(C_K r\|v\|_1/\sqrt\beta\) times the sup norm of the test, bounded for both tests by (20) or smooth differences. A path derivative gives a commutator with the plaquette deviation. Its total expected cost after scaling is at most \(C\|v\|_1(\|g\|_1+\|d_1v\|_1)/\sqrt\beta\), since each path uses an edge at most once. This proves (21) using \(\|g\|_1\le Cr^2\).

Take any \(\mathcal G\)-measurable \(0\le\Theta\le1\), and put \(\phi(t)=E[\Theta e^{i(B_0+tB_1)}]\). In link integration by parts the multiplier is constant on every varied link, also for measurable exterior readings by Fubini. For \(-b/a\le t\le0\) equations (21) give
\[
       \phi'(t)=-(b+ta)\phi(t)+O_K(r^5/\sqrt\beta).
\]
This interval lies in \([-1,0]\) and has nonnegative damping. Starting with modulus at most \(E\Theta\) yields
\[
 |\phi(0)|\le e^{-b^2/(2a)} E\Theta+C_K r^5/\sqrt\beta
             \le m E\Theta+C/K+C_K r^5/\sqrt\beta .
\]
Average real parts over n. Taking the indicator of the positive deviation of \(E[L_0\mid\mathcal G]\) from m controls its positive part. The unconditional mean estimate controls the signed difference. This proves (19).

Now choose at least \(c_K(s/r)^3\) spatial centers with spacing \(10Kr\) and that margin from the rim. Order the centers arbitrarily. At each center take \(\mathcal G\) generated by the previous **inner** readings \(L_0\) only. They lie outside the variation region. The difference between unconditional covariance and mean conditional covariance is bounded by twice the left side of (19) since \(|L_d|\le1\). First take K large, then r sufficiently large and \(c_0\) sufficiently small. We obtain \(E\operatorname{Cov}(L_0,L_d\mid\mathcal G)\ge\gamma/2\). By conditional Pinsker on the product test \(L_0 L_d\), and then Jensen,
\[
 I(L_0;L_d\mid\mathcal G)
       \ge \tfrac12 E\operatorname{Cov}(L_0,L_d\mid\mathcal G)^2
       \ge \gamma^2/8 .
\]
The chain rule for the vector of inner readings against the whole \(H_d\), followed by data processing on the outer reading in each term, sums these lower bounds. No independence of distant probes is required. Using (5) proves (2). Fixing one sufficiently large r for \(d=2\) gives the remaining lower bound of (1). The constants absorb the fixed bump and K.

## Not done / not checked

**GAP:** Take \(R=\lfloor\min\{s^{1/3},\beta^{1/80},h/4\}\rfloor\) once large enough. Equations (1) and (4)–(5) give a gain of at least \(\log R-O(1)\) in the SEED9 (7) log budget from the first annulus. The estimates apply separately for each allowed pair of skins, or to their fixed average with common admissible scales. They give no repeated gain of that size on the residual at larger separations. In particular the directional estimates cannot be restarted with a fresh raw surface at each step and multiplied. SEED9 still needs a total gain of order \(3\log s\) in its surface-rank test. The right side of (18) still grows with s in this range. Even when the ordinary force is large, its signed terminal pairing could be small.

The result is at the actual finite coupling. For physical use take \(s=\lceil L/a_{\rm mesh}\rceil\) at one fixed L, with \(s=LM\) in SEED2's integer-length application. Use the same issued coupling, cutoff and returned outer index throughout. When \(s,\beta,h\to\infty\) the fractional conclusion follows without imposing a relative rate. The other seven masks have earlier pins. A physical application still requires simultaneous success of all budgets in the prescribed order, for example eventual inner cutoff success at frequently returned outer indices, and the matching, reconstruction, parity and divergence hypotheses of SEED2. No physical seed or continuum mass gap follows here.

## Resume here

The \(R^2\) cost per patch is largely a price of conditioning on the side walls of the prism. A next test is whether overlapping tangential regions or a conditional entropy chain with fewer new side walls can retain the bulk cancellation across a larger set. The probe bound (2) is a control on any such improvement. In its range a claim \(W(d)=o((s/d)^3)\) would fail by taking \(r=d\) large. For the gap program one also needs an independent mechanism beyond the local Gaussian regime, or a bound on the actual signed response in SEED9.
