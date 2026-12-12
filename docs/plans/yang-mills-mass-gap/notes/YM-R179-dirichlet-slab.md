# YM-R179 | A Dirichlet slab bound for Wilson wall histories

## Result

Use the ordinary four-dimensional periodic fundamental \(SU(2)\) measure. At \(t/\log M\to a>0\), with an even period \(m=LM\) and spatial periods \(2m\), the wall tests of YM-R177 also work with spacing comparable to \(t^{1/40}\) and collar half-width \(O(t^{1/40}\log M)\). For any fixed \(D>0\) the reconstruction error can be made \(O(M^{-D})\) by choosing the constant in that half-width before taking the limit.

The new estimate concerns a finite column with its lateral wall and both ends held fixed. For two paths of sufficiently small total price on a slab of height \(h\) of order \(R\log t\), where \(R\) bounds the spatial sides, the four kernels obtained by keeping or exchanging their endpoints have cross ratio \(1+O(t^{-1/20})\). This comparison includes the endpoint dependence of the original compact integrals. It uses a common quadratic determinant and a projection onto the divergence-free part of a relative cubical complex. No gauge fixing across a whole periodic cycle enters the comparison. A collar with the stated order of thickness still retains \(\Theta(V\log M)\) links, where \(V\) is spatial volume.

## Labels

**conjectured**. Paper argument developed with a parallel Codex investigation. The probability estimate uses the joint price inequality of YM-R177, with the direct proof of YM-R174 on the trajectory considered here. The conversion to the physical tests uses YM-R177. The estimates do not establish the smallness of either test. No measurement or formal verification.

## Evidence

### 1. The fixed cylinder and its four integrals

Use unit quaternions, product probability Haar and one price \(c_p=1-\operatorname{Re}U_p\) per elementary face. Write
\[
  \Omega=\prod_{i=1}^{3}[0,l_i],\qquad
  \Lambda=\Omega\times[0,h],\qquad 2\le l_i\le R,\qquad 4\le R\le t^{1/40}.
\]
The intervals here are lattice intervals. Fix all spatial links on the spatial boundary at all times and all temporal links based at boundary vertices. These data form the lateral wall \(w\). For two full spatial end slices \(x,y\) agreeing with \(w\), integrate
\[
                 H(x,y)=\int e^{-t S}\,d\nu,\qquad
                 S=\sum_{p\subset\Lambda} c_p .                    \tag{1}
\]
Integrate every remaining free link, including the interior temporal links. We include the prices of faces wholly on the wall and both spatial end layers. Removing wall-only factors or changing the split of end-layer factors has no effect on the cross ratio below.

Take \(A>0\) a sufficiently large absolute constant and \(B_0>0\) a fixed constant. Set
\[
 h=\lceil A R\log t\rceil,\qquad N=R^3(h+1),\qquad
                  s=B_0 N\log t/t .                              \tag{2}
\]
For pairs \(x_i,y_i\), \(i=1,2\), with the **same** wall, suppose there are two actual configurations satisfying \(S\le s\) for \((x_1,y_1)\) and \((x_2,y_2)\). We prove, uniformly for these data and \(t\) sufficiently large,
\[
 \left|\log\frac{H(x_1,y_1)H(x_2,y_2)}
                      {H(x_1,y_2)H(x_2,y_1)}\right|
                         \le C t^{-1/20}.                         \tag{3}
\]
The constant may depend on \(A,B_0\). No low-price assumption on the two exchanged pairs is needed.

### 2. A common coordinate chart

First choose one system of boundary frames for all four integrals. At time zero make a spanning tree of the cubical surface trivial. Extend those frames along the boundary time lines so that every boundary temporal link is the identity. This is a change of the specified boundary data applied consistently to all four kernels. It preserves each integral by changing the free links by the corresponding gauge transformations. At time zero each remaining boundary link closes a simple loop with its tree path in the cubical two-sphere. One side of this loop is tiled by at most \(6R^2\) faces. Its chord distance from identity is at most the sum of the face distances. This follows by writing the boundary holonomy as a product of conjugates of the face holonomies in the filled disk, using a dual spanning tree to cancel interior edges. The distance bound also follows by cutting the disk along the remaining interior edges. At later times the same boundary link changes by a strip of at most \(h\) temporal faces. Cauchy–Schwarz and \(S\le s\) give for each spatial boundary link
\[
                         |u-1|\le C\sqrt{(R^2+h)s}.                \tag{4}
\]
All faces used in this argument are on the common wall.

At every spatial layer take the edges along the first direction from the plane \(x=0\) to each successive interior vertex as rooted trees. Set these links to identity, acting only at interior vertices. On the fixed ends use their given data to choose the frames. On the free layers this is triangular Haar disintegration. The temporal links are transformed with the two adjacent frames, still integrated with Haar. The free site gauges have total mass one. Thus the same numbers of free links and the same Haar factors apply to all pairings. End frames depend only on that end and the common wall. In particular the frames of \(x_1\) in the two occurrences of that end agree.

Here is a uniform small-field bound. Fix a large constant \(J_0\) independent of the data. In any one of the four transformed configurations with \(S\le J_0 s\), every remaining link has distance from identity at most
\[
                     u_*=C_{J_0} R\sqrt{(R^2+h)s}.                \tag{5}
\]
For a spatial edge transverse to \(x\), compare to its parallel edge on \(x=0\). The connecting strip uses at most \(R\) faces. The two first-direction paths consist of tree or wall links. For the last edge along \(x\) of a row compare to the route along \(y=0\) and the faces \(x=0,l_1\), using at most \(R^2\) faces and at most \(3R\) exterior edges. These are the detours of YM-R177. A temporal link at an interior vertex uses the \(x\)-time strip to the identity temporal link on \(x=0\), with the two tree paths trivial. Its comparison uses at most \(R\) faces. These estimates, (4), and \(|1-U_p|^2=2c_p\) prove (5). The given original configurations in particular bound the fixed links and end data this way.

For large \(t\) the bound \(u_*\) tends to zero. Use principal imaginary quaternion logarithms \(z_e\) with \(\exp z_e=\cos|z_e|+z_e\sin|z_e|/|z_e|\). Chords and angles are comparable near the identity. Write the quadratic action on the free real coordinates \(z\), with the fixed coordinates included when forming the face sums, as
\[
               Q(z)=\tfrac12\sum_{p\subset\Lambda}
                             \left|\sum_{e\in\partial p}
                                            \sigma_{pe}z_e\right|^2 ,
                                                                    \tag{6}
\]
where \(\sigma_{pe}\) is signed incidence and the tree coordinates are zero. We extend the free variables in (6) over all of Euclidean space. The additive version of (5) holds on \(Q\le J_0s\) as well. Indeed, use the exact telescoping sums along the same strips and rectangles, bounding the exterior logs by (4). No bound on the unfixed Euclidean coordinates is required before this argument.

On **either** of the two indicated low-action sets, multiplication of four quaternion exponentials gives
\[
    |S-Q|\le C N u_*^3,\qquad
    d\nu=c_0^{d/3}\exp[O(Nu_*^2)]\,dz,\qquad c_0=1/(2\pi^2),         \tag{7}
\]
where \(d=O(N)\) is the real dimension of the free links after the trees are fixed. For the first estimate, the linear term in the oriented product minus identity is the signed sum in (6), the remainder is \(O(u_*^2)\), and the price is half the squared chord. The Haar factor per link is \(c_0(\sin |z_e|/|z_e|)^2\). The bounds follow on summing over \(O(N)\) faces and variables. In particular
\[
 \begin{aligned}
  N&=O(R^4\log t),&
  u_*&=O(R^4(\log t)^{3/2}/\sqrt t),\\
  t N u_*^3&=O(R^{16}(\log t)^{11/2}/\sqrt t)=O(t^{-1/20}),&
  N u_*^2&=O(R^{12}(\log t)^4/t)=O(t^{-1/20}).
 \end{aligned}                                                     \tag{8}
\]
These generous exponents use \(R\le t^{1/40}\). The constant \(J_0\) will be chosen once in section 4.

### 3. The quadratic interaction between the two ends

All linear-algebra statements in this section hold separately in each of the three real components of a logarithm. The variations have zero boundary data. The spatial vertex space consists of functions on strictly interior vertices extended by zero. The edge space consists of functions on spatial edges touching the interior, extended by zero on edges of the boundary. Let \(G\) denote spatial gradient on these spaces and \(C\) spatial curl, with their ordinary counting inner products. Then \(CG=0\). The operator \(G^*G\) is invertible since the zero boundary fixes the constant. Define
\[
                P=I-G(G^*G)^{-1}G^* .
\]
The subspace of spatial edge variations zero on the first-direction trees projects bijectively under \(P\) onto \(\ker G^*\). A tree-zero gradient vanishes by following each rooted path from the exterior. Conversely subtracting a unique gradient sets all those tree values to zero, without changing \(P\).

To see the quantitative bound, let \(d_i\) be the difference from \(l_i-1\) interior vertex values, with zero boundary, to the \(l_i\) successive oriented edges of an interval. In the first component of the spatial edge space the relative Laplacian \(GG^*+C^*C\) is
\[
     d_1d_1^*\otimes I\otimes I
        + I\otimes d_2^*d_2\otimes I
        + I\otimes I\otimes d_3^*d_3.                             \tag{9}
\]
The other components permute the directions. Indeed first-direction edges have all first-coordinate intervals and strictly interior transverse coordinates. Each curl component is the difference of the two transverse differences on its oriented face, with all boundary edges zero. The two off-diagonal products in \(C^*C\) cancel those of \(GG^*\) by commutation on different factors, giving (9). The sine vectors with zero endpoints diagonalize \(d_i^*d_i\) with eigenvalues \(4\sin^2(k\pi/(2l_i))\), \(1\le k<l_i\). The factor \(d_i d_i^*\) in the component's own direction has a constant edge vector in its kernel. We use only the two transverse terms for the lower bound, with \(\sin x\ge 2x/\pi\) on \([0,\pi/2]\). Consequently on \(\ker G^*\)
\[
                           8R^{-2}I\le C^*C\le 12I.                \tag{10}
\]

Write \(u_j\) for the spatial nonwall values at time \(j\), with tree entries zero, and \(v_j\) for the temporal interior values. The temporal-face part of (6) that depends on free variables is a sum of
\[
                    \tfrac12\|u_{j+1}-u_j-Gv_j+w_j\|^2 ,
\]
with the sign of \(v_j\) chosen by orientation and \(w_j\) given by the fixed wall. Minimizing over each \(v_j\) applies \(P\) to the vector inside the norm. The spatial terms are \(\tfrac12\|Cu_j+b_j\|^2\) with fixed wall contributions \(b_j\), and \(Cu_j=CPu_j\). Thus the remaining minimization uses the independent variables \(Pu_j\in\ker G^*\), \(1\le j<h\). Its Hessian \(\mathcal B\) is block tridiagonal in time, with the spatial operator of (10) plus the time Dirichlet Laplacian. It satisfies
\[
                         8R^{-2}I\le\mathcal B\le16I.              \tag{11}
\]
The **original** Hessian \(B\) in the free tree coordinates of (6) is positive definite as well. This follows from (11), bijectivity on the tree space and the positive temporal squares with Hessian \(G^*G\). It is independent of all fixed data and bounded above by \(24I\), since each squared face sum is bounded by four times the sum of the squares of its four entries, and each link meets at most six faces.

Let \(M_{ij}\) be the minimum in (6) with ends \(x_i,y_j\). In the reduced minimization the linear term is a common vector plus separate left and right vectors, supported for the end-dependent parts at times \(1\) and \(h-1\). The difference of the two left vectors, and that of the two right vectors, each have norm at most \(C R^{3/2}\) since the projected end values have bounded logs on \(O(R^3)\) edges. The constant term has no direct two-end interaction when \(h\ge2\). Completing the square shows that
\[
                   M_{11}+M_{22}-M_{12}-M_{21}                    \tag{12}
\]
is, up to sign, the matrix element of \(\mathcal B^{-1}\) between those two differences. All wall-dependent linear shifts cancel.

For clarity put \(\alpha=8R^{-2},\ b=16,\ k=\lfloor h/2\rfloor\). For \(h\ge6\) the polynomial
\[
       \frac{1-T_k((\alpha+b-2x)/(b-\alpha))/
                          T_k((\alpha+b)/(b-\alpha))}{x}
\]
has degree \(k-1<h-2\). Here \(T_k\) is the Chebyshev polynomial. Its value at \(\mathcal B\) has zero block between times \(1,h-1\), since a product of \(j\) block-tridiagonal factors connects times at distance at most \(j\). The uniform error for \(1/x\) on \([\alpha,b]\) is at most \(2\alpha^{-1}\exp(-2k\sqrt{\alpha/b})\), by \(|T_k|\le1\) on \([-1,1]\) and \(T_k(\cosh u)=\cosh(ku)\), with \(u=2\operatorname{artanh}\sqrt{\alpha/b}\). Hence
\[
    t|M_{11}+M_{22}-M_{12}-M_{21}|
                        \le C t R^5 e^{-c h/R}=O(t^{-1})           \tag{13}
\]
for \(A\) sufficiently large. This estimate concerns the genuine minimum in the tree variables, since the projection was used only to minimize the quadratic expression.

### 4. Absolute comparison of all four integrals

The given paths, evaluated in (7), imply \(M_{11},M_{22}\le s+O(t^{-1-1/20})\). Since the minima are nonnegative, (13) gives \(M_{12},M_{21}\le3s\) for large \(t\). Thus each of the four choices has a small quadratic minimum. This step precedes the comparison for the exchanged data.

For each pair define
\[
            G_{ij}=c_0^{d/3}(2\pi/t)^{d/2}
                         (\det B)^{-1/2}e^{-t M_{ij}} .
\]
This uses the full free tree Hessian. No determinant of an unaccounted change of coordinates to the projected space is involved. By \(B\le24I\) and \(d=O(N)\), \(G_{ij}\ge \exp[-3ts-C N\log t]\). Choose the fixed \(J_0>3+C/B_0\) in (5), with \(C\) the constant in this lower bound. We can increase \(J_0\) once more for the Gaussian tail. The compact integral on \(S>J_0s\) is bounded by \(e^{-J_0 t s}\), because the reference measure has mass one. Its ratio to \(G_{ij}\) is \(O(e^{-cN\log t})\). The Gaussian integral beyond \(Q>J_0s\) is also a fraction \(O(e^{-cN\log t})\) of \(G_{ij}\). Under the normalized Gaussian, \(2t(Q-M_{ij})\) has a chi-squared law with \(d\) degrees of freedom, whose exponential moment at \(1/4\) is \(2^{d/2}\).

Bound the compact integral from above by using (7) on \(S\le J_0s\), extending the resulting Gaussian to the entire free Euclidean space and adding the compact tail. Bound it from below by integrating on \(Q\le J_0s\), which lies in the injective logarithm chart by the additive estimate following (6), and then removing the Gaussian tail. Thus
\[
                         H(x_i,y_j)=G_{ij}(1+O(t^{-1/20})).
\]
The four determinants and Haar constants agree. Equation (13) gives (3). The constants in the two discarded fractions can be made strong enough for the stated power by fixing \(J_0\) larger, since \(ts=B_0N\log t\) with \(B_0>0\). The proof only needs a small chart on these Dirichlet data. It makes no assertion that the periodic torus admits one such chart for all fields.

### 5. From slabs to two wall histories

For the spatial torus divide each circle of length \(N_i\) into \(\lfloor N_i/\ell\rfloor\) intervals, distributing the remaining steps, with
\(\ell=\lfloor t^{1/40}/2\rfloor\) and \(R=2\ell\). Assume \(N_i\ge2\ell\). Each side of every cell lies in \([\ell,R]\), so one choice of \(h\) in (2) works throughout. At each collar retain all spatial links with both endpoints on the grid planes and all temporal links at wall sites, as in YM-R177. The two collar centers are separated by \(m/2\). Choose
\[
      J=\left\lceil A_D\frac{\log M}{\log t}\right\rceil,\qquad
                          q=Jh .                                 \tag{14}
\]
Then \(q=O_D(R\log M)=o(m)\) and \(4q<m\) eventually. We give the probability argument for one collar, centered at time zero. It applies unchanged to the other one.

Fix the wall history \(W_0\) throughout the collar. The remaining interiors are conditionally independent bridges given both full outer slices. In one column draw two independent pairs of outer data from their conditional law given the wall history. Given these pairs draw two independent bridges. Integrate the fields between successive multiples of \(h\) to obtain transfer factors (1). Shared spatial end-layer factors counted twice can be divided out as single-layer weights. They cancel in every assignment ratio. Conditional on the unordered pairs of sampled spatial layers and the two endpoint assignments, the two possible weights at each step are the products
\[
 A_j=H(x_1,y_1)H(x_2,y_2),\qquad B_j=H(x_1,y_2)H(x_2,y_1).
\]
The two-by-two symmetric assignment matrix has diagonal \(A_j\), off-diagonal \(B_j\). Hence its normalized second eigenvalue is \(\rho_j=(A_j-B_j)/(A_j+B_j)\).

On a slab for which both actual paths satisfy \(S\le s\), (3) gives \(|\rho_j|\le C t^{-1/20}\le t^{-1/25}\) eventually. The intermediate path data witness this bound on the unordered pair. One must integrate those data before forming the assignment matrix. There is no conditioning of the assignment law on a small-action event.

If fewer than half the slabs of one half-collar have both prices at most \(s\), some single path has more than \(J/4\) slabs with price exceeding \(s\). On that path the distinct faces of the entire half-column then have total price greater than \(Js/8\), since shared layers occur at most twice. For any set \(D'\) of distinct faces, YM-R177 (1) gives
\[
               \mathbb E\exp\left(\tfrac t2\sum_{p\in D'}c_p\right)
                          \le e^{C|D'|}.
\]
This follows by softening the four-cells incident to the marked faces, applying trace Hölder in the four directions and using the elementary volume estimate in YM-R174 (3) under the prescribed scaling. The stronger total price moment of YM-R83d is an alternative. Here \(|D'|\le C' JN\) by (2). Each path, averaged over the walls and outer data, has the original Wilson marginal. Thus the probability of this exception is at most \(2\exp(-c JN\log t)\) for large \(t\). There is no independence premise for the slab prices.

For a given pair of endpoint choices \(e,e'\) at fixed walls, let \(P_e,P_{e'}\) be the two center laws. The conditional center bias in the assignment chain has magnitude at most the sum of the two products of \(|\rho_j|\), one along each half. This follows by multiplying the two-by-two matrices, as in YM-R177 section 2. Consequently
\[
 \mathbb E\operatorname{TV}(P_e,P_{e'})
             \le 2t^{-J/50}+4 e^{-c JN\log t}.                    \tag{15}
\]
We use the one-step endpoint likelihood estimate, even though (15) was obtained from longer steps. For a column with \(k_i\) spatial links touching its interior, each original time step with fixed walls has integrated kinetic weight in \([e^{-2tk_i},1]\). After removing pure endpoint factors, only two such kernels can change, so the normalized log ratio of center laws has absolute value at most \(8t k_i\).

Write \(E\) for all the unretained outer spatial data, \(C\) for the center interiors and \(V\) for the spatial volume. Jensen's inequality and the symmetrized divergence estimate give
\[
 \begin{aligned}
 I(E;C\mid W_0)
   &\le\sum_i I(E_i;C_i\mid W_0)\\
   &\le 48tV\left(2t^{-J/50}+4 e^{-c JN\log t}\right).             \tag{16}
 \end{aligned}
\]
The first inequality uses conditional independence given \(E,W_0\) and dependence on the column's own \(E_i,W_0\), as proved in YM-R177. The second uses \(\sum_i k_i\le3V\). For \(V=(2m)^3\), \(t/\log M\to a>0\), choosing \(A_D>50(D+5)\) gives the claimed \(O(M^{-D})\) error. Other spatial periods of polynomially bounded volume allow a corresponding adjustment of \(A_D\).

### 6. What is retained

For the two complete opposite slices \(X,Y\) and their wall histories \(W_X,W_Y\), let \(\epsilon\) be the sum of the two bounds (16). Conditional resampling from the actual individual wall laws \(P_{X\mid W_X}\) and \(P_{Y\mid W_Y}\) applied separately to the actual joint wall law has relative entropy error at most \(\epsilon\), with the true law in the first argument. This is the conditional product argument of YM-R177. For \(k\) the negative log swap affinity, \(K_m\) the physical cost and \(S_j=\operatorname{Tr} T^j/\|T\|^j\) the normalized trace at these spatial periods, that note gives
\[
 \begin{aligned}
       e^{-K_m}&\ge e^{-k(P_{W_X,W_Y})}-2\sqrt{2\epsilon},\\
       K_m&\le 2I(W_X;W_Y)+2\epsilon,\\
       k(P_{W_X,W_Y})&\le2I(W_X;W_Y)\le4\log S_{m/2-2q}.
 \end{aligned}
\]
In particular \(k(P_{W_X,W_Y})\le1/40\) or \(I(W_X;W_Y)\le1/80\) suffices eventually for the physical six-percent test. The reverse frequency implication after a fixed enlargement follows from YM-R177 section 5, since (14) has \(q=o(m)\). As there, the enlargement and the collar prescription must be fixed before testing for arbitrarily late hits.

## Not done / not checked

GAP: the slab estimates concern communication **conditional on the lateral walls**. They leave the two-history information itself uncontrolled. With (14) the retained spatial fraction is of order \(1/R\) but the actual retained link count per collar is of order \(V\log M\). A finite bound on physical information has not been obtained. The argument provides no claim of a continuum mass gap.

## Resume here

Look for estimates on the integrated wall law that preserve the cancellation of the two endpoint linear terms in (12). A comparison that estimates each of the four logarithms separately would have to account for the determinant and the common wall contribution.
