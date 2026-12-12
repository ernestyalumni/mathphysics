# YM-R161 | The bulk heat disappears from the action seen by two cuts, in parameter average

## Result

Take the periodic fundamental \(SU(2)\) Wilson law on \(b\times(2b)^3\), with even \(b\), \(W=b(2b)^3\) sites, product probability Haar and density proportional to \(e^{-tS}\), where
\[
 S=\sum_p(1-\tfrac12\operatorname{Re}\operatorname{tr}U_p).
\]
Each elementary face is counted once. Let \(\mathcal X\) consist of the spatial links at times 0 and \(b/2\). Write
\[
        V_{\mathcal X}(t)=\operatorname{Var}_t(\mathbb E_t[S\mid\mathcal X]).
\]
Here is a paper bound for this particular Wilson observable. For all sufficiently large \(T\), put
\[
 l=\lfloor T^{1/128}\rfloor,\quad b\ge 4l,\qquad
 \delta_T=\sqrt{\log T/l}.
\]
The threshold for \(T\) and all implicit constants depend only on the dimension and this normalized group and action, independently of \(b\). The power \(1/128\) just accommodates the losses in the proof. With this choice \(\delta_T\sim(\log T)^{1/2}T^{-1/256}\). Then
\[
 \begin{aligned}
 \frac{t}{W}\mathbb E_t S&=\tfrac92+O(\delta_T)
                       &&(T\le t\le2T),\\
 \frac{t^2}{W}\mathbb E_t\operatorname{Var}_t(S\mid\mathcal X)
           &\ge\tfrac92-O(l^{-1}) &&(T\le t\le2T),\\
 \frac{T}{W}\int_T^{2T} V_{\mathcal X}(t)\,dt&=O(\delta_T).
                                                                    \tag{1}
 \end{aligned}
\]
The full variance in the last line in place of \(V_{\mathcal X}\) gives \(9/4+O(\delta_T)\). Thus the projection onto the two cuts loses the **entire leading coefficient in this average**. Neither the average nor the error is a uniform bound at each \(t\). The factor \(W\) is decisive for the remaining problem.

## Labels

**conjectured** in the program ledger. Three independent readers accepted the finite-volume paper calculation of (1) with clarifications, recorded in YM-R161r. No numerical input or kernel replay. This uses exactly the Wilson action above and neither a physical seed nor the November source. The cut interpretation is shared with YM-R158s. The end of the note explains how far (1) is from a sufficient estimate.

## Evidence

### 1. A finite box and its tree variables

Split each spatial circle into consecutive intervals with between \(l\) and \(2l\) sites. Do the same separately on the two time half-circles starting at the cut slices. Use disjoint site boxes. The partition exists by taking as many intervals of length \(l\) as fit and distributing the remainder. Edges crossing between boxes, and faces outside the union of the internal face sets, number \(O(W/l)\). An edge entirely on a cut is either a crossing edge or lies in a box boundary. A noninternal face uses only crossing edges and internal edges with an endpoint on the boundary. This follows by examining the one or two coordinates in which the unit square crosses an interval end.

In each box \(B\) take the rooted tree of paths that run in increasing coordinate order from a fixed boundary corner, where \(h_{\rm root}=1\). An internal edge \(e=(x,y)\) becomes \(h_x U_e h_y^{-1}\), with \(h_x\) the original transport along the tree from the root. A tree edge thus becomes one. The original internal product law factors as independent probability Haar for the \(h_x\) away from the root and the remaining chord variables. Indeed successive tree links change to vertex variables by Haar translations. Conditional on these, the chord changes are left and right translations. Leave crossing links in their original coordinates. Let \(n_B\) be the number of sites and \(q_B\) the number of chords. Counting the internal positive links gives
\[
 q_B=3n_B+O(l^3),\qquad d_B=3q_B=O(l^4).
\]
The internal action \(S_B\) depends only on these chords by gauge invariance. Coordinates \(z_e\) are shortest logarithms on the unit quaternion sphere, with Euclidean norm equal to geodesic length. The cut locus has Haar measure zero. Write \(z\) for the concatenated vector.

For absolute constants, depending only on dimension,
\[
 c l^{-8}|z|^2\le S_B\le C|z|^2,\qquad
 Q_B=\nabla^2 S_B(0),\qquad c l^{-8} I\le Q_B\le C I .              \tag{2}
\]
For the lower bound append the chord to the tree path ending at its tail. By interchanging adjacent coordinate steps it becomes the tree path to its head. It takes at most \(C l^2\) interchanges, all inside the box. Each changes the path product by a translated or conjugated elementary face or its inverse. By the bi-invariant metric and \(1-\cos r\ge2r^2/\pi^2\) for \(0\le r\le\pi\), each chord distance is at most \(C l^2\sqrt{S_B}\). Sum the squares over \(O(l^4)\) chords. Conversely every face distance is at most the sum of its four chord distances, with tree terms zero. Use \(1-\cos r\le r^2/2\) and the bounded incidence. The Hessian bounds follow by taking the quadratic term. This argument uses a free box even when the underlying Wilson law is periodic. There is no chart assumption on holonomies around a periodic direction.

### 2. Partition comparison with the same box constants at both endpoints

Write \(F(t)=W^{-1}\log Z_b(t)\) and keep the tiling fixed for \(T/2\le t\le4T\). Let \(h_0\) be the density of a single probability Haar variable at zero in the logarithm chart. Set
\[
 \mathcal G_B(t)= h_0^{q_B}(2\pi/t)^{d_B/2}(\det Q_B)^{-1/2}.
\]
For this whole parameter interval we claim
\[
 \left|F(t)-W^{-1}\sum_B\log\mathcal G_B(t)\right|
       \le C\frac{\log T}{l}.                                        \tag{3}
\]

Here are details of the box estimate. Put \(R=T^{-1/4}\) and \(\epsilon=C l^8 R\). Within \(|z|\le R\), Taylor expansion face by face gives
\[
 |S_B-\tfrac12 z^{\mathsf T}Q_B z|\le C R |z|^2.
\]
Indeed all derivatives through order three are uniformly bounded for a single face in these charts and each edge belongs to at most six faces. Thus the quadratic exponent can be compared with factors \(1\pm\epsilon\) by (2). For one chord the chart density factor is bounded below by \(e^{-C|z_e|^2}\) on this region. The full density relative to \(h_0^{q_B}\) lies between \(e^{-C|z|^2}\) and one by the factor \((\sin |z_e|/|z_e|)^2\). Outside this ball the integral is at most \(\exp(-ctR^2/l^8)\) by (2) and probability normalization. This is negligible even relative to \(\mathcal G_B(t)\ge\exp(-Cl^4\log T)\), since \(T^{1/2}/l^8\gg l^4\log T\). Scaling the Gaussian with \(1-\epsilon\) therefore bounds the internal partition above by
\(\mathcal G_B(t)\exp(C(1+d_B\epsilon))\). Drop every noninternal face for the upper bound on \(Z_b\).

For the lower bound restrict each boundary chord, meaning one with either endpoint on the boundary, to a ball of radius \(T^{-1/2}\). Write \(z=(z_I,z_D)\) for the remaining and boundary chords, with scalar dimensions \(d_I,d_D\), \(d_D=O(l^3)\). Integrate over \(|z_I|\le R/2\). This product region lies in \(|z|\le R\) for large \(T\) since \(l^3/T=o(R^2)\). In the lower comparison by the Gaussian with precision \(t(1+\epsilon)Q_B\), average the integrand at \(z_I\) and \(-z_I\). In this lower bound on the integral the mixed term can be discarded since \(\cosh\ge1\). The boundary diagonal block costs at most \(C d_D\) in the exponent by (2). The unrestricted interior Gaussian has
\(\mathbb E |z_I|^2\le C d_I l^8/T=o(R^2)\), so the truncated one retains at least half its mass. The boundary product volume is at least \(c^{d_D} T^{-d_D/2}\). Finally
\[
 \frac{\det Q_B}{\det (Q_B)_{II}}\ge(c l^{-8})^{d_D},
\]
because minimizing the quadratic form in the interior variables leaves the Schur complement still bounded below by \(cl^{-8}I\). Tracking the factors gives an internal integral on this region at least
\(\mathcal G_B(t)\exp[-C(1+d_B\epsilon+d_D\log T)]\).

Also restrict all boundary vertex variables and original crossing links to balls of radius \(T^{-1/2}\), costing at most \(C(W/l)\log T\) in negative log mass. Any internal edge used in a crossing face has **both** endpoints on that face of the box boundary. Its original value is therefore within \(3T^{-1/2}\) of one by the tree reconstruction. Crossing faces cost in total at most \(CW/l\) in the exponent. Interior tree variables have no further restrictions. This proves (3) because \(\epsilon=O(1/l)\) and there are \(O(W/l^4)\) boxes.

### 3. A first derivative and integrated full heat

Subtract (3) at \(t\) and \(\lambda t\) in the indicated interval. The coefficient \(9/2\) comes from half the number of scalar degrees of freedom per site after fixing the tree, with three coordinates for each of the asymptotically three remaining chords per site. The determinants and Haar density cancel exactly, giving
\[
 F(\lambda t)-F(t)=-a_B\log\lambda+O(\delta_T^2),
 \qquad a_B=(2W)^{-1}\sum_B d_B=\tfrac92+O(l^{-1}).
\]
Take \(\lambda=1\pm\delta_T\) with \(T\le t\le 2T\). Convexity places \(F'(t)\) between the two secant slopes. Since \(F'(t)=-\mathbb E_t S/W\), this proves the first line of (1). The bounded finite action gives \((d/dt)\mathbb E_t S=-\operatorname{Var}_t S\). Integration and the two endpoint estimates give
\[
 \int_T^{2T}\operatorname{Var}_t S\,dt
      =W T^{-1}(\tfrac94+O(\delta_T)).                              \tag{4}
\]
No differentiability of the approximation error was used.

### 4. A local vector field on the unfrozen chords

We next prove the second line of (1) by a lower bound on the fluctuations **inside** the cuts. Use the same boxes and leave all boundary chord variables, all tree variables and all crossing variables untouched. In a given box act only on its \(d_I\) interior scalar directions. These derivatives do not change a cut variable. They act on \(S\) exactly as on \(S_B\), even after conditioning on the original cuts, because no noninternal face uses an interior chord.

Take the three invariant orthonormal vector fields on each unit quaternion factor. Write \(L_i\) for the entire list on the interior chord factors of this box. They have zero divergence for Haar. For a vector of scalar coefficients \(Y\) write \(L_Y=\sum_i Y_iL_i\) and \(\operatorname{div}Y=\sum_i L_iY_i\). Use
\[
 D_i=L_i S_B,\quad P=((Q_B)_{II})^{-1},\quad Y=PD,\quad
 B_1=\operatorname{div}Y,\qquad R_B=tD^{\mathsf T}PD-B_1.
\]
The tangent bases at one are the logarithm bases in (2). Crucially \(P\) is a **constant matrix** on these coordinates. It has operator norm at most \(C l^8\). All derivatives are on the compact group, globally smooth. We do not differentiate a shortest logarithm.

Integration by parts gives \(\mathbb E_t[fR_B]=\mathbb E_t L_Y f\). In particular \(R_B\) has conditional mean zero given everything except the interior chords of this box, hence also given \(\mathcal X\). A score can depend on **boundary chords** of its own box as well. For \(B'\ne B\) the derivative \(L_{Y_B}R_{B'}\) vanishes, so \(\mathbb E_t[R_B R_{B'}]=0\) by the same integration by parts. Independence of the tilted boxes is unnecessary. With inner products in the tilted law we get the two exact identities
\[
 \begin{aligned}
 t\,\mathbb E_t[S R_B]&=\mathbb E_t B_1,\\
 \mathbb E_t R_B^2&=\mathbb E_t B_2,\qquad
 B_2=2\operatorname{div}(P L_Y D)-L_Y B_1.                          \tag{5}
 \end{aligned}
\]
For the first, \(L_Y S=D^{\mathsf T}PD\) and \(\mathbb E_t R_B=0\). For the second differentiate \(R_B\) along \(Y\), use symmetry and constancy of \(P\), and apply \(t\mathbb E_t[D\cdot Z]=\mathbb E_t\operatorname{div} Z\) to \(Z=P L_Y D\). The entries of \(L_Y D\) are directional derivatives of scalar components in this frame. No two invariant derivatives were commuted.

At all internal chords equal to one, \(D=0\) and the matrix \(L_j D_i\) equals \((Q_B)_{II}\) since the gradient vanishes. Thus \(L_jY_i=\delta_{ij}\), \(B_1=d_I\) and \(B_2=2d_I\). More explicitly, at that point the derivative of \(P L_Y D\) has matrix \(P(Q_B)_{II}\) times the derivative of \(Y\), hence \(I\).

Here is a crude quantitative comparison. Put \(u_B=\max_e |z_e|\) over all chords in the box. Every specified derivative \(L_i S_B, L_iL_j S_B, L_iL_jL_k S_B\) is bounded by an absolute constant, and differs from its value at the identity by at most \(Cu_B\). Each such derivative involves only the bounded number of faces through one specified link. This also follows by changing the at most four group variables of each contributing face along shortest geodesics, using bounded fourth derivatives. Expanding (5), \(B_1\) has at most \(d_I^2\) terms with one factor \(P\). The two terms of \(B_2\) have at most \(3d_I^4\) terms in total before constant factors, each with two entries of \(P\) and at most two derivatives of \(S_B\) of order at most three. Hence
\[
      |B_1-d_I|+|B_2-2d_I|\le C l^{32}u_B.                          \tag{6}
\]
The true periodic law is translation invariant within each face orientation. The internal counts for each orientation are at most \(Cl^4\) and the total mean price per site is \(O(1/T)\) by section 3. Since face prices are nonnegative, \(\mathbb E_t S_B\le Cl^4/T\). The chord estimate in section 1 and Cauchy give
\(\mathbb E_t u_B\le Cl^2\sqrt{\mathbb E_t S_B}\le Cl^4/\sqrt T\). This expectation averages the cuts as well. There is no claim uniform over arbitrary fixed boundary configurations.

Put \(S_0=S-\mathbb E_t[S\mid\mathcal X]\). Expanding the nonnegative square of \(tS_0-\tfrac12\sum_B R_B\), using orthogonality and (5)–(6), yields
\[
 t^2\mathbb E_t\operatorname{Var}_t(S\mid\mathcal X)
 \ \ge\ \sum_B \mathbb E_t(B_1-B_2/4)
 \ \ge\ \tfrac12\sum_B d_I-C W l^{32}/\sqrt T
 \ \ge\ W(\tfrac92-O(1/l)).
\]
Indeed removing \(O(l^3)\) boundary directions per box only costs \(O(W/l)\), and \(l^{32}/\sqrt T\le1/l\) for large \(T\). This proves the claimed pointwise lower bound. Integrate it and subtract from (4) by total variance to obtain the last line of (1).

### 5. Relation to the mass-gap program

There is a direct interpretation that keeps all constants. Put \(A_t(x,y)\) equal to the half-strip kernel divided by \(\sqrt{Z_b(t)}\). Use spatial product Haar and include the spatial half-weights at both ends of the symmetric transfer. Closing two independent paths with fixed endpoints gives the opposite-slice density \(p_t(x,y)=A_t(x,y)^2\). Differentiating the pinned integrals gives
\[
 \partial_t\log p_t=-\mathbb E_t[S\mid\mathcal X]+\mathbb E_t S,
 \qquad 4\|A_t'\|_{\rm HS}^2=V_{\mathcal X}(t).
\]
All variables lie on finite compact products, and the kernel is strictly positive and smooth at fixed size. Closing four paths gives \(e^{-K_b}=\operatorname{Tr}A_t^4\) with the conventions of YM-R155. Since \(\|A_t\|_{\rm HS}=1\), \(A_t'\) is perpendicular to \(A_t\). With \(P_4=\operatorname{Tr}A_t^4\), the squared norm of \(A_t^3/P_4-A_t\) is at most \(P_4^{-1/2}-1\) by the eigenvalue comparison of YM-R155 (2). Differentiate the trace and use Cauchy. For \(\Psi(z)=\arccos(e^{-z/4})\),
\[
    |(\Psi(K_b))'|\le\|A_t'\|_{\rm HS}\quad(K_b>0),\qquad
    \int_T^{2T}\|A_t'\|_{\rm HS}\,dt\le C\sqrt{W\delta_T}.             \tag{7}
\]
As in YM-R155, replace \(K_b\) by \(K_b+\epsilon\) in the angle and let \(\epsilon\downarrow0\) to bound increments through zeros. In the notation of YM-R158s, \(4g^2\le V_{\mathcal X}\), so the same averaged upper bound applies to that optimized response.

### 6. Precedents and scope

Tree gauges, small boxes and Gaussian free-energy comparisons have precedents. Chatterjee, *The leading term of the Yang-Mills free energy*, arXiv:1602.01222, Theorem 2.1, treats \(U(N)\) on boxes. See Brennecke, *On the Leading Order Term of the Lattice Yang-Mills Free Energy*, arXiv:2511.07297, Theorem 1 and the following discussion of the Maxwell determinant. Faria da Veiga and O'Carroll, *On Yang-Mills Stability Bounds and Plaquette Field Generating Function*, arXiv:2205.07376, consider free and periodic stability bounds for \(U(N)\). Here we compare two parameters on the same tiling and do not evaluate the Maxwell constant. The proof above uses its own bounds for \(SU(2)\). We do not claim priority for the free-energy method, a leading coefficient, or the general score projection method.

The calculations of (1)–(6) use only the stated periodic law. The transfer setup for section 5 is in YM-R149 and YM-R155. The interior variance idea and two further score calculations originated in parallel Codex analyses for YM-R158s. The present proof uses a deterministic tree-gauge inverse on the unfrozen interior chords and a direct comparison to the full integrated variance. Neither a Fourier limit nor the separate estimates of YM-R158s are inputs to (1).

## Not done / not checked

GAP: along a physical schedule the number of sites grows extremely rapidly. A factor tending to zero **per site** in (1) still leaves a very large total error. In fact \(\sqrt{W\delta_T}\ge c l^{7/4}\) since \(W=8b^4\) and \(b\ge4l\). Thus the displayed upper estimate in (7) eventually exceeds the trivial bound \(\pi/2\) on an angle increment throughout its stated regime. The structural comparison is useful for identifying the missing size of the error. It cannot certify the finite seed. No pointwise upper asymptotic for the specific heat follows from the secants of the pressure. No extrapolation to other gauge groups, separate continuum limits or a physical spectral gap.

## Resume here

To improve the power of the volume, remove the cost of the block boundaries or iterate an exact conditional variance identity on the remaining boundary law. Controlling one more relative error in the full heat would still leave a factor growing like \(b^2\) in (7).
