# YM-R281 | A Wilson heat crossing with an explicit endpoint

## Result

Take the fundamental \(SU(2)\) Wilson ring with even time period \(m=2r\ge4\), spatial sides \(n=2m=4r\), spatial volume \(V=n^3\), and coupling \(t\ge0\). Keep the Wilson transfer \(T\) fixed. On spatial links let \(H=-\sum_e\Delta_e\) for unit round metrics. Write
\[
 R=T^r,\quad A_s=e^{-sH/2}R e^{-sH/2},\quad
 Z_q(s)={\rm Tr}\,A_s^q,\quad
 N(s)=Z_2(s)/\|A_s\|_{\rm op}^2,\quad
 C(s)=\frac{Z_2(s)Z_6(s)}{Z_4(s)^2}-1 .
\]
Thus \(Z_q(s)\) uses \(q\) ordinary Wilson arms, each of length \(r\), joined by \(q\) link heat seams. No ordinary crossing has its Wilson coupling changed. All spatial center sectors of the projected transfer are kept.

Let \(S_m=N(0)\), \(S_{2m}={\rm Tr}\,T^{2m}/\|T\|_{\rm op}^{2m}\), and \(K_m=2\log S_m-\log S_{2m}\). Put \(\delta=1/40\). In fact only \(\log S_m\ge1/40\) is needed for the conclusion below, which follows under the displayed premise since \(S_{2m}\ge1\).
\[
  K_m\ge1/20
  \ \Longrightarrow\
  \exists\,s\in[0,b]\quad
       N(s)=1+\delta,\qquad
       C(s)\ge \frac{\delta(1-\delta)^2}{(1+\delta^2)^2}>0.023 .      \tag{1}
\]
An explicit \(b\) is given in Section 1. A deterministic list of
\(O(1+V[1+\log(1+b t^2)])\) times is sufficient for a witness \(C(s)>1/50\). This is a constant tolerance on a ratio of traces. The test still requires normalized information on the joined arms. It gives no inference from a bounded number of individual local readings.

The main Wilson estimate concerns the terminal heat time. Write
\[
    t_+=\max(1,t),\qquad
    \epsilon=\frac{1+(\log t_+)/r}{t_+}\le1,\qquad Q=D e^{-3s}.
\]
For absolute constants specified below and \(Q\le Q_*\),
\[
  \boxed{\qquad
       \log N(s)
          \le 8\left(8VQ^n+3 C_1 C_2^2 V\epsilon^2 Q^4\right).
        \qquad}                                                     \tag{2}
\]
A winding support costs at least \(n\) links. For the remaining supports the proof gains one boundary plaquette price on **each** of two different open arms. The spatial comparison giving this gain allows an additional site field on each boundary, induced by heat from the orbit of the identity.

In particular \(b\) is bounded by an absolute constant when \(t\ge\sqrt V\). At \(t\asymp\log M,\ m=LM\) with fixed multiplier \(L\) and growing mesh parameter \(M\), it can be taken to be \(\tfrac1{12}\log(V/t^2)+O(1)\). This is an improvement over a direct uniform estimate of the distance of a seam from Haar. It still grows in the latter regime.

## Labels

**conjectured**. Paper argument for independent review. Uses the projected transfer convention of YM-R215 and YM-R266. The counting and force comparisons develop the heat insertion of YM-R276. The spatial repetition argument adapts YM-R171 and YM-R174 to a cylinder with two additional boundary fields. Compare the electric interpolation of YM-R278. No measurement, formal replay or estimate of the trace curvature throughout the physical interval.

## Evidence

### 1. Trace curvature and the cutoff

The Wilson kernel is smooth, symmetric, pointwise positive and positive semidefinite, as verified in Section 2. In particular \(R\) is a nonzero positive trace-class operator. All \(A_s\) are positive semidefinite, and their continuity in Hilbert–Schmidt norm on \(s\ge0\) follows by finite-rank approximation and strong continuity of the heat. The operator norm is continuous as well by domination by the Hilbert–Schmidt norm. Their norms are positive since the overlap with the constant vector is positive. For an explicit cutoff take
\[
 \begin{split}
 \kappa&=e^3\sum_{\ell\ge1}(\ell+1)^2(2\ell+1)^2\ell^4 e^{-\ell(\ell+2)},\\
 D&=72\cdot2^{21}\cdot144\,\kappa,\qquad
 C_1=243\cdot7^6\sum_{j\ge4}j^{18}2^{4-j},\qquad C_2=400,\\
 Q_*&=\min\{1/2,(24 C_1 C_2)^{-1/4}\},\qquad \Delta=\log(1+\delta),\\
 Q_b&=\min\left\{Q_*,\left(\frac{\Delta}{256V}\right)^{1/n},
                 \left(\frac{\Delta}{96 C_1 C_2^2 V\epsilon^2}\right)^{1/4}
                                                     \right\},\\
 b&=\tfrac13\log(D/Q_b).
 \end{split}                                                       \tag{3}
\]
Equation (2) gives \(\log N(b)\le\Delta/2\). Also \(S_{2m}\ge1\), hence \(K_m\ge1/20\) implies \(N(0)\ge e^{1/40}>1+\delta\). Continuity gives at least one crossing, without any monotonicity assumption.

At a crossing write \(1,d_1,d_2,\ldots\) for the squared eigenvalues divided by the largest squared eigenvalue. Then \(\sum_i d_i=\delta\), \(w=\sum_i d_i^2\le\delta^2\), and \(\sum_i d_i^3\ge w^2/\delta\) by Cauchy–Schwarz. Consequently
\[
         1+C(s)\ge \frac{(1+\delta)(1+w^2/\delta)}{(1+w)^2}
                    \ge\frac{(1+\delta)(1+\delta^3)}{(1+\delta^2)^2}.
\]
The middle expression is decreasing for \(0\le w\le\delta^2\) since its derivative has the sign of \(w/\delta-1\). This proves (1). Equality in this estimate occurs for one nonzero excited squared ratio.

The term \(n^{-1}\log(256V/\Delta)\) is bounded for \(n\ge8\). When \(t\ge\sqrt V\), the decreasing function \((1+(\log t)/r)/t\) is at most its value at \(\sqrt V\), giving \(V\epsilon^2\le(1+6\log n/n)^2\). These facts prove the first assertion about \(b\). In the stated logarithmic regime \(\epsilon\sim1/t\) and \(V/t^2\to\infty\), which proves the second.

### 2. Wilson arms and the separate boundary factors

Use probability Haar throughout. A spatial plaquette \(p\) has price \(p(x)=1-\operatorname{ReTr}(U_p(x))/2\in[0,2]\), and \(P(x)=\sum_p p(x)\) counts each of the \(3V\) plaquettes once. On a Wilson step with temporal links \(u\) let
\[
  W(x,u,y)=
     \exp\left[-\tfrac t2(P(x)+P(y))
                   +t\sum_e(x_e\cdot(u\cdot y)_e-1)\right],
        \qquad T(x,y)=\int W(x,u,y)\,du .
\]
The dot is the real quaternion pairing and \((u\cdot y)_{ij}=u_i y_{ij}u_j^{-1}\). At identity temporal links the crossing factors have nonnegative operator spectrum by the exponential tensor series. They commute with simultaneous site rotations. Integrating \(u\) therefore composes their product with a commuting orthogonal projection. Conjugating by the magnetic half weight gives the asserted positive semidefinite operator. The projected kernel is separately site-gauge-invariant at the two ends, strictly positive and smooth. Its powers \(T^r,\ r\ge2\), are trace class by Hilbert–Schmidt composition.

Let \(k_s\) be the ordinary unit three-sphere heat kernel with respect to probability Haar. At positive \(s\) the seam may be represented by
\[
        B_s(x,y)=\int\prod_{e=(i,j)} k_s(x_e,w_i y_e w_j^{-1})\,dw .
\]
This kernel is positive by the heat equation maximum principle. As an operator it is free heat times the commuting site projection, so inserting it between copies of \(R\) preserves all the stated traces. At zero the seam may identify the two slices directly since \(R\) is projected. In what follows \(\mathbf1\) as a field means the identity on every link. Define
\[
 \begin{split}
      F_s(x)&=B_s(x,\mathbf1),\\
      c_s(x,y)&=\log B_s(x,y)-\log F_s(x)-\log F_s(y)
                                                    +\log B_s(\mathbf1,\mathbf1).
 \end{split}                                                       \tag{4}
\]
By symmetry of \(B_s\), this removes exactly the two separate boundary factors. On one open arm put the two weights \(F_s\) at its ends. Write \(\nu_s\) for the probability measure proportional to this weighted product of the \(r\) ordinary Wilson steps, \(J_s\) for its partition integral divided by \(B_s(\mathbf1,\mathbf1)\), and \(X,Y\) for its initial and final slices. For \(q\ge2\) this gives the exact representation
\[
    Z_q(s)=J_s^q\,\mathbb E_{\nu_s^{\otimes q}}
             \exp\left(\sum_{i=1}^q c_s(Y_i,X_{i+1})\right),
                    \qquad X_{q+1}=X_1 .                            \tag{5}
\]
The arms are independent under the reference in this formula. The two ends of a single arm are not assumed independent.

### 3. A connected expansion of the seam

For \(s\ge1\) put \(\eta=\kappa e^{-3s}\). The functions \(k_s-1\) and their derivatives of total order at most four in unit-speed great-circle parameters at the two arguments have absolute value at most \(\eta\). Indeed the degree \(\ell\) projection kernel has constant diagonal its dimension \((\ell+1)^2\), by homogeneity and probability normalization. Its absolute value is bounded by the same number by Cauchy–Schwarz. Its restriction along one great circle at each argument is a trigonometric polynomial of degree at most \(\ell\) in each parameter by the homogeneous harmonic polynomial representation. Each Fourier coefficient has the same bound, and taking up to four derivatives costs at most \(\ell^4\) per coefficient for \(\ell\ge1\). Summing with the heat weights \(e^{-\ell(\ell+2)s}\) gives the stated estimate. The spherical eigenvalues and multiplicities also follow by the polar Laplacian and the dimension difference of homogeneous polynomials of degrees \(\ell\) and \(\ell-2\), as in YM-R276. Left and right translations by site spins preserve the great circles.

Here and below take \(Q\le Q_*\), in particular \(s\ge1\). For a subset \(E\) of the spatial links oriented positively, form
\[
       L_E(z)=\int\prod_{e=(i,j)\in E}(1+z f_e)\,dw,\qquad
                   f_e=k_s(x_e,w_i y_e w_j^{-1})-1.
\]
The next bounds hold in the complex disk \(|z|\le(144\eta)^{-1}\), which contains \(z=1\) in its interior.

Expand by selected links. Every selection with a degree-one vertex vanishes after integration there. The other selections factor over connected components, by independence of the \(w_i\). Thus \(L_E\) is a sum over families of vertex-disjoint nonempty connected edge sets with no degree-one vertex, each component of size \(h\) contributing a weight of modulus at most \((|z|\eta)^h\). The spatial graph is simple and bipartite since \(n=4r\ge8\). Each component contains a cycle, so \(h\ge4\) and the number of vertices is at most \(h\). At most \(6^{2h}\) connected \(h\)-edge sets contain a prescribed vertex, by doubling edges and taking a closed Euler walk from that vertex.

Let \(L_E[A]\) restrict all selected links to vertices in \(A\). For \(i\in A\) the ratio \(L_E[A]/L_E[A\setminus\{i\}]\) lies within \(1/2\) of one. To prove this induct on \(|A|\) starting from the empty set with value one. Separate families by the component containing \(i\), if present. After deleting \(i\) its other vertices cost at most \(2^{h-1}\) in the ratio by induction. Thus the difference from one has modulus at most
\[
      \sum_{h\ge4}6^{2h}(|z|\eta)^h2^{h-1}
                   \le\sum_{h\ge4}(72|z|\eta)^h\le1/8 .
\]
This proves nonvanishing at every step, including for complex \(z\) in the indicated disk. Since \(144\eta=Q/(72\cdot2^{21})<1\), the disk includes \(z=1\) in its interior. At this value \(1/2\le k_s\le2\) on each link, so \(2^{-3V}\le F_s(x)\le2^{3V}\) directly by integration. With \(k=|E|\ge1\), deletion of at most \(2k\) incident vertices gives \(|L_E|\ge2^{-2k}\) and the analytic logarithm from zero satisfies \(|\log L_E|\le2k\), using the series of the log of each ratio. At \(z=1\) it is the real logarithm, since on the real segment from zero the factors are convex combinations of \(1\) and positive heat kernels.

Use independent great-circle parameters for each of the two link arguments on each edge. Every mixed derivative of \(L_E\) of total order at most four has modulus at most \(2^k\), since any prescribed link parameter differentiates only its own factor. Each derivative of the logarithm of order one through four is a sum of products of derivatives divided by powers of \(L_E\). The sum of the absolute integer coefficients is at most 100 by the product rule, with at most four factors of the type \((\partial^\alpha L_E)/L_E\) in each product. Hence \(2^{20k}\) bounds these derivatives and the logarithm itself in the disk. This estimate and Cauchy coefficient bounds also apply after differentiating the logarithm on the original real field arguments.

For \(j\ge1\) collect the degree \(j\) terms with exact edge support \(E\) by
\[
     \varphi_{E,j}(x,y)
          =[z^j]\sum_{B\subset E}(-1)^{|E|-|B|}\log L_B(z),          \tag{6}
\]
where the sum includes \(B=E\). The empty-set log is zero. By expansion at zero every term uses at most \(j\) distinct edges, and the alternating sum keeps exactly those using all of \(E\). Disconnected supports vanish by factorization of \(L_B\) over components of \(E\). A leaf also forces zero since integrating that vertex deletes its incident factor in every \(B\) containing that edge. Each surviving coefficient is separately gauge-invariant in \(x,y\) by changing the site spins in the defining integral. For fixed \(j\) and vertex \(i\), the sum over supports through \(i\) of the bounds on the coefficients, or on any prescribed derivative as above, is at most
\[
     \sum_{k=1}^{j} 36^k 2^{21k}(144\eta)^j
                         \le (72\cdot2^{21}\cdot144\eta)^j=Q^j .
\]
The same bound applies when for each support one takes the supremum over the choices of its differentiated links and directions. The series for \(\log B_s\) is the sum of (6) over all supports and degrees, by finite inclusion-exclusion at each degree followed by the absolutely convergent sum. In particular degrees \(j\ge n\) contribute at most \(8VQ^n\) in absolute value to the four-term difference in (4).

### 4. Two gains from the nonwinding part

Consider a surviving support of degree \(4\le j<n\) and choose a root vertex \(i\) in it. Independently in \(x\) and \(y\) use site rotations to put a spanning tree of the support at the identity. In the tree gauge each remaining oriented chord equals the holonomy of its simple fundamental cycle based at its tail. Its length is at most the number of vertices of the support, in turn at most its number of edges and hence at most \(j\). All such cycles lift to closed walks in the cubic lattice since a winding requires at least \(n\) steps.

Let \(\mathcal P(i,j)\) contain the three orientations of all elementary plaquettes whose bases lie in the periodic sup-norm box of radius \(3j\) about \(i\), and \(P_{i,j}(x)=\sum_{p\in\mathcal P(i,j)}p(x)\). To bound a lifted cycle, sort its steps by coordinate direction using at most \(j^2\) adjacent moves of perpendicular steps, then cancel the opposite steps in each coordinate. The sorted path cancels because the displacement in the lift is zero. Each swap changes the product by a translated or conjugated elementary face, possibly inverted. Its Euclidean quaternion distance from the original product is at most \(\sqrt{2P_{i,j}(x)}\). All intermediate paths have length at most \(j\) starting at a vertex within distance \(j\) of \(i\), so the stated box contains all required plaquettes, also after projection to the torus. The angular distance to identity is at most \(\pi/2\) times the Euclidean distance. Thus the sum of the geodesic lengths moving from the identity to all the tree-fixed chords is at most
\[
                             3 j^3\sqrt{P_{i,j}(x)} .
\]
A shortest arc can be chosen even at an antipode. No smooth choice as a function of the data is required.

Move all such chords along these arcs at constant speeds, using a common parameter \(u\in[0,1]\) on \(x\) and another \(v\in[0,1]\) on \(y\). For each \(v\), the first \(u\) derivative of \(\varphi_{E,j}\) vanishes at \(u=0\). Indeed simultaneous conjugation at all vertices in the \(x\) field preserves the coefficient with \(y\) fixed. The differential at the identity is an invariant linear form on a direct sum of adjoint representations, hence zero since each adjoint vector averages to zero. The same holds in \(v\) for each \(u\). The four-term difference of this coefficient in (4) is therefore the integral of
\[
                   (1-u)(1-v)\partial_u^2\partial_v^2\varphi_{E,j}
\]
over the unit square. In absolute value this is bounded by its fourth derivative bound in Section 3 times \(81 j^{12}P_{i,j}(x)P_{i,j}(y)\), by summing the speeds before taking the two squares. This argument uses separate conjugations. One simultaneous conjugation of the pair would not suffice.

Consequently there is a nonnegative matrix on the spatial plaquettes with
\[
 \begin{split}
 |c_s(x,y)|&\le 8V Q^n+\sum_{p,p'} M_{pp'}p(x)p'(y),\\
 M_{pp'}&=81\sum_{j=4}^{n-1}j^{12}Q^j
                  \sum_i\mathbf1_{\{p,p'\in\mathcal P(i,j)\}},\\
 \max_p\sum_{p'} M_{pp'}&\le C_1 Q^4,\qquad
 \max_{p'}\sum_p M_{pp'}\le C_1 Q^4 .                               \tag{7}
 \end{split}
\]
Indeed the bound through any root is \(Q^j\), a face admits at most \((7j)^3\) such roots for fixed \(j\), and each box has at most \(3(7j)^3\) faces. Repeated lifts or large boxes cause no increase in these upper bounds. The term \(8VQ^n\) also covers any large support that happens to be contractible.

### 5. Boundary prices under the tilted open law

For either end \(X\) of the arm and \(0\le z_p\le1/12\) we claim
\[
     \log\mathbb E_{\nu_s}\exp\left(\sum_p z_p p(X)\right)
                             \le C_2\epsilon\sum_p z_p .             \tag{8}
\]
For \(0\le t<1\) use \(p(X)\le2\). For \(t\ge1\) first bound the cost of dropping the entire magnetic weight at the specified end. Write \(U_j=\langle1,T^j1\rangle\) for the untilted open integral, with \(U_0=1\) and \(1\) now the constant unit vector. By the spectral probability law at that vector,
\[
               U_r/U_{r-1}\ge U_r^{1/r}.
\]
This is Hölder on the nonnegative spectrum.

On the open cylinder set the temporal links to identity by successive site rotations. For each fixed set of temporal links this change on the spatial variables preserves Haar, so there is no cost. Restrict all \(3V(r+1)\) spatial links to angular balls of radius \(t^{-1/2}\) about identity. Each ball has probability at least \(a_0 t^{-3/2}\) with \(a_0=8/(3\pi^3)\), by integrating \((2/\pi)\sin^2\theta\) and using \(\sin\theta\ge2\theta/\pi\) there. Each face has price at most \(8/t\) by the triangle inequality for four unit factors. There are \(6Vr\) faces counted with the endpoint half weights. Hence
\[
         U_r\ge e^{-48Vr}(a_0 t^{-3/2})^{3V(r+1)} .
\]
Conversely, after dropping the left magnetic weight and its neighboring magnetic half weight from the first step, integrating the left slice contributes exactly \(j(t)^{3V}\), where
\[
    j(t)=\frac2\pi\int_0^\pi e^{-t(1-\cos\theta)}\sin^2\theta\,d\theta
                                \le4t^{-3/2}.
\]
Use \(1-\cos\theta\ge2\theta^2/\pi^2,\ \sin^2\theta\le\theta^2\) and the Gaussian integral. The remaining steps give \(U_{r-1}\). The same comparison applies at the right end by reversing time.

Each \(F_s\) lies between \(2^{-3V}\) and \(2^{3V}\), by the one-link bound in Section 3 and \(Q\le Q_*\). For the tilted integral let \(Z_{\rm drop}\) delete just the selected magnetic endpoint term, and \(Z_{\rm full}\) denote its original value. The estimates above imply
\[
   \log\frac{Z_{\rm drop}}{Z_{\rm full}}
       \le V\left(18\log 2-6\log a_0+48+\frac{9\log t}{2r}\right).   \tag{9}
\]
In fact the ratio is at most \(2^{12V}j(t)^{3V}U_{r-1}/U_r\). Dropping the extra half weight was only for this upper bound. The factor \(t^{-9V/2}\) from the electric integral cancels the corresponding leading power in \(U_r^{1/r}\).

To distribute (9) among the requested faces, assign half of each selected-end magnetic coefficient \(t/2\) to each adjacent spatial cube, so the contribution per incident cube is \(t/4\). For a cube \(c\) put
\[
             \gamma_c=(2/t)\sum_{p\subset\partial c} z_p\in[0,1].
\]
Here \(\gamma_c\le1\) follows from the six prices with \(z_p\le1/12\) and \(t\ge1\), so all reduced crossing coefficients remain nonnegative. Reduce all its assigned coefficients by the fraction \(\gamma_c\). This gives relief at least \(z_p\) on every face since both incident cubes include it. All other terms, including both \(F_s\), remain unchanged. Let \(Z(\gamma)\) denote the resulting tilted integral with cube pattern \(\gamma\), and \(Z(h)\) its value at a constant pattern \(h\).

We verify the spatial repetition inequality
\[
                        Z(\gamma)\le \prod_c Z(\gamma_c)^{1/V}.      \tag{10}
\]
In this product each occurrence on the right means a constant pattern. Keep the site variables of (4) for **both** endpoint factors. Concretely, each \(F_s(x)\) introduces an independent Haar spin \(w_i\) at every boundary site and the product of link weights
\[
             k_s(x_{ij},w_i w_j^{-1})=k_s(w_i,x_{ij}w_j).
\]
The equality follows from bi-invariance and symmetry, in particular \(k_s(g,\mathbf1)=k_s(g^{-1},\mathbf1)\). Treat these spins as transforming by left site rotation. When slicing perpendicular to any spatial direction the state space in one plane comprises every transverse link of the open cylinder in that plane, including its ordinary time links, and both sets of boundary spins there. There is no spin at an interior time and no wrap in the ordinary time direction. The crossing links in the selected spatial direction include those at both time boundaries.

For one spatial slab with its crossing links set to identity, the transverse-link crossing kernels are \(e^{a_e(x_e\cdot y_e-1)}\) with nonnegative coefficients. This includes the links along ordinary time, using the temporal plaquettes in the slab. Each endpoint spin crossing supplies \(k_s(w_i,w'_i)\), a positive semidefinite kernel by its heat spectrum. These kernels form a tensor product commuting with simultaneous site rotations on the two planes. Restoring the crossing links and integrating them composes with the commuting site projection, since each link rotates the far plane variable at the corresponding vertex, including its spin if present. Internal magnetic and temporal terms and the spin interactions inside each plane give identical multipliers at the two ends of this slab. For a selected-end face in a plane the slab contributes exactly the portion of its coefficient assigned to the incident cube **in this slab**. The parallel face at the other end receives the identical portion. For a crossing face all incident cube portions already belong to this slab. Other internal terms can be split equally between adjacent slabs. Hence the slab operator is a positive semidefinite Hilbert–Schmidt operator, obtained by conjugating the projected kernel by the common internal multiplier. Multiplying around the spatial ring restores the original integral, even for nonuniform cube coefficients.

For the \(n\) slab operators Schatten Hölder bounds the trace of their product by the product of \(({\rm Tr}\,A_i^n)^{1/n}\), where \(A_i\) here denotes the \(i\)-th spatial slab. Each trace simply repeats that slab's pattern in the selected direction, with independent variables at each plane. Equivalently it replaces the selected cube coordinate by the fixed index \(i\) in the array \(\gamma\). The repetitions in the three spatial directions commute. Applying the inequality in all three directions therefore gives (10). This is the positive slab argument of YM-R171 and YM-R174 with the extra boundary spins retained explicitly.

Ordinary Hölder now bounds \(Z(h)/Z_{\rm full}\) by \((Z_{\rm drop}/Z_{\rm full})^h\), since only the selected end is changed at constant \(h\). By the relief comparison and \(\sum_c\gamma_c=(4/t)\sum_p z_p\), (9) and (10) prove (8) with \(C_2=400\). This proof makes no conditional estimate at a fixed neighboring slice.

### 6. Combining independent arms

Write \(Y(x,y)=\sum_{p,p'} M_{pp'}p(x)p'(y)\). For endpoints \(x,y\) drawn from **different independent arms** with the tilted law, the first application of (8) with \(y\) fixed gives
\[
 \begin{split}
 \mathbb E e^{2Y(x,y)}
  &\le\mathbb E_y
       \exp\left(2C_2\epsilon\sum_{p,p'} M_{pp'}p'(y)\right)\\
  &\le \exp\left(2C_2^2\epsilon^2\sum_{p,p'}M_{pp'}\right)
   \le \exp(6 C_1 C_2^2 V\epsilon^2 Q^4).
 \end{split}
\]
Indeed the first coefficients are at most \(4 C_1 Q^4\) since prices are at most two. The second coefficients are at most \(2C_2 C_1 Q^4\). Both are at most \(1/12\) by (3). In particular \(\mathbb E Y\le3 C_1 C_2^2 V\epsilon^2 Q^4\).

For even \(q\ge2\) in (5) divide the cyclic seams into odd and even sets. Within each set the seams use disjoint pairs of independent arms. This is true for \(q=2\) as well, with one seam per set. Apply Cauchy–Schwarz between the sets and use (7) for the upper bound. For the lower bound apply Jensen to the full cyclic expectation and use the bound on \(\mathbb E Y\). Together these give
\[
     \left|q^{-1}\log Z_q(s)-\log J_s\right|
                    \le E_s,\qquad
     E_s=8V Q^n+3 C_1 C_2^2 V\epsilon^2 Q^4 .                       \tag{11}
\]
Since \(Z_4(s)\le\|A_s\|_{\rm op}^2 Z_2(s)\), one concludes
\[
             \log N(s)\le2\log Z_2(s)-\log Z_4(s)\le8E_s .
\]
This proves (2). The cancellation of \(J_s\) is essential. A bound on each separate endpoint tilt by its maximum alone would not give the two powers of \(\epsilon\).

### 7. Finite testing by the heat time

The following bounds hold over the entire interval, including where the expansion of Section 3 is not available. For \(q=2,4,6\) and positive \(s\),
\[
    0\le -\frac1q\frac{d}{ds}\log Z_q(s)
        = \frac{{\rm Tr}(H A_s^q)}{Z_q(s)}
        \le V\min\left(27t^2,\frac9{2s}\right).                    \tag{12}
\]
The trace identity follows by differentiating both heat factors and cyclicity. The heat makes \(H A_s\) Hilbert–Schmidt, and positivity follows by expansion in the trial eigenbasis. Alternatively differentiate one of the \(q\) equal seams in the ring. The first derivative with a minus sign per seam is its mean negative log derivative. The projection may be omitted in these integrals, giving an ordinary product of link heat kernels.

For the first bound use the two-gradient identity of YM-R276 on one seam. In the frame given by left multiplication by \(e^{a E}\) with \(E\) a unit imaginary quaternion, simultaneous left translations of the two arguments imply
\[
               -\Delta_x k_s(x,y)=\sum_{a=1}^3 D_{x,a}D_{y,a} k_s(x,y)
\]
for an orthonormal frame. Integrate one derivative onto each incident Wilson step. This gives the sum over the \(3V\) links of the paired endpoint forces, meaning the dot products of the two step log gradients. Each force has norm at most \(3t\), since a temporal tangent contributes at most \(t\) and four magnetic faces contribute at most \(t/2\) each. Thus the whole sum has absolute value at most \(27Vt^2\). This bound extends down to zero since the Wilson kernels are smooth on compact products and the heat converges to the identity.

For the second bound use \(-\partial_s\log k_s(x,y)\le3/(2s)\) on a single sphere. Here is a direct proof. With \(y\) fixed, let \(f(s,x)=\log k_{s+\varepsilon}(x,y)\) for \(\varepsilon>0\). Then \(f_s=\Delta f+|\nabla f|^2\). Put \(G=-s\Delta f\). The identity
\(\Delta|\nabla f|^2=2|\nabla^2 f|^2+2\nabla f\cdot\nabla\Delta f+2{\rm Ric}(\nabla f,\nabla f)\)
follows by differentiating twice in a normal frame and commuting the last covariant derivatives. On the unit three-sphere \({\rm Ric}=2g\), so
\[
  (\partial_s-\Delta-2\nabla f\cdot\nabla)G
                  \le G/s-2G^2/(3s)
\]
by the trace bound on the Hessian. At a positive maximum on any closed time interval starting at zero the left side is nonnegative, using the left derivative at the upper endpoint. As \(G=0\) initially, this proves \(G\le3/2\). Now \(-s f_s\le G\), and \(\varepsilon\downarrow0\) gives the claimed bound. Summing over the link factors proves (12).

For a predetermined list let
\[
 L(s)=16V\int_0^s\min(27 t^2,9/(2u))\,du,\qquad
 g=\log\left(1+\frac{\delta(1-\delta)^2}{(1+\delta^2)^2}\right)
                                                    -\log(1+1/50)>0 .
\]
The variation of \(\log(1+C(s))\) between two times is bounded by their \(L\) increment, by (12) and \(2+6+2\cdot4=16\). For \(t>0\) take a mesh including both endpoints with \(L\) increments at most \(g/2\), using equal increments except possibly the last. Every crossing in (1) then gives a sampled \(\log(1+C)\) at least \(\log(1+1/50)+g/2\). This proves the announced grid size since the two integrands meet at \(u=1/(6t^2)\). At \(t=0\) the original transfer is already rank one.

There is an adaptive alternative with fewer locations if first derivatives can be evaluated, using the angular subdivision of YM-R278. Let \(F(s)=\log Z_2(s)\) and \(B=A_s/\sqrt{Z_2(s)}\) for this calculation only. In a trial eigenbasis, the entries of \(A_s\) are \(R_{ij}e^{-s(h_i+h_j)/2}\). Thus
\[
             F''(s)={\rm Var}(h_i+h_j)=4\|B'(s)\|_{\rm HS}^2,
\]
under the squared entries of \(B\) as probabilities. This is the second derivative along the diagonal of the two-parameter trace. The mixed derivative alone in YM-R276 is a different, potentially smaller quantity. Smoothness of \(R\) gives the derivative moments at zero. The angle to the closest unit rank-one orthogonal projection in the Hilbert–Schmidt sphere is
\(\theta(s)=\arccos\|B\|_{\rm op}=\arctan\sqrt{N(s)-1}\)
by the Rayleigh principle. Its variation on \([u,v]\) is bounded by the length of the normalized curve and hence by
\[
                     \tfrac12\sqrt{(v-u)(F'(v)-F'(u))}
\]
by Cauchy–Schwarz.

Choose \(\zeta>0\) to be the smaller of the two distances from \(\arctan\sqrt\delta\) to the endpoints of
\([\,\arctan\sqrt{9/400},\arctan\sqrt{11/400}\,]\).
Bisect until the product inside the square root is at most \(4\zeta^2\). If a resulting interval contains the crossing, its endpoints satisfy \(9/400\le N-1\le11/400\). The proof of (1) at these ratios gives \(C\ge (9/400)(1-11/400)^2/(1+(11/400)^2)^2>1/50\).

Start this subdivision on the interval up to \(1/(6t^2)\), then on successive doubling intervals, clipping each at \(b\). On an initial interval of length \(d\) with total derivative increment \(D'\), at depth \(j\) there are at most
\(\min(2^j,d D' 2^{-j}/(4\zeta^2))\)
splits since \(F'\) is increasing. The sum is \(O(1+\sqrt{dD'}/\zeta)\) by summing the two geometric bounds on opposite sides of their intersection. On every starting interval \(d D'\le9V\) by (12). Thus the total location count is \(O(1+\sqrt V[1+\log(1+b t^2)])\) with exact derivatives. This count does not make those derivative evaluations constant-precision measurements. The predetermined mesh needs no such derivative inputs.

## Not done / not checked

GAP: The missing estimate is a constant upper bound such as \(C(s)\le1/50\) at all the prescribed locations at one fixed physical multiplier on arbitrarily fine common native inputs. The proof controls the large-heat endpoint and exhibits a necessary trace witness if \(K_m\) fails. The heat enters only at the joins, but the ratio tests complete rings. Locality of the original Wilson interaction by itself has not been used to reduce that ratio to a bounded region. No occurrence of the finite seed, continuum construction or physical mass gap is proved.

## Resume here

Seek a spatially localized comparison for the cyclic interaction in (5) on the remaining heat interval. Retain the separate endpoint tilts in that comparison. Dropping them prior to the estimate would lose the cancellation underlying (11).
