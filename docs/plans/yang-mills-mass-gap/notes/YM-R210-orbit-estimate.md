# YM-R210 | Localizing the gauge-averaged observation score

## Result

For the invariant score of YM-R207, a convergent sum over growing spatial boxes works on a fixed interval of positive observation precisions. The estimates are averaged over the true Gaussian channel. No bound on the largest observed field is needed.

Write \(V\) for the spatial site count, \(\ell\ge16\) for the shortest spatial period, \(R_*=\lfloor\ell/4\rfloor\), and
\[
       A=\max_{p\ {\rm spatial\ at\ zero}}\|1-W_p\|_{L^4(\mu)},
       \qquad W_p=\operatorname{Re}U_p,\qquad z(u)=144\sqrt u.
\]
For \(0<U\le 288^{-2}\), every \(q\ge0\) and any Wilson coupling \(t\ge0\),
\[
 \begin{split}
     2I(Y;\Theta_U),\ \overline B_U(q)
       &\ \le\ \overline B_U(0)\\
       &\ \le\ C V\big[A^2 U^4+U z(U)^{2R_*}\big].
 \end{split}                                                        \tag{1}
\]
The second term allows paths reaching the periodic exterior. The bound (1) alone also covers the smaller even periods \(4\le\ell<16\) by YM-R207 (1), since \(R_*\le3\) there and \(U^4\le U z(U)^{2R_*}\). On the physical trajectory \(m=LM\), spatial periods \(2m\) and \(t\sim a\log M,\ a>0\), the plaquette bound gives \(A\le C/t\). In fact, for an absolute \(u_*>0\) and all sufficiently large physical boxes along the given trajectory,
\[
               \overline B_U(0)\asymp V U^4/t^2
                                  \qquad (0<U\le u_*).              \tag{2}
\]
The positive lower bound here concerns zero heat time only.

At positive heat time, or for prediction from \(Y\), the exact score can be replaced by a function of a list of contractible loops of length at most 14 in a box of radius \(C_0\log m\), at arbitrarily small inverse-polynomial error in the **total** test with \(C_0\) chosen according to the requested power. The posterior and heat operator in this assertion are still the original gauge-averaged ones. Section 7 specifies a sufficient estimate on the loop functions that is open.

## Labels

**conjectured**. Paper argument using the observation identities and plaquette estimate of YM-R207. The convergence here is in the spatial radius, with a finite-volume remainder. No uniform analytic expansion in all tilt coordinates, measurement or formal replay is claimed.

## Evidence

### 1. Channel, scores and local charts

Use the four-dimensional periodic fundamental \(SU(2)\) Wilson law \(\mu\) and the time-zero spatial slice \(X\) of YM-R207, with \(Y\) the opposite slice. The time period is even and at least eight. Let \(g\) be independent Haar site rotations at time zero, acting on a spatial representative \(x\) by
\((gx)_{vw}=g_v x_{vw}g_w^{-1}\). The observation is
\[
                \Theta_u=u gX+\sqrt u\,G
\]
with independent standard real Gaussian coordinates on the spatial links. Gauge symmetry gives the same observation law as in YM-R202. The posterior of the representative field, the score and its mean are
\[
 \begin{aligned}
 Z_\theta(x)&=\int e^{\theta\cdot gx}\,dg,
 & d\bar\mu_\theta&=\frac{Z_\theta(X)}{\mathbb E_\mu Z_\theta(X)}\,d\mu,\\
 b_\theta(x)&=\nabla_\theta\log Z_\theta(x),
 &a_\theta&=\mathbb E_{\bar\mu_\theta} b_\theta(X).
 \end{aligned}
\]
At each fixed precision use \(\mathbb E_\theta\) for the observation average. When averaging a function of the representative and the observation we may equivalently draw the representative from \(\mu\) first. In particular, conditional on \(X=x\) and the latent rotations, the observed four-vectors on distinct links are independent shifted Gaussians, each shift of length \(u\).

Let \(K_\theta\) be a measurable family of linear contractions on centered \(L^2(\bar\mu_\theta)\), allowing another Hilbert space as range. For a vector input apply the same map to each coordinate. Define
\[
  \mathcal D_U(K)=\int_0^U\mathbb E_\theta\sum_e
              \|K_\theta(b_{\theta,e}-a_{\theta,e})\|^2\,du .          \tag{3}
\]
The sum runs over \(3V\) spatial links and each norm sums four real components. The identity, the invariant posterior heat \(\bar P_q^\theta\) and conditional expectation given \(Y\) give \(\overline B_U(0),\overline B_U(q)\) and \(2I(Y;\Theta_U)\), respectively, by YM-R207 (9) and YM-R202 (1).

Fix an observed link \(e\), orienting its coordinate axis first. Use the box of vertices
\[
       Q_R=[-R,R+1]\times[-R,R]\times[-R,R]
\]
relative to its starting point, so the endpoints are \(0,(1,0,0)\). The edges \(E_R\) are those of the free box, with both ends inside. For \(R\le R_*\) the chart embeds with no extra periodic adjacencies. This holds even if a chart straddles a coordinate seam, by using a lift centered at the link. Let \(b_{e,R}\) be the same group mean of \((gx)_e\) as in \(b_{\theta,e}\), but using only the tilt factors on \(E_R\). Extra isolated site rotations integrate to one. All these score functions are invariant in \(x\) under site gauges by changes of variables in the group integrals. We suppress \(\theta\) on the local scores.

### 2. An active path estimate for differences of scores

Compare two group integrals, one with edge set \(E_R\) and one with a larger edge set (the next box or the full torus). The larger graph only adds edges with no endpoint strictly inside \(Q_R\). Use separate replicas of the rotations sampled from the two normalized laws. For each edge \(f\) common to both, put \(r_f=|\theta_f|\), \(h_f=\theta_f\cdot(gx)_f\), and split its Boltzmann factor in each replica as
\[
             e^{h_f}=e^{-2r_f}+\big(e^{h_f}-e^{-2r_f}\big).
                                                                    \tag{4}
\]
Call the second choice active. Both factors are nonnegative. Given the rotations, choices are independent on distinct edges and across copies. The conditional probability of activity in either copy is at most \(p_f=1-e^{-6r_f}\). Indeed the probability of inactivity in each copy is at least \(e^{-3r_f}\).

In the union of active edges, consider the components of the two endpoints of \(e\). Unless at least one reaches the vertex boundary of \(Q_R\), swap both components between replicas, including the factor choices on their internal edges. Swap a component only once if it contains both endpoints. All edges crossing the swapped set are inactive in both replicas and have constant factors. The outside factors are untouched, the Haar measure and the product density are preserved, and the two values of \((gx)_e\) are interchanged. This is an involution preserving the union graph and the event. Thus the integral of the score difference vanishes off the event of connection to the boundary.

Such a connection contains a simple path of at least \(R\) edges starting at one of the endpoints. Taking its first \(R\) edges, write
\[
       H_R(\theta)=\sum_\pi \prod_{f\in\pi}p_f
\]
over all such simple path prefixes inside \(Q_R\). There are at most \(2\cdot6^R\). The conditional activity bound and a union bound show that the difference has absolute vector norm at most \(2H_R\), uniformly over all background links. A bound on either replica's conditional law after fixing an exterior configuration is unnecessary.

For \(u\le1\) the conditional \(L^8\) norm of \(p_f\) is at most \(24\sqrt u\). This follows from \(p_f\le6r_f\), the shift length \(u\) and \(\mathbb E|G_f|^8=4\cdot6\cdot8\cdot10<3^8\). Independence along a simple path, uniformly in \(x,g\), now gives
\[
   \|H_R\|_{L^8(\Theta_u\mid x,g)}\le 2 z(u)^R,\qquad
   \|b_{\theta,e}-b_{e,R}\|_{L^8(\Theta_u\mid x,g)}
                                              \le4 z(u)^R .         \tag{5}
\]
The path count uses no independence of intersecting paths. In particular the last comparison already includes every configuration in the complement of the local chart, including winding connections.

### 3. Derivatives of a shell difference

To gain the factor from the Wilson action one needs a field-dependent comparison. Put \(\Delta_R=b_{e,R}-b_{e,R-1}\) for \(5\le R\le R_*\). Interpolate background links in \(E_R\) by \(x_f(v)=\exp(v a_f)\) with imaginary quaternions \(a_f\), \(0\le v\le1\). Write \(D=\max_f|a_f|\) and \(M_R=1+\sum_{f\in E_R}(1+r_f)\). We will use the pointwise bound
\[
     \left|\frac{d^2}{dv^2}\Delta_R(x(v))\right|
                              \le C D^2 M_R^2 H_{R-1}(\theta).        \tag{6}
\]
In fact the connection event in section 2 depends only on the choices of factors. The integral on its complement is identically zero along the interpolation. On the event, differentiate its marked integral with both normalizers retained. A link has \(|h_f'|\le r_f D,\ |h_f''|\le r_f D^2\). For an active factor at \(r_f>0\),
\[
        \frac{e^{h_f}}{e^{h_f}-e^{-2r_f}}\le\frac1{1-e^{-r_f}},
\]
so the absolute first and second derivatives divided by the factor are at most \(C(1+r_f)D\) and \(C(1+r_f)^2D^2\). At zero tilt the active term vanishes identically. This is the reason for the smaller constant in (4). The same bounds hold for ordinary link factors, and inactive factors are fixed. Products and their normalizers therefore have relative derivative bounds \(C D M_R\) and \(C D^2 M_R^2\), also for the reciprocal normalizers by differentiation. The two endpoint observables have norm one and derivatives bounded by \(D,D^2\). Thus the differentiated integral is bounded by \(C D^2 M_R^2\) times the original event probability, proving (6).

Each local score is invariant under simultaneous conjugation of all background links with \(\theta\) held fixed. Indeed replacing \(x_{vw}\) by \(c x_{vw}c^{-1}\) is absorbed by changing every integration variable \(g_v\) to \(g_v c\). This preserves the group measure and includes the marked observable as well as the exponent. Its first derivative at the all-identity field vanishes since a linear functional of the imaginary link tangents invariant under every simultaneous rotation is zero, as seen by averaging the tangents. Write \(\mathbf1\) for the all-identity field. Taylor's formula in \(v\) consequently bounds
\[
             |\Delta_R(x(1))-\Delta_R(\mathbf1)|
                            \le C D^2 M_R^2 H_{R-1}(\theta).          \tag{7}
\]

### 4. Flattening a free box and treating the first shell

In each \(Q_R\) choose the tree whose path from the lowest corner increases coordinates in the order \(1,2,3\). Gauge its links to identity. Every other transformed link is a loop product along the tree to its start, the link, and back along the tree. To reduce this word, move the last forward step into sorted order across at most \(2(2R+1)\) steps in higher coordinates. Each exchange is a plaquette insertion up to conjugation or inversion, all in the box. The sorted path cancels with the return. For a principal logarithm \(a_f\) of the transformed link, the triangle inequality and the sphere arc-to-chord bound give
\[
                 |a_f|\le\tfrac\pi2\sum_{p\ {\rm exchanged}}
                                          \sqrt{2(1-W_p)}.
\]
A choice at the antipode makes no difference to the norm. There are at most \(C R^3\) links. In particular, with \(D_R\) the maximum of these log norms,
\[
               \|D_R^2\|_{L^4(\mu)}
                    \le C R^{11/4} A .                              \tag{8}
\]
Indeed each log has \(L^8\) norm at most \(C R\sqrt A\) and the eighth power of the maximum is bounded by the sum of eighth powers. No joint distribution estimate on the plaquettes is needed.

Gauge invariance permits using this representative simultaneously in both terms of \(\Delta_R\), even though the smaller box can have a different preferred tree. By (5), conditional Hölder and \(\|M_R\|_{L^{16}(\Theta_u\mid x,g)}\le C R^3\), (7)–(8) give
\[
 \|\Delta_R(X)-\Delta_R(\mathbf1)\|_4
                   \le C A R^{10} z(u)^{R-1}.                      \tag{9}
\]
Here and below unsubscripted joint probability norms use the original representative and the actual randomized observation. Equivalently, first draw \(\theta\) and then the field from \(\bar\mu_\theta\). The uniform conditional moment estimates apply even though the tree representative depends on the true field.

For the base box \(Q_4\), set
\[
       L_e(\theta,x)=\frac1{64}\sum_{p\ni e}W_p(x)\,
           T_{p,e}\!\left(\bigotimes_{f\in p,\ f\ne e}\theta_f\right),
\]
where \(T_p\) is the real multilinear tensor of the oriented plaquette and \(T_{p,e}\) leaves the \(e\) index uncontracted. There are four incident spatial plaquettes. The finite tilt expansion of YM-R207 (3) applies on this free graph. With one occurrence of \(e\) fixed, the derivatives of the log orbit integral through total degree four vanish for disconnected edge lists or for odd incidence at a vertex, by independence and site center symmetry. Repetitions on a forest have no field dependence by tree gauging. The remaining lists use the four distinct edges of a plaquette. The Haar tensor projection is onto the line of \(T_p\) by fixing three tree edges and using conjugation invariance of the fourth. The squared norm of \(T_p\) is \(64\) because each choice of three quaternion basis entries leaves one nonzero coefficient of modulus one. This gives \(L_e\) as the entire field-dependent cubic term.

In this base box the comparison with the identity field extends to the fourth-order remainder.
\[
 \begin{split}
 \|b_{e,4}(X)-b_{e,4}(\mathbf1)\|_4 &\le C A u^{3/2},\\
 \|b_{e,4}(X)-b_{e,4}(\mathbf1)
                 -L_e(\theta,X)+L_e(\theta,\mathbf1)\|_4
                                 &\le C A u^2 .                     \tag{10}
 \end{split}
\]
To prove the second bound, use the same tree interpolation. The centered difference vanishes at \(v=0\), as does the derivative by conjugation. The second \(v\)-derivative of the score minus its Taylor polynomial through cubic order is bounded by
\(C D_4^2(1+|\theta_{E_4}|)^2|\theta_{E_4}|^4\).
Indeed a tilt derivative of the score is a linear combination of products of normalized moments of bounded rotated coordinates. Up through four such derivatives there are only finitely many terms in this fixed box. Two field derivatives of each product, including the normalizing factors, cost at most \(C D_4^2(1+|\theta_{E_4}|)^2\) by the ordinary-factor estimates in section 3. Apply Taylor's formula in the tilt to this second field derivative. Integrate in \(v\), then use (8) and the conditional Gaussian moments as before. The cubic difference is bounded in joint \(L^4\) by \(C A u^{3/2}\) directly from the plaquette prices and conditional moments, proving the first line.

### 5. Summing the expansion and accounting for windings

A hat denotes centering under \(\bar\mu_\theta\) at the given observation. For each \(4\le R\le R_*\),
\[
     \widehat b_{\theta,e}
         =\widehat b_{e,4}+\sum_{r=5}^{R}\widehat\Delta_r
                       +\widehat{(b_{\theta,e}-b_{e,R})}.            \tag{11}
\]
Centering removes all identity-field terms in (9)–(10). In joint \(L^2\) it is a contraction, and in joint \(L^4\) it has norm at most two by conditional Jensen. The last term in (11) costs at most \(8z(u)^R\) in either norm by (5). Since \(z(u)\le1/2\), the shell bounds are summable independently of the box. Specifically,
\[
 \begin{aligned}
       \|\widehat b_{\theta,e}\|_4
             &\le C\big[A u^{3/2}+z(u)^{R_*}\big],\\
       \|\widehat b_{\theta,e}-\widehat L_e\|_4
             &\le C\big[A u^2+z(u)^{R_*}\big].
 \end{aligned}                                                      \tag{12}
\]
We used \(\sum_{r\ge5}r^{10}z^{r-1}\le C z^4\). Squaring the first bound, summing and integrating proves (1). For the second, if \(\mathcal D_U^{\rm cub}(K)\) uses just \(\widehat L_e\) in (3), then
\[
       \big|\sqrt{\mathcal D_U(K)}-\sqrt{\mathcal D_U^{\rm cub}(K)}\big|
           \le C\sqrt V\big[A U^{5/2}+\sqrt U\,z(U)^{R_*}\big].       \tag{13}
\]
This is an absolute estimate with a volume-independent constant and the full cost of the \(3V\) links. The observation, centering and contraction on the right-hand comparison still use the actual posterior. On physical boxes the right side is \(o(1)\) up to \(U=o(t^{2/5}m^{-3/5})\). On that longer interval one would still have to bound the cubic test.

No claim about torus holonomies entered (8). Beyond the last embedded chart one uses (5), with all paths in the common graph counted before they reach its boundary. There is a reason to allow a separate term. Consider the all-identity field and another obtained by flipping a center seam. They have identical plaquettes. Along one simple straight winding of length \(l\) crossing the seam, take one edge \(e\) unobserved in the tilt, put tilt \(\varepsilon\) in the real coordinate of every other edge of that winding and set the rest to zero. In the real component of \(b_{\theta,e}\) the coefficient of \(\varepsilon^{l-1}\) is the real winding divided by \(4^{l-1}\). Indeed only a list containing the entire cycle can depend on its holonomy, and with one occurrence of \(e\) the vertex parities force one occurrence of every other edge at this order. The same Haar projection as in section 4 has tensor squared norm \(4^{l-1}\), and the all-real coefficient is one. Thus a pointwise estimate solely in terms of plaquette prices on the torus would miss actual field dependence. This example gives no lower bound on the physical probability of any prescribed background.

### 6. The zero-heat size on physical boxes

For \(t\ge1\) with \((\log t)/m\) bounded, the one-face exponential moment of YM-R207 section 3 gives \(A\le C/t\). Indeed \(y^4\le C e^{y/2}\) for \(y\ge0\). Along the stated physical trajectory we may eventually take the common bound \((\log t)/m\le1\). This proves the required estimate on \(A\) with an absolute constant.

We show that the centered cubic term has joint \(L^2\) norm at least \(c\,u^{3/2}/(1+t)\). Given the tilt and every other link of the **four-dimensional** representative field except \(x_e\), write \(W_p=x_e\cdot d_p\) for each incident plaquette, with \(d_p\) a unit four-vector determined by the other links. Therefore
\[
    L_e(\theta,x)=D_e x_e,\qquad
    D_e=\frac1{64}\sum_{p\ni e}
         T_{p,e}\!\left(\bigotimes_{f\in p,\ f\ne e}\theta_f\right)d_p^* .
\]
The conditional density of \(x_e\) is an ordinary Wilson link tilt of strength at most \(6t\), multiplied by \(Z_\theta(x)\) and renormalized. The ratio of the largest to the smallest value of this extra factor along \(x_e\) is at most \(e^{2r_e}\), by pointwise comparison in the group integral. Thus by minimizing mean square over constants,
\[
        \operatorname{Cov}(x_e\mid\theta,\text{other links})
                  \succeq c e^{-2r_e}(1+t)^{-2}I_4 .                \tag{14}
\]
To check the ordinary link estimate, at strength \(a\le2\) use bounded density ratios to Haar. At \(a>2\), orient the first coordinate \(v\) along the tilt. The density of \(w=a(1-v)\) is proportional on \([0,2a]\) to \(e^{-w}\sqrt{w(2-w/a)}\), by the sphere area formula. Its normalizer is bounded above, and each of \([1/4,1/2]\) and \([1,3/2]\) has probability bounded below. Hence \(\operatorname{Var}v\ge c/a^2\) by taking two independent draws, and each perpendicular variance is \(\mathbb E(1-v^2)/3\ge c/a\). Symmetry removes cross terms. This proves (14).

Now compute an expectation under the full representative and noise law, conditioning on the representative and the latent rotations. The factor \(e^{-2r_e}\) is independent of the other observed links and has expectation bounded below for \(u\le1\), for example by restricting \(|G_e|\le1\). The part of \(D_e\) cubic in the centered Gaussians replaces each of its three tilt factors by \(\sqrt u\,G_f\). Those three links are distinct, so this part is orthogonal to all terms of smaller total degree. The contributions for distinct plaquettes are orthogonal as well, since there is a complementary edge occurring only once. The sum of the expected squared Frobenius norms of just the cubic-in-Gaussian parts equals
\[
                    \frac{4\cdot64}{64^2}\,u^3=\frac{u^3}{16}.
\]
Here \(|d_p|=1\) and the covariance on each of the three four-vectors is the identity before scaling. Using (14) and the fact that conditioning on more variables can only reduce mean square prediction error,
\[
     \|\widehat L_e\|_2^2
        \ge \frac{c}{(1+t)^2}\,
                 \mathbb E\big[e^{-2r_e}\|D_e\|_{\rm F}^2\big]
        \ge \frac{c' u^3}{(1+t)^2}.                                \tag{15}
\]
The first inequality conditions further on the other links, while the last one evaluates the resulting expectation using the forward channel. It does not assume independent noises under a fixed posterior.

On physical boxes the second line of (12) is at most half the lower bound on the norm from (15) for \(0<u\le u_*\), taking \(u_*>0\) sufficiently small and then the box sufficiently large. Indeed \(A u^2\) relative to \(u^{3/2}/(1+t)\) is \(O(\sqrt u)\), and the relative winding term is bounded by
\[
              144^3(1+t) z(u_*)^{R_*-3}\longrightarrow0 .
\]
The same uniform bound absorbs that term in the upper estimate. The triangle inequality gives \(\|\widehat b_{\theta,e}\|_2\asymp u^{3/2}/t\) in joint probability norm. Sum the squares and integrate to prove (2).

### 7. A short-loop test at positive heat time or for prediction

Let \(\mathcal D_U^{[R]}(K)\) use \(\widehat b_{e,R}\) in place of the full centered score in (3), separately around each link. Equation (5) gives
\[
       \left|\sqrt{\mathcal D_U(K)}-\sqrt{\mathcal D_U^{[R]}(K)}\right|
                             \le C\sqrt{VU}\,z(U)^R .                \tag{16}
\]
At physical sizes and fixed \(U\le288^{-2}\), \(R=\lceil C_0\log m\rceil\le R_*\) eventually. As \(z(U)\le1/2\), choosing \(C_0\) sufficiently large gives a root error at most \(O(m^{-b})\) for any specified \(b>0\). The same is possible for the squared totals, since both roots are at most \(\sqrt{3VU}\) by contraction and boundedness of the vector score on each link.

For each fixed \(\theta\) the free-box score is a function of the gauge orbit of the links in \(Q_R\). Here is a short-loop description on a full-measure set, using the construction of YM-R191 sections 3–4. At every vertex choose two inward plaquettes in planes \(12,13\) using directions available in the box. Their imaginary parts are noncollinear almost surely, by conditioning under Haar on all but one separate edge of each plaquette and using absolute continuity. Their quaternions \(p_x,q_x\) define an oriented frame by orthonormalizing the two vectors and taking the cross product. The real parts of \(p_x,q_x,p_xq_x\) determine both vectors in this frame since \(\operatorname{Im}p\cdot\operatorname{Im}q=\operatorname{Re}p\operatorname{Re}q-\operatorname{Re}(pq)\). The three imaginary parts including that of the product form a basis. For each link \(f=xy\) add the six real parts
\[
      \operatorname{Re}(a X_f b X_f^{-1}),\qquad
       a\in\{p_x,q_x,p_xq_x\},\quad b\in\{p_y,q_y\}.
\]
They recover both transported vectors by their dot products with this basis, hence the adjoint link in the two frames. Choose measurable quaternion lifts of all the recovered rotations. **Also include \(\operatorname{Re}U_p\) for every elementary face of the free box**, in all three planes, in the recorded list. This adds \(O(R^3)\) loops of length four. The face values are nonzero almost surely. Compare them to the corresponding oriented products of the chosen lifts to determine the required products of the missing central signs. Using only the two planes chosen for the frames would leave the third plane unchecked. Two solutions differ by a closed sign cochain, a vertex gauge since the entire cubical box is contractible. One can choose the first consistent sign assignment in a finite ordering. This recovers the gauge orbit. There are \(O(R^3)\) real traces in the list and each is a contractible walk of length at most 14. No winding signs occur in this local reconstruction. It is the uncentered score at a fixed observation that only uses the local data. Centering still uses the full posterior.

For one quantitative sufficient condition, write \(\mathcal L_{e,r}\) for the sigma field generated by this list in \(Q_r\) around \(e\). It also determines smaller-box scores since the recovered larger orbit restricts to a smaller orbit. Define
\[
 \begin{aligned}
 \eta_{e,r}(\theta)&=
       \|K_\theta|_{L^2_0(\mathcal L_{e,r},\bar\mu_\theta)}\|,\qquad
 \delta_r=\left[\frac1{3VU}\int_0^U
            \sum_e\mathbb E_\theta\eta_{e,r}(\theta)^4\,du\right]^{1/4}.
 \end{aligned}
\]
The subscript zero denotes centering. The supremum can use a countable collection of polynomials with rational coefficients in the loop values, centered and normalized when the denominator is positive, by density on their compact range. This also gives measurability for the heat and prediction operators. For \(4\le R\le R_*\),
\[
 \sqrt{\mathcal D_U(K)}
   \le C\sqrt V\, A U^2
                \sum_{r=4}^R r^{10} z(U)^{r-4}\delta_r
                 +C\sqrt{VU}\,z(U)^R .                            \tag{17}
\]
Indeed use (11) in the direct-sum norm. At each radius the output norm at fixed \(\theta\) is at most \(\eta_{e,r}\) times the centered local input norm. Apply Cauchy–Schwarz to their squared product in the normalized joint average over \(u,e,\theta\). The fourth moment of the local input norm is bounded by the joint fourth moment of the centered input by Jensen. By (9)–(10) its fourth root is at most \(C A r^{10} U^{3/2} z(U)^{r-4}\), with the base case included. The last term uses (5) and contractivity.

For example, at a physical heat time \(q\), a bound
\[
              \delta_r\le C(1+r)^b t (tq)^{-3/4}\sqrt{d(tq/M^2)}
\]
through \(R=\lceil C_0\log m\rceil\), with common finite \(b,C\) and bounded \(d\) tending to zero, would give the desired profile on this low-precision interval up to an arbitrarily small inverse-polynomial root error. The series in (17) absorbs the polynomial in \(r\). This condition concerns a whole local function space and may be stronger than the selected score test (16).

## Not done / not checked

GAP: (2) shows that using only the size of the source at zero heat time still gives the vanishing absolute window \(U=o(\sqrt t\,m^{-3/4})\) of YM-R207. The new comparison is valid up to a fixed positive precision, but its upper bound need not be small there. The lower bound is not a lower bound on the heat variance at a positive time or on prediction from the opposite slice. No smallness estimate for the loop test or for the intermediate precisions beyond this interval has been proved. The physical seed and mass gap remain open.

## Resume here

Study the actual functions in (16) or a sufficient bound in (17). The cutoff confines their inputs to short contractible loops in boxes of logarithmic radius. The posterior and the propagation of these observables still involve the full lattice.
