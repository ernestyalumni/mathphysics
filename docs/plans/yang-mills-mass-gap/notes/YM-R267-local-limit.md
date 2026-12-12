# YM-R267 | Local Gaussian curvature and a fixed-radius obstruction for the Wilson slice score

## Result

Consider the ordinary fundamental \(SU(2)\) Wilson law of YM-R161b on periods \(m,2m,2m,2m\), with \(m\) even. Take **both** \(t\to\infty\) and \(m\to\infty\), with no further relation. Let \(\mu\) be the time-zero spatial marginal and let \(p\) be its positive smooth density with respect to spatial product probability Haar. For a fixed spatial link \(e\) starting at the origin and a unit imaginary quaternion \(a\), use the derivative \(L_{e,a}\) along \(x_e\mapsto e^{s a}x_e\). Set
\[
                 b_{e,a}(x)=\tfrac12 L_{e,a}\log p(x).
\]
For any fixed finite spatial site box containing \(e\), write \(X_R\) for all its internal spatial links. There is a constant \(c_R>0\) such that
\[
  \boxed{\quad
      \liminf_{t,m\to\infty}\ \frac1t
           \inf_F \mathbb E\big|b_{e,a}(X)-F(X_R)\big|^2
                    \ge c_R .
  \quad}                                                           \tag{1}
\]
The predictors are arbitrary measurable real functions and may be different at every input. They need not be linear, equivariant or uniformly bounded. In particular the error of a vector predictor of \(\tfrac12\nabla\log p\) with each link component restricted to a fixed-radius neighborhood is at least a positive constant times \(tV\) for all sufficiently large inputs, with \(V=(2m)^3\). If the neighborhood of each component lies in a translate of the same box rooted at the start of its link, spatial translation invariance gives an eventual bound \((c_R/2)tV\), summing just one fixed direction and color over the \(V\) translates once \(t,m\ge N(R)\).

The proof includes a fixed-lattice local limit. Transport each of finitely many plaquettes to one root along fixed paths. Their imaginary quaternion parts multiplied by \(\sqrt t\) converge jointly to centered Gaussian lattice curls with the orthogonal curl projection as covariance, independently in the three colors. A separate compactness argument is needed for (1), since weak convergence alone does not control nonlinear conditional prediction. This is a statement about fixed lattice neighborhoods. It gives no bound for the physical-width transfer spectrum.

## Labels

**conjectured**. Paper argument with a parallel Codex derivation for independent review. The inputs are the pointwise first action estimate in YM-R161b (1), with the reading YM-R161r, and the single-face case of the cell comparison YM-R174 (1). They are used below at the original Wilson parameters. The argument does not rely on pointwise control of the heat capacity or on measurements. No formal replay, continuum limit or mass-gap claim.

## Evidence

### 1. A common frame on fixed patches

Write \(W=mV,\ c_p=1-\operatorname{Re}U_p=|U_p-1|^2/2\), \(S=\sum_p c_p\), with each positive face counted once. The law has density proportional to \(e^{-tS}\). Use the unit quaternion representation, so that \(\operatorname{Re}\) is the normalized real trace. We need
\[
 \frac{t}{W}\mathbb E S\longrightarrow\frac92,\qquad
                   \sup_p \mathbb E e^{t c_p/2}\le2^{20}             \tag{2}
\]
for all sufficiently large \(t,m\) in the second bound. The first is the first assertion of YM-R161b (1). Apply it with lower endpoint \(T=t/2\) and period \(b=m\). Since \(\min(m,\lfloor (t/2)^{1/12}\rfloor)\to\infty\), the uniform error in the action per site times the coupling is eventually at most \(1/2\). This gives \(\mathbb E_v S\le5W/v\) uniformly on \(t/2\le v\le t\) for sufficiently large inputs. Integrating the derivative of the log partition gives \(\log[Z(t/2)/Z(t)]\le5W\log2\). Use YM-R174 (1) with one marked face, at most four incident cells, to get the second assertion of (2). In particular all fixed moments of \(\sqrt t\,|U_p-1|\) are bounded uniformly. The first-action limit applies at the given coupling without averaging.

Use the integer lattice \(\mathbb Z^4\) to specify fixed finite lists of sites, links, faces and paths. Every such list and its chosen finite fillings embed in the periodic box for all sufficiently large \(m\). Take fixed finite paths from the origin to each vertex in this lattice, the empty path at the origin, and spatial paths to the vertices at time zero. Denote their ordered transports by \(g_v\). The paths to the vertices of the box in (1) will be paths in one rooted spatial spanning tree there. Nothing requires choosing a globally small gauge on the torus.

For a link \(e=(v,w)\) and a face \(p\) based at \(u\), define
\[
        \widehat U_e=g_v U_e g_w^{-1},\quad
        \widehat U_p=g_u U_p g_u^{-1},\quad
        F_t(p)=\sqrt t\,\operatorname{Im}\widehat U_p\in\mathbb R^3 .
\]
The hats here denote transport to the common root. Each \(\widehat U_e\) is the holonomy of a fixed closed path. Its distance from one is \(O(t^{-1/2})\) in every fixed \(L^s,\ 1\le s<\infty\). In fact a finite closed lattice word can be reduced to the empty word by finitely many interchanges of adjacent perpendicular steps and cancellations. An interchange costs at most the chord distance of the corresponding face from one by bi-invariance. Apply (2) and the triangle inequality. Constants may depend on the chosen path. In particular they do not control paths whose length grows with the box.

Site rotations fixing the root leave all the hatted variables unchanged. A rotation at the root conjugates all of them together. Changing a fixed transport path gives a multiplier differing from one by \(O(t^{-1/2})\) in fixed moments, which changes the transported \(F_t(p)\) by \(o(1)\) in fixed moments. Here one uses the moment bounds of (2) again. This comparison preserves the common color frame. Independent choices of unrelated color rotations at the individual faces would change the argument.

### 2. Integration by parts in the linearized curl directions

Write \(d\) for the oriented link-to-face incidence matrix on \(\mathbb Z^4\), acting on three real components. Thus
\[
        (dz)_{ij}(v)=z_i(v)+z_j(v+\widehat i)
                            -z_i(v+\widehat j)-z_j(v)
                         \quad (i<j).
\]
The symbols \(\widehat i,\widehat j\) in lattice arguments denote unit coordinate displacements. Let \(F\) be any subsequential joint limit of the field \(F_t\) on fixed finite sets. One obtains a consistent limit on the countable lattice after subsequence extraction by tightness from (2). Products of any fixed finite degree have uniformly integrable bounds.

For a link \(e=(v,w)\) and a unit color vector \(a\), let \(D\) be the vector field that left multiplies \(U_e\) infinitesimally by \(g_v^{-1}a g_v\), with every other link held fixed. Its Haar divergence is bounded by a constant depending on the chosen path, even if that path uses \(e\). Indeed it is a linear combination of three constant-frame Haar derivatives with smooth coefficients given by finite products of unit quaternions. Let \(z\) be the link field supported at \(e\) with value \(a\). For fixed faces and in every fixed finite moment norm,
\[
          t^{-1/2}D F_t(p)=(dz)(p)+O(t^{-1/2}),\qquad
   \sqrt t\,D S=\sum_p (dz)(p)\cdot F_t(p)+O(t^{-1/2}).              \tag{3}
\]
For the first equality the derivative of the conjugating transport of a face is a commutator with \(\widehat U_p\), bounded by a constant times \(|\widehat U_p-1|\). The direct derivative in the face product in the common frame inserts \(a\) at a forward occurrence and \(-a\) at a reversed occurrence, up to factors of hatted links differing from one by \(O(t^{-1/2})\). This gives the stated incidence sign. For the second equality differentiate \(c_p=|\widehat U_p-1|^2/2\). The real component of \(\sqrt t(\widehat U_p-1)\) is \(-\sqrt t\,c_p=O(t^{-1/2})\). The other components give (3) by Hölder. Only the actual faces incident to the varied link contribute to the action derivative, since conjugation leaves the price fixed.

For smooth functions \(\varphi\) of finitely many face coordinates with polynomially bounded value and first derivatives, integrate \(D\varphi(F_t)\) against the Wilson law and divide by \(\sqrt t\). The divergence term is \(o(1)\). Passing to the limit and using linearity in the variations gives
\[
       \mathbb E\,\partial_h\varphi(F)
               =\mathbb E[\varphi(F)\langle F,h\rangle],
              \qquad h=dz,\quad z\text{ of finite support}.         \tag{4}
\]
Here the pairing on the right is a finite sum. The formula also holds for complex exponentials by its real and imaginary parts.

For such \(h\), the variable \(\langle F,h\rangle\) is a centered Gaussian of variance \(\|h\|_{\ell^2}^2\). Indeed apply (4) to its characteristic function to obtain the differential equation \(\phi'(s)=-s\|h\|^2\phi(s)\), \(\phi(0)=1\). All these variables are jointly Gaussian by taking finite linear combinations. Also
\[
               \mathbb E F_i\langle F,h\rangle=h_i                 \tag{5}
\]
for every scalar face and color index \(i\), by a coordinate test. Let \(\mathcal H\) be the closure of the finite curls in the Hilbert space of square-summable face fields, and \(\Pi\) the orthogonal projection onto it. The linear map \(h\mapsto\langle F,h\rangle\) extends by isometry to centered Gaussian variables \(Z_h\) for \(h\in\mathcal H\). No square summability of \(F\) itself is required. For each index \(i\), (5) gives
\[
              \mathbb E |F_i-Z_{\Pi\delta_i}|^2
                 =\mathbb E |F_i|^2-\|\Pi\delta_i\|^2\ge0,          \tag{6}
\]
where \(\delta_i\) is the unit coordinate vector.

### 3. The local energy determines the missing directions

Use normalized Fourier measure on \([-\pi,\pi]^4\). The symbol of \(d\) in one color is exterior multiplication by \(s=(e^{ik_j}-1)_j\). For \(s\ne0\) its range has dimension three, and the projection is
\[
                      \Pi(k)=d(k)d(k)^*/|s|^2 .
\]
Indeed \(d(k)^*d(k)=|s|^2 I-ss^*\) on the link space. The projection onto the closure of the range acts by this multiplier. This follows also by identifying the orthogonal complement with the kernel of the adjoint multiplier, since finitely supported links are dense and \(d\) is bounded. The single Fourier point \(s=0\) has measure zero. Thus at any site \(v\), summing \(\|\Pi\delta_i\|^2\) over the six based faces and all three colors gives nine.

At that same site, \(|F_t(p)|^2=2t c_p-t c_p^2\). By translation invariance of the prices and (2),
\[
          \sum_{p\text{ based at }v}\mathbb E |F(p)|^2
                              =\lim\frac{2t}{W}\mathbb E S=9 .
\]
Here \(t\mathbb E c_p^2=O(1/t)\) and the fixed moment bounds permit passage to the limit. Thus every individual nonnegative difference in (6) vanishes. This removes any possible residual component orthogonal to the finite curls, including a random constant background. We have proved the asserted Gaussian limit with covariance \(\Pi\), which is block diagonal in the three colors. Since it holds for every subsequential limit, the convergence holds along the given inputs. Neither a choice of a zero mode on a finite torus nor a small bound on the global holonomies was used.

### 4. A spatial test invisible to a fixed patch at Gaussian order

On time zero choose a real finitely supported spatial face cochain \(h\) in the color \(a\). Write \(d_s\) for the three-dimensional spatial incidence matrix and \(u=d_s^*h\). For a second such cochain \(h'\) put \(u'=d_s^*h'\). Define \(F(h)\) as the finite pairing with the limiting spatial faces. The covariance is
\[
 \mathbb E F(h)F(h')=
     \int_{[-\pi,\pi]^3}
       \frac{\widehat u(k)^*\,\widehat u'(k)}
            {\sqrt{\kappa(k)(\kappa(k)+4)}}\frac{dk}{(2\pi)^3},
        \qquad \kappa(k)=\sum_{j=1}^3 |e^{ik_j}-1|^2 .             \tag{7}
\]
Hats on cochains in this section denote Fourier transform. In the four-dimensional formula the adjoint on spatial faces at time zero gives a spatial vector independent of the temporal frequency, with zero time component. Integrating \((\kappa+2-2\cos\theta)^{-1}\) against \(d\theta/(2\pi)\) gives the displayed factor for \(\kappa>0\), by the substitution \(\tan(\theta/2)\). This singularity is integrable and \(\widehat u(0)=0\).

All paths used to define the spatial test and the following chords lie in time zero, including any paths outside the patch. For the local spatial tree of Section 1 write \(Z_t\) for the finite vector of all three components of the scaled logarithms \(\sqrt t\log \widehat U_j\) of the nontree internal links \(j\) of the patch. Use the shortest logarithm off the Haar-null cut locus. Each such chord is a fixed rooted loop. Sorting its word by elementary interchanges as in Section 1 writes it as a product of transported face words or their inverses. Each transported word can use its own fixed path in this identity. Multiplying the factors to first order and using the path comparison in Section 1 gives
\[
               (Z_t)_{j,\alpha}=F_t(h_{j,\alpha})+o_{L^2}(1)      \tag{8}
\]
for some fixed finite spatial face combination in the indicated color. Indeed the products of two deviations cost \(O(1/t)\) in second norm before scaling. Near one the log differs from the imaginary part by \(O(|U-1|^2)\). Away from that neighborhood use \(|\log U|\le(\pi/2)|U-1|\) and the higher moment bounds on the chord. This also bounds all fixed moments of \(Z_t\). Thus \(Z_t\) converges jointly with every test \(F_t(h)\) to a finite Gaussian vector \(Z\) and the corresponding \(F(h)\).

There exists a finite spatial \(h\) such that
\[
                  (d_s^*h)_e=1,\qquad \mathbb E[F(h) Z]=0 .        \tag{9}
\]
To see this, take the color basis with first direction \(a\), so other colors are orthogonal. If the functional \(h\mapsto(d_s^*h)_e\) vanished on the common kernel of the finitely many covariance functionals, it would factor through their finite-dimensional image. Thus it would be a linear combination of them. By (7) there would be a finite real spatial \(v=d_s^*h'\) such that
\[
           u_e=\int\frac{\widehat v(k)^*\widehat u(k)}
                       {\sqrt{\kappa(\kappa+4)}}\,\frac{dk}{(2\pi)^3}
                \qquad\text{for every }u=d_s^*h .
\]
The vector \(\widehat v\) is transverse to the spatial symbol \(s(k)\) and vanishes at zero. The quotient in this pairing is square integrable. Taking the orthogonal projection of the coordinate vector of \(e\) onto the closure of the spatial adjoint range would then give, with \(i\) the direction of \(e\) at the origin,
\[
      \widehat v(k)=\sqrt{\kappa(\kappa+4)}
                          \left(I-\frac{s(k)s(k)^*}{\kappa}\right)e_i .
                                                                    \tag{10}
\]
The projection here follows by the spatial version of the multiplier argument of Section 3. Real test cochains suffice by complexification. Equality almost everywhere extends to every nonzero frequency by continuity there. On a coordinate line with only \(k_j=x\) nonzero for \(j\ne i\), the \(i\)-th component on the right is \(\sqrt{(2-2\cos x)(6-2\cos x)}\), asymptotic to \(2|x|\) at zero. This is incompatible with a trigonometric polynomial. The desired common kernel therefore contains a test with nonzero value on \(e\). Rescale it to obtain (9). The variance \(\sigma_R^2=\mathbb E F(h)^2\) is finite and strictly positive by (7). Joint Gaussianity implies \(\mathbb E[F(h)\mid Z]=0\), even for a singular local vector \(Z\).

### 5. Stability against arbitrary nonlinear predictors

Use the test \(h\) just constructed and put \(Y_t=F_t(h)\). We claim
\[
                      \|\mathbb E[Y_t\mid X_R]\|_2\longrightarrow0. \tag{11}
\]
First, \(\mathbb E[Y_t\mid X_R]=\mathbb E[Y_t\mid Z_t]\) almost surely. These two conditioning fields need not coincide. In fact the local raw links are determined almost surely by the chord logarithms and the tree transports \(g_v\) for nonroot patch vertices. Under a site rotation fixing the root, these transports change to \(g_v q_v^{-1}\) independently at each such vertex. The chord logarithms and \(Y_t\) are unchanged, even when the test uses time-zero paths outside the patch. The law is invariant under these changes. Averaging the independent \(q_v\) over Haar proves that the tree transports are independent Haar variables independent of \((Z_t,Y_t)\). The root rotation is left free throughout. This argument is why a predictor using arbitrary raw patch links has no extra color-alignment information.

For the second step consider signed measures on the fixed Euclidean chord coordinate space,
\[
                     \nu_t(A)=\mathbb E[Y_t\mathbf1_{\{Z_t\in A\}}].
\]
They converge weakly against bounded continuous tests to zero by joint convergence, the moment bound on \(Y_t\) and (9). Their total variations are tight, since on the complement of a large ball they are bounded by \(\mathbb E[|Y_t|\mathbf1_{\{|Z_t|\text{ large}\}}]\). To obtain convergence in total variation it suffices to prove the following local estimate for every coordinate \(j\) and compact ball \(K\) for sufficiently large \(t\),
\[
       \left|\int\partial_j\phi\,d\nu_t\right|
                       \le C_K\|\phi\|_\infty
               \qquad(\phi\in C^\infty_c(\operatorname{int} K)).    \tag{12}
\]

To prove it vary just the raw nontree link corresponding to \(j\), keeping all tree transports fixed. On the chart of that chord use its scaled logarithm coordinate vector \(\partial_j\), pulled back by the left and right tree translations. Extend by a smooth cutoff outside a fixed small unscaled log chart, equal to one near the identity. This is a smooth one-link vector field \(V_j\) of size \(O(1/\sqrt t)\), with Haar divergence \(O(1/\sqrt t)\). Indeed the unscaled chart and cutoff have bounded derivatives on their fixed compact support and the tree translations do not depend on the varied chord. No other patch chord depends on this raw link. For all large \(t\), \(V_j\phi(Z_t)=(\partial_j\phi)(Z_t)\), since the support in scaled coordinates lies in the inner chart. The composed test extends by zero through the cut loci.

The derivative \(V_jY_t\) is bounded by a constant depending only on the finite test and paths. The factor \(\sqrt t\) in the test is offset by the vector field size. Also \(\|t V_j S\|_2=O(1)\). The derivative of any incident face price is bounded by a constant times \(|U_p-1|/\sqrt t\) by the squared chord formula. Apply (2) to the at most six incident faces. Haar integration by parts now gives
\[
 \mathbb E[Y_t(\partial_j\phi)(Z_t)]
    =\mathbb E\left[\phi(Z_t)
       \left(Y_t(t V_jS-\operatorname{div}V_j)-V_j Y_t\right)\right],
\]
which proves (12) by Cauchy–Schwarz.

For clarity, convolve \(\nu_t\) with a smooth probability mollifier supported in a ball of radius \(\epsilon<1\). On any fixed open ball the total variation norm of the difference is at most \(C'_K\epsilon\), using (12) on the ball enlarged by two. Indeed test against smooth compactly supported functions of supremum norm at most one and integrate their translates along line segments of length at most \(\epsilon\). Such tests compute total variation on the open ball by regularity and uniform approximation. At fixed \(\epsilon\) the convolved densities converge pointwise to zero by weak convergence and are uniformly bounded by the mollifier supremum times the uniform bound on \(\mathbb E|Y_t|\). Integrate on the ball, let \(\epsilon\) decrease to zero and then use tightness. This proves \(\|\nu_t\|_{\rm TV}\to0\), where the norm is the total mass of the variation measure. If there are no chord coordinates the same conclusion follows directly from \(\mathbb E Y_t\to0\).

By disintegration that total mass is precisely \(\|\mathbb E[Y_t\mid Z_t]\|_1\). The fourth norms of these conditional means are bounded by those of \(Y_t\). Interpolation yields convergence in second norm, proving (11). No division by a small chord density and no regularity bound on the competing predictors were used.

### 6. Testing the full slice score

Use the full time-zero marginal. Its density is smooth and strictly positive at every finite box by integration of the Wilson weight on a compact product. The score \(b_{e,a}/\sqrt t\) is bounded in second norm, since
\[
       b_{e,a}(X)=-\tfrac t2\,\mathbb E[L_{e,a}S\mid X]
\]
and each of the six incident face derivatives is bounded by its chord distance from one. Apply (2). As \(e\) starts at the root, the variation in (3) at \(e\) is exactly \(L_{e,a}\). Since \(Y_t\) is measurable on the full spatial slice and smooth there, integration by parts on this marginal gives
\[
 \mathbb E\left[\frac{b_{e,a}}{\sqrt t}Y_t\right]
      =-\frac1{2\sqrt t}\mathbb E L_{e,a}Y_t
      \longrightarrow -\tfrac12(d_s^*h)_e=-\tfrac12 .              \tag{13}
\]
The factor one half is from the definition of \(b\). Subtract \(\mathbb E[Y_t\mid X_R]\) from \(Y_t\). By (11) this preserves the limit in (13), leaves a test with second norm squared tending to \(\sigma_R^2\), and makes the test exactly orthogonal to every square-integrable function of the raw patch. Any predictor with finite error is square integrable. Cauchy–Schwarz therefore proves (1) with
\[
                              c_R=\frac1{4\sigma_R^2}.
\]
The choice of \(h\) and its support are fixed before taking the large-volume and weak-coupling limits. Translates can use translated roots and trees separately, since only a sum of squared errors is needed.

## Not done / not checked

GAP: There is no uniform rate in the radius of the predictor, and no inference for radii tending to infinity with the mesh. The local Gaussian limit uses the first-action input at the original Wilson law. It does not identify distributions at fixed physical distance, where the number of links diverges. In particular it proves neither a physical mass gap nor an obstruction to a mass gap.

## Resume here

The obstruction isolates the spatial information missing from a strictly fixed neighborhood. An improved trial slice score would have to incorporate nonlocal dependence or a growing spatial range. A quantitative extension needs estimates uniform in the transport paths, the regression compactness argument and the Fourier approximation error.
