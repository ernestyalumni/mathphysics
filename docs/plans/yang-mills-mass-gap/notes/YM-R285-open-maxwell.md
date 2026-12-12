# YM-R285 | Open-cylinder Gaussian curvature and the late heat interval

## Result

Let \(m=2r,\ n=2m=4r,\ V=n^3\) and use the fundamental \(SU(2)\) Wilson transfer \(T_t\) of YM-R281 at coupling \(t\). Use precisely the same free spatial link heat, averaged seam \(B_s\), separate boundary factor \(F_s(x)=B_s(x,\mathbf1)\), open law \(\nu_s\), mixed log interaction \(c_s\), and normalizer \(J_s\) as in YM-R281 (4)–(5). Write
\[
 H=-\sum_e\Delta_e,\qquad
 A_s=e^{-sH/2}T_t^r e^{-sH/2},\qquad
 Z_q(s)={\rm Tr}\,A_s^q,\qquad
 N(s)=Z_2(s)/\|A_s\|_{\rm op}^2,\qquad
 C(s)=Z_2(s)Z_6(s)/Z_4(s)^2-1 .
\]
We take limits with
\[
               r\longrightarrow\infty,\qquad t\longrightarrow\infty,
                   \qquad \log t=o(r).                             \tag{1}
\]
Let \(s_0\) be the constant defined by \(D e^{-3s_0}=Q_*\) in YM-R281 (3).

* At either open end under \(\nu_s\), uniformly for \(s\ge s_0\) on each fixed patch (allowing arbitrary sequences of heat parameters), the scaled local curvatures in common frames have a centered Gaussian limit on the discrete half-space. Its covariance is the full-lattice curl projection plus its time reflection, with the orientation sign. In particular for a boundary magnetic plaquette of price \(p\), \(t p\) converges in moments to half the squared norm of a standard three-component Gaussian.
* Put \(\alpha_s=V e^{-12s}/t^2\). For every fixed finite \(A>0\),
\[
            \sup_{\{s\ge s_0\,:\,\alpha_s\le A\}}
                         \big(\log N(s)+|C(s)|\big)\longrightarrow0 . \tag{2}
\]
  When also \(s\to\infty\) with \(\alpha_s\) bounded, then for \(q=2,4,6\) one obtains
\[
                  \log Z_q(s)=q\log J_s+27 q\alpha_s+o(1).         \tag{3}
\]
  Neither term on the right need be small individually.
* In particular at \(t\asymp\log M,\ m=LM\) with fixed positive multiplier \(L\) and the required integral periods, (2) holds on the whole interval
\[
                   s\ge \tfrac1{12}\log(V/t^2)-B                   \tag{4}
\]
  for every fixed \(B\). If \(K_m\ge1/20\) along such a sequence, where \(K_m=2\log{\rm Tr}(T_t^m)-\log{\rm Tr}(T_t^{2m})\), then \(\log N(0)\ge K_m/2\ge1/40\) since \(S_{2m}\ge1\). Thus YM-R281 supplies crossings \(N(s)=41/40\). By (2) all such crossings must lie earlier than this interval, with \(\tfrac1{12}\log(V/t^2)-s\to\infty\). The argument supplies no rate for this divergence.

These are fixed-lattice local limits and a statement about the late portion of the heat interpolation. The remaining heat times include the unmodified Wilson law.

## Labels

**conjectured**. Paper argument for independent review. Uses the explicit positive slab and connected-support bounds of YM-R281. The local derivation adapts the common-frame calculation of YM-R267 to a free time boundary. There is no time-translation hypothesis at that boundary. All small-field comparison integrals in this note are analytic. No lattice measurements, formal replay or physical mass-gap claim.

## Evidence

### 1. Setup and dependencies

Let \(x_j\) denote the spatial links at time \(j=0,\ldots,r\). All reference link measures are probability Haar. Each positive plaquette has price \(p=1-\operatorname{ReTr}(U_p)/2=|U_p-1|^2/2\) in the unit quaternion representation. Write \(P(x_j)\) for the sum over the \(3V\) magnetic faces there. Let \(E_j\) sum the electric prices between \(j,j+1\), and put
\[
       L_j=E_j+\tfrac12(P(x_j)+P(x_{j+1})),\qquad
       S_{0:k}=\sum_{j=0}^{k-1}L_j .
\]
For clarity \(k\) will be a **fixed** positive integer in the first limit in (1), with \(k\to\infty\) only afterwards. The tilted open law is proportional to
\[
                        F_s(x_0)F_s(x_r)e^{-tS_{0:r}} .             \tag{5}
\]
Here \(F_s\) introduces independent auxiliary site rotations at the two ends, all of them integrated. On one boundary it is the integral over site variables \(w_i\) of \(\prod_{e=(i,j)} k_s(x_e,w_iw_j^{-1})\), with \(k_s\) the one-link sphere heat kernel. More generally
\[
       B_s(x,y)=\int\prod_{e=(i,j)} k_s(x_e,w_i y_e w_j^{-1})\,dw,
      \qquad
       c_s(x,y)=\log\frac{B_s(x,y)B_s(\mathbf1,\mathbf1)}
                               {F_s(x)F_s(y)} .
\]
The field \(\mathbf1\) has every link equal to identity. The scalar \(J_s\) is the integral of (5) divided by \(B_s(\mathbf1,\mathbf1)\). For \(s\ge s_0\) we use
\[
           2^{-3V}\le F_s\le2^{3V},\qquad
                      |\nabla_e\log F_s|\le C .                    \tag{6}
\]
The heat estimates in YM-R281 Section 3 bound each factor between \(1/2\) and 2 and its first derivatives by a constant. Differentiating only its own factor and averaging with the positive weight gives the second bound independent of \(V\). The law has spatial translation symmetry and time reversal exchanging the two ends. It need not be stationary in ordinary time.

For separate verification the foundational steps are Lemmas A–E. Lemma A is a lower bound on the long untilted open integral. Lemma B is an upper bound for a fixed number of steps with one prescribed endpoint. Both identify the **same** bulk determinant. Lemma C uses them to bound the mean layer action averaged over the first \(k\) steps, and obtains all fixed-patch moments by spatial repetition. Lemmas D and E identify and remove the possible harmonic component of the half-space limit. The final comparison in Sections 7–9 uses the resulting local law and the coefficients and bounds of YM-R281 Sections 3–6.

Use
\[
       U_j(t)=\langle1,T_t^j1\rangle,\qquad
       j_0(t)=\int_{SU(2)}e^{-t(1-\operatorname{Re}u)}\,du ,
\]
where \(1\) in the inner product is the constant unit vector. The temporal links on an open arm can be set to identity by successive site rotations starting at the left endpoint. This is an exact change of the spatial variables for each fixed set of the temporal links. The starting field can be kept fixed. The endpoint weights in (5) are separately gauge-invariant. In these coordinates \(E_j=\sum_e |x_{j+1,e}-x_{j,e}|^2/2\). The one-link integral satisfies
\[
                   j_0(t)\sim c_0 t^{-3/2},\qquad
                   c_0=(2\pi)^{3/2}/(2\pi^2).
\]
Indeed integrate \((2/\pi)e^{-t(1-\cos\theta)}\sin^2\theta\) on \([0,\pi]\), rescale \(\theta\) by \(\sqrt t\), and use \(1-\cos\theta\ge2\theta^2/\pi^2\) for domination. The normalized one-link increment has \(\sqrt t\,\operatorname{Im}u\) converging to a standard three-component Gaussian by the same computation and uniform direction.

Use normalized Fourier measure in all integrals over a frequency torus. For temporal frequency \(\theta\) and spatial frequency \(\xi\) put
\[
     w(\theta)=4\sin^2(\theta/2),\qquad
     \eta(\xi)=\sum_{i=1}^3 4\sin^2(\xi_i/2),\qquad
     \mathcal D=\tfrac32\int\big(\log w+2\log(w+\eta)\big).
                                                                    \tag{7}
\]
This is finite since \(\log w\) is integrable and \(w\le w+\eta\le16\). In what follows \(d_{\rm sp}\) denotes the linear spatial link-to-face incidence, acting separately on the three colors, and \(D_{\rm time}\) denotes the forward temporal difference of spatial link arrays.

### 2. Lemma A. A long open trial with all spatial links

Along (1) one has
\[
          \liminf\frac{1}{Vr}\log
                   \frac{U_r(t)}{j_0(t)^{3Vr}}\ \ge-\mathcal D .     \tag{8}
\]
No temporal endpoint is fixed in this estimate. First fix \(\mu>0\). Change variables separately at every spatial link of the open cylinder by
\[
     x=\left(\frac{1-|z|^2/4}{1+|z|^2/4},
                     \frac{z}{1+|z|^2/4}\right),\qquad z=a/\sqrt t,
         \qquad a\in\mathbb R^3 .
\]
This parametrizes the sphere except one Haar-null point. In particular \(|x-1|\le|z|\) and \(|x-1-(0,z)|\le 3|z|^2/4\) on the full chart, by the displayed rational formulas. Differentiation gives metric factor \((1+|z|^2/4)^{-2}\) times the Euclidean metric, hence probability density
\((2\pi^2)^{-1}t^{-3/2}(1+|a|^2/(4t))^{-3}\,d^3a\).
Take the centered Gaussian trial on the \(9V(r+1)\) real components, of precision
\[
        K_\mu=D_{\rm time}^*D_{\rm time}
                     +d_{\rm sp}^* W d_{\rm sp}+\mu^2 I .
\]
Here \(W\) on spatial faces is \(1/2\) at both ends and one elsewhere. The time differences run between successive slices only. The inverse precision is at most \(\mu^{-2}I\), so all fixed single-link moments are bounded uniformly at fixed \(\mu\).

For the Cayley coordinates above,
\[
         |x-1|\le |z|,\qquad |x-1-(0,z)|\le C |z|^2 .
\]
In a product of at most four such factors or inverses, telescoping the product gives distance from one at most \(\sum |z_i|\), and the error from the signed first-order sum is at most \(C(\sum |z_i|)^2\). For the latter bound, replace each preceding product by identity in the telescoping sum, using its distance from identity and the first inequality. Thus the difference of \(t p\) from half the squared norm of the oriented linear sum of the \(a_i\) is at most \(C t^{-1/2}(\sum |a_i|)^3\). The time links set to identity have zero linear variable. The same estimates apply with the endpoint half weights.

Compare the exact integral to the Gaussian density and apply Jensen to the log of the expectation of their ratio. The positive trial mass term \(\mu^2\|a\|^2/2\) in that log can be dropped for a lower bound. The price error just estimated has expected absolute sum at most \(C_\mu V(r+1)t^{-1/2}\). The logarithm of the extra Haar factor costs at most \(3\sum |a|^2/(4t)\) in absolute value. Including the Gaussian integral and Haar constants gives, for \(t\ge1\),
\[
      \log U_r(t)
         \ge 3V(r+1)\log(c_0t^{-3/2})-\tfrac12\log\det K_\mu
                                      - C_\mu V(r+1)t^{-1/2}.       \tag{9}
\]

For fixed \(\mu\), replacing the time differences by periodic ones of period \(r+1\) and the two endpoint weights by one changes the matrix by rank \(O(V)\). All eigenvalues are between \(\mu^2\) and \(C+\mu^2\), so the log determinant changes by \(O_\mu(V)\). Here and below the finite-rank comparison follows from the min-max principle. Intersecting trial subspaces with the kernel of a rank \(h\) difference interlaces the two lists with index offset at most \(h\). Their log sums then differ by at most \(h\) times the width of the log spectral interval.

In one color the spatial Fourier symbol of the curl square is \(\eta I-vv^*\) with \(v_i=e^{i\xi_i}-1\), up to Fourier convention. The three eigenvalues including time and mass are \(w+\mu^2\) once and \(w+\eta+\mu^2\) twice, with the same formula at \(v=0\). Counting the three colors, the limit of \((2Vr)^{-1}\log\det K_\mu\) is the integral in (7) with \(\mu^2\) added inside both logs. This follows by the ordinary periodic Riemann sums at fixed positive mass. As \(\mu\downarrow0\) it tends to \(\mathcal D\) by domination using \(\log w\).

In (9), after subtraction of \(3Vr\log j_0(t)\) and division by \(Vr\), the pressure contribution of the extra free slice is \(3\log(c_0t^{-3/2})/r=o(1)\) by (1). The other one-link normalization errors are \(o(1)\) by the asymptotic of \(j_0\). Taking (1) first for each fixed \(\mu\), then \(\mu\downarrow0\), proves (8). In particular no claim of uniform perturbation theory at a vanishing Gaussian mass is needed.

### 3. Lemma B. A fixed-depth upper bound uniform in the pinned field

For each positive integer \(k\) and each fixed \(\lambda>0\),
\[
        \limsup_{(1)}
          \frac1{Vk}\log
          \frac{\|T_{\lambda t}^k1\|_\infty}{j_0(\lambda t)^{3Vk}}
                       \le-\mathcal D_k,\qquad
            \lim_{k\to\infty}\mathcal D_k=\mathcal D .               \tag{10}
\]
The notation \(\limsup_{(1)}\) means along any sequence in (1) with \(k,\lambda\) fixed. We give the determinants defining \(\mathcal D_k\).

Set \(\tau=\lambda t\). With the starting slice prescribed at \(y\), use the temporal gauge of Section 1. After division by \(j_0(\tau)^{3Vk}\), the electric factors give independent random walks on the spatial links, starting at \(y\) and multiplying on the right by independent increments of normalized density \(e^{-\tau(1-\operatorname{Re}u)}/j_0(\tau)\). What remains is the expectation of the exponential of the negative magnetic action with both ends weighted by one half.

Fix an integer \(l\ge2\) for a spatial block side. Use \(\lfloor n/l\rfloor^3\) disjoint cubes of \(l^3\) sites and keep only magnetic plaquettes internal to each cube. This is an upper bound because all prices are nonnegative. It factors between the cubes since their internal spatial links are disjoint and all other normalized walks integrate to one. Each factor is bounded by the supremum over all its initial link values. No magnetic cost on the cut or leftover sites is used.

For a fixed cube and fixed \(k\) the limsup of this supremum as \(\tau\to\infty\) is at most the magnetic expectation for standard additive Gaussian walks on the internal links, started at zero, with the same half weights. Here are the details justifying uniformity over the starting configuration.

* By translation the cube suprema agree. Choose initial fields \(y=y_\tau\) within \(1/\tau\) of the cube supremum. Along a maximizing subsequence, if \(\tau P_{\rm cube}(y)\) tends to infinity, the initial half cost alone forces the factor to zero. Otherwise pass to a further subsequence on which this quantity is bounded. These two alternatives suffice by first taking a subsequence realizing the limsup and extracting in the extended nonnegative line.
* Put a fixed spanning tree of the cube at identity in the initial field by rotations depending on \(y_\tau\), then apply those same rotations at every ordinary time. This leaves the normalized increments independent with unchanged central law. Every remaining initial link is a based loop made of finitely many elementary faces up to conjugations and inversions. For instance contract paths first to a coordinate plane then to a line inside the rectangular cube, using its internal faces only. This construction moves a path vertex to its projection along a coordinate direction and fills each transverse edge with the intervening strip of faces. By the triangle inequality and the price bound each such link differs from identity by \(O_{l}(\tau^{-1/2})\) along this subsequence. Constants here can depend on the bound for \(\tau P_{\rm cube}(y)\).
* Extract a limit \(a_0\) of the scaled initial imaginary link components. The fixed finite list of increments has independent standard Gaussian limits as in Section 1. Hence by multiplication to first order, the scaled link arrays tend to \(a_0+\sum_{h=1}^j Z_h\) with independent standard Gaussian arrays \(Z_h\). Their scaled magnetic action tends in distribution to the corresponding half-weighted sum of half the squared linear curls. This follows by Taylor expansion on bounded scaled sets and tightness, including convergence of the unscaled links to identity. The exponential is bounded by one, so expectations converge.
* The limiting expectation with a deterministic shift \(a_0\) is at most the one with zero shift. In all real components the integral has exponent \(-(\|Z\|^2+\|LZ+b\|^2)/2\) with \(b\) the known shift in the weighted curls. Translating by the minimizer multiplies the unshifted integral by the exponential of minus half the nonnegative minimum. This proves the comparison even in curl-null directions.

For zero start use the positive matrix
\[
        K_{l,k}^{\rm pin}
          =D_{\rm pin}^*D_{\rm pin}
                    +d_l^* W_k d_l .
\]
Here \(d_l\) uses only internal links and faces of the cube. The variables are the arrays on slices \(1,\ldots,k\), with the array on slice zero fixed at zero. \(D_{\rm pin}\) takes consecutive differences from that pinned start. \(W_k\) is one except for the terminal weight \(1/2\). The initial magnetic term vanishes. The change from increments to arrays has determinant one in absolute value. The Gaussian factor at zero start is therefore \((\det K_{l,k}^{\rm pin})^{-1/2}\), with all colors included. As the fraction of sites in the disjoint cubes tends to one at fixed \(l\), the left side of (10) is at most
\[
                      -\frac{\log\det K_{l,k}^{\rm pin}}{2kl^3}.
\]

Define \(\mathcal D_k\) as the limit of the positive-sign expression \((2kl^3)^{-1}\log\det K_{l,k}^{\rm pin}\) as \(l\to\infty\). To see existence, pad the cube with the missing wrap links supplied with the temporal difference term only. Each such time block has determinant one. Replacing by periodic spatial curls changes the rank by at most \(O(kl^2)\) since only boundary plaquette terms change. Both matrices have spectrum between \(c/k^2\) and a constant independent of \(l,k\). Indeed \(\sum_{j=1}^k|a_j|^2\le k^2\sum_{j=1}^k|a_j-a_{j-1}|^2\) for zero start, and all incidence operators have bounded degree. Thus the change in normalized log determinant vanishes as \(l\to\infty\) at fixed \(k\). Spatial Fourier integration of the periodic version gives the limit.

To pass \(k\to\infty\), now replace the temporal energy by that of a length \(k\) antiperiodic difference, and make the last magnetic weight one. The antiperiodic difference keeps the \(k-1\) internal differences and replaces the pinned term \(|a_1|^2\) by \(|a_1+a_k|^2\). This changes rank by \(O(l^3)\). Its temporal eigenvalues are \(w((2j+1)\pi/k)\), \(0\le j<k\), all at least \(c/k^2\). Hence the normalized log determinant error is \(O(\log(2k)/k)\) uniformly in the spatial side. The new expression after spatial integration is (7) with the temporal integral replaced by the shifted frequency average. It converges to (7). In fact near frequency zero the negative logs are bounded by the negative part of \(\log w\), and the average over \(|\theta|\le h\) of this majorant, with denominator \(k\), is \(O(h(1+|\log h|)+\log(2k)/k)\) by summing the decreasing logarithm over the shifted grid. Away from zero use continuity. This proves (10), including the agreement with the trial determinant in (8).

### 4. Lemma C. A sharp inward average and local moments

For any choices \(s\ge s_0\) along (1), the tilted law satisfies
\[
   \limsup_{k\to\infty}\ \limsup_{(1)}
            \frac{1}{Vk}\mathbb E_{\nu_s}[t S_{0:k}]\le\frac92 .
                                                                    \tag{11}
\]
For every fixed \(k\), all moments of \(t p\) on each of the first \(k\) layers are bounded on a tail, uniformly in \(s\ge s_0\) and in the spatial position. These assertions also hold at the opposite end by time reversal.

For \(0<\gamma<1,\ \lambda=1-\gamma\), keep the tilt in (5) fixed when inserting \(e^{\gamma t S_{0:k}}\). Its two factors cost at most \(2^{12V}\) in the comparison of integrals by (6). Exactly the first \(k\) transfer steps now use \(\lambda t\), with the two half weights at the interface supplied by the respective adjoining steps. Positivity of the kernels gives
\[
 \begin{split}
    \mathbb E_{\nu_s}e^{\gamma t S_{0:k}}
       &\le 2^{12V}\frac{\langle1,T_{\lambda t}^k T_t^{r-k}1\rangle}{U_r(t)}\\
       &\le 2^{12V}\|T_{\lambda t}^k1\|_\infty
                         \frac{U_{r-k}(t)}{U_r(t)}
        \le 2^{12V}\|T_{\lambda t}^k1\|_\infty\,U_r(t)^{-k/r}.        \tag{12}
 \end{split}
\]
The integral comparison uses pointwise nonnegativity of the kernels. The last inequality uses \(U_{r-k}\le U_r^{1-k/r}\) by Hölder on the nonnegative spectral measure at the constant unit vector. Nonnegativity of the Wilson transfer follows by the crossing exponential tensor series and commuting site projection, as in YM-R281 Section 2.

Take logs and divide by \(Vk\). The trial lower bound for \(U_r\) enters with a minus sign and the pinned bound with a plus sign. Thus the limsup in (1) is at most
\[
       \frac{12\log 2}{k}
         -\mathcal D_k+\mathcal D+\frac92\log\frac1{1-\gamma}.        \tag{13}
\]
The coefficient \(9/2\) comes from
\(3\log(j_0(\lambda t)/j_0(t))\), using **three** spatial links per site and three real small components per link. There is no claim of equality of the trial and pinned surface terms at a fixed depth. Apply Jensen on the left of (12), divide (13) by \(\gamma\), take \(k\to\infty\) and only then \(\gamma\downarrow0\). This proves (11).

For the moment bound fix any \(0<\gamma<1\). Equations (12)–(13) give \(\limsup_{(1)} V^{-1}\log\mathbb E_{\nu_s}e^{\gamma t S_{0:k}}\le C_\gamma k\) with a constant independent of \(k\), because \(\mathcal D_k\) converges. Partition \(S_{0:k}\) among spatial cubes \(c\) as \(S_{0:k}=\sum_c M_c\). In each step assign to a cube one quarter of every magnetic price on its six faces at each of the two times, and one quarter of every electric price based on its twelve edges. Each magnetic face is in two cubes and each spatial edge is in four. These weights give exactly the displayed decomposition. The allocation within each cube is unchanged by each of its three midplane reflections, giving equal allocations on opposite sides.

The spatial repetition argument gives
\[
             \mathbb E_{\nu_s}e^{\gamma t M_c}
                      \le(\mathbb E_{\nu_s}e^{\gamma t S_{0:k}})^{1/V}.
                                                                    \tag{14}
\]
For completeness, soften the assigned first \(k\) steps on one cube by the fraction \(\gamma\). Along any spatial slicing direction a single slab has identical patterns of internal weights on its two planes. Each internal term of a cube is copied on its parallel face or edge at the other end of the slab. Each crossing price has a nonnegative coefficient after softening, assembled from the incident cubes in that slab. The terms after step \(k\) keep their ordinary coefficients. Keep the two independent sets of boundary site spins \(w\) of (5) in each plane. Their crossing kernel at identity crossing link is \(k_s(w,w')\) by bi-invariance, positive semidefinite by its spectrum. The other crossing kernels are the nonnegative exponential tensor kernels for the transverse links, including the links in ordinary time. Restoring the spatial crossing links and averaging projects by the commuting site action, acting on the boundary spins by left rotations as well. The identical internal multipliers include the noncrossing spin weights. This gives positive semidefinite Hilbert–Schmidt slabs with exactly the indicated pattern, including at time zero, at the join at \(k\), and at the far open end. Schatten Hölder around the spatial period bounds their product trace by the geometric mean of the traces with each single slab repeated around the period. The three pattern repetitions commute, fixing one cube index at a time as in YM-R281 (10). Thus the single softened cube gives exponent \(1/V\) to the fully softened first \(k\) steps and \(1-1/V\) to the original integral. Dividing by the original integral proves (14).

Every face among the first \(k\) steps occurs in some \(M_c\) with coefficient at least \(1/4\). Thus \(\limsup_{(1)}\mathbb E_{\nu_s}e^{\gamma t p/4}\le e^{C_\gamma k}\) for these faces. The bound is sufficient on fixed patches. It is not uniform in the distance from the boundary. Estimate (11) controls the growing-depth average separately.

### 5. Lemma D. Integration by parts on the discrete half-space

Work on \(\mathbb Z^3\times\{0,1,2,\ldots\}\), writing the last coordinate for ordinary time. Use positively oriented links, faces and cubes with consistent incidence \(d_1\) from link fields to face fields and \(d_2\) from faces to cubes. A spatial face at time zero has weight \(w_p=1/2\). Every other face has weight \(w_p=1\). Write \(\mathcal H_+\) for the space of square-summable three-component face fields with this weighted inner product, and \(\Pi_+\) for the orthogonal projection onto the closure of \(d_1 z\) for finitely supported link fields \(z\) on this half-space. Links on the initial plane are allowed in \(z\).

Choose fixed finite paths in the half-space from the origin to every vertex, using spatial paths at time zero. On any fixed patch these embed in the cylinder for large inputs. Let \(g_v\) be the corresponding product to \(v\). Put
\[
     \widehat U_{vw}=g_v U_{vw}g_w^{-1},\qquad
     \widehat U_p=g_v U_p g_v^{-1},\qquad
       X_t(p)=\sqrt t\,\operatorname{Im}\widehat U_p
\]
for a face based at \(v\). This part uses the original link integral without fixing the temporal gauge. Every fixed loop contracts by finitely many elementary faces inside the half-space. For instance project successive coordinate directions down to a box corner as in Lemma B. The moment bound of Lemma C gives
\[
        \|\widehat U_e-1\|_{L^a}+\|\widehat U_p-1\|_{L^a}
                                   =O(t^{-1/2})
\]
for each fixed positive finite moment order \(a\ge1\), with patch-dependent constants. Changing a fixed path conjugates a transported face by a loop of that size. Its scaled imaginary part changes by \(o(1)\) in each fixed moment by Hölder. In particular one common color frame is used within every finite calculation.

Take any subsequential limit \(X\) of the scaled curvatures on the countable half-space, extracting on all fixed finite sets by tightness. The bounds imply convergence of all local moments along that subsequence. At the level of finite patches, \(X_t=d_1 a_t+o_{L^2}(1)\) with \(a_t(e)=\sqrt t\,\operatorname{Im}\widehat U_e\). Indeed expanding the four hatted links gives the oriented sum, and products of two deviations cost \(O(1/t)\) before scaling. Since \(d_2d_1=0\), we have \(d_2 X=0\) almost surely.

For any finite \(z\), \(h=d_1z\), and smooth cylinder test \(\varphi\) with polynomially bounded value and first derivatives, the limit obeys
\[
        \mathbb E\,\partial_h\varphi(X)
                    =\mathbb E[\varphi(X)\langle X,h\rangle_w].      \tag{15}
\]
To verify this, take one link \(e=(v,w)\) and color \(a\), and vary \(U_e\) by left multiplication with infinitesimal generator \(g_v^{-1} a g_v\). Denote the vector field by \(D_e\). Its divergence in product Haar is bounded by a path constant, since its frame coefficients are smooth products, even when the path uses \(e\). With \(z\) supported on this link with value \(a\),
\[
 t^{-1/2}D_e X_t(p)=(d_1z)(p)+O(t^{-1/2}),\qquad
      \sqrt t\,D_e S_{0:r}
                    =\langle X_t,d_1z\rangle_w+O(t^{-1/2})
\]
in every fixed finite moment norm. For the first identity the derivatives of a conjugating path give a commutator with the transported face and hence cost \(O(t^{-1/2})\) after undoing the scale. The direct face derivative inserts \(a\) or \(-a\), with all other hatted factors close to identity. The second follows by differentiating the squared chord price, with the scaled real part of \(\widehat U_p-1\) of order \(t^{-1/2}\). Only faces incident to the link contribute. At time zero the spatial magnetic half weights are therefore exactly the weights used in (15). For fixed tests the far boundary is eventually outside the support. The extra derivative of the nearer tilt divided by \(\sqrt t\) vanishes by (6). Integration by parts in the link, division by \(\sqrt t\), and passage to the limit now give (15), followed by linearity in \(z\).

Here is the resulting decomposition, keeping track of the weighted coordinates. For a finite curl \(h\), the variable \(\langle X,h\rangle_w\) is centered Gaussian of variance \(\|h\|_w^2\). Substitute its complex exponential in (15) to obtain the characteristic-function equation \(\phi'(u)=-u\|h\|_w^2\phi(u)\) with \(\phi(0)=1\). Linear combinations give a Gaussian isometry \(h\mapsto Z_h\) extending by continuity to the closed curl space. For any scalar face and color index \(i\) let \(\delta_i\) be its coordinate vector, \(e_i^w=\delta_i/w_i\), and define
\[
                       G_i=Z_{\Pi_+ e_i^w},\qquad Y_i=X_i-G_i.
\]
The coordinate test in (15) gives \(\mathbb E X_i Z_h=h_i\) and thus
\[
             \mathbb E Y_i G_j=0,\qquad
             \mathbb E X_i^2=\mathbb E G_i^2+\mathbb E Y_i^2.        \tag{16}
\]
Also \(d_2G=0\), since each finite cube functional annihilates the closed curl space and its weighted representer therefore projects to zero. Pairing \(G\) against a finite curl \(h\) in the weighted metric gives \(Z_h=\langle X,h\rangle_w\). Hence
\[
                          d_2Y=0,\qquad d_1^* wY=0                 \tag{17}
\]
coordinatewise almost surely, with \(d_1^*\) denoting the ordinary unweighted adjoint. None of these random fields is required to be square summable. The projection acts on deterministic test fields.

### 6. Lemma E. Reflection, the harmonic remainder, and the energy identity

Reflect in the initial time plane and call the induced orthogonal orientation action on full-lattice cochains \(\rho\). Spatial faces at time \(j\) reflect to time \(-j\) with positive sign. A mixed face based at the lower time \(j\) reflects to the mixed face based at \(-j-1\) with negative sign. Extend \(Y\) by these rules to \(\widehat Y\). Every unit cube is in one of the two closed half-spaces, so \(d_2\widehat Y=0\). For a finitely supported full-lattice link test \(z\),
\[
      \langle\widehat Y,d_1z\rangle
           =2\langle Y,d_1 z_+\rangle_w=0,\qquad
              z_+=((z+\rho z)/2)|_{\text{half-space}} .
\]
Indeed oriented reflection commutes with the incidence, paired faces occur twice, and fixed boundary faces have weight one half. Thus the full-lattice ordinary curl adjoint kills \(\widehat Y\). The identity \(d_2^*d_2+d_1d_1^*=-\Delta_{\rm lat}\) componentwise on faces follows by expanding the differences, or by exterior multiplication and contraction with the vector of Fourier differences. It is an identity of finite stencils, valid also on these nonsummable fields. Each scalar component of \(\widehat Y\) is harmonic on \(\mathbb Z^4\).

We spell out why no growing harmonic field remains. By spatial translation symmetry of the prices, convergence of fixed moments, and (11), the sum of second moments of \(X\) over all face orientations and colors at one spatial position in the first \(k\) layers is \(O(k+1)\). Indeed
\[
                     |X_t(p)|^2=2t p-t p^2
\]
and \(t\,\mathbb E p^2\to0\) on every fixed patch by Lemma C. The two endpoint half weights in \(S_{0:k}\) only cost a factor at most two in this upper bound. The limsup in \(k\) in (11) bounds all sufficiently large \(k\), and the remaining fixed layers have finite moments. By (16) and reflection, each scalar component \(u(v)\) of \(\widehat Y\), viewed as an \(L^2\) random variable, therefore has
\[
                       \|u(v)\|_{L^2}^2\le C(1+|v|).
\]

For an elementary constancy argument take independent Poisson variables \(N_i^\pm\) with common mean \(b>0\), also independent of the field, and \(W_i=N_i^+-N_i^-\) in the four coordinate directions. Write \(\mathbb E_b\) for this auxiliary average. Harmonicity implies \(u(v)=\mathbb E_b u(v+W)\) in \(L^2\), by conditioning on the total number of jumps and iterating uniform neighbor averages. The growth bound gives convergence. Shifting the count \(N_i^+\) in the Poisson sum gives
\[
   u(v+\widehat i)-u(v)=
                 \mathbb E_b[(N_i^+/b-1)u(v+W)] .
\]
The norm of the right side is at most
\(b^{-1/2}\sqrt{C(1+|v|+\sqrt{8b})}\) by Cauchy–Schwarz. Letting \(b\to\infty\) proves constancy. The mixed components are odd under reflection and vanish. There could still be a spatially constant magnetic remainder.

To calculate the Gaussian cost, let \(\Pi\) be the orthogonal projection onto the closure of finite curls in the full lattice with ordinary counting measure. Define an extension \(E\) by setting \((Ef)_i=f_i/\sqrt2\) throughout the closed half-space and using the signed reflected value on the remaining faces. A fixed magnetic face occurs only once. Its contribution to the squared norm is \(|f_i|^2/2\), whereas an interior face contributes \(|f_i|^2\) from the two copies together. Thus \(E\) is an isometry. Its range is exactly the reflection-fixed subspace. It sends finite half-space curls to reflection-fixed full curls by extending the links in the same manner. Conversely symmetrizing any approximating sequence of finite full curls approximates a reflection-fixed curl by such extensions. Hence \(E\Pi_+=\Pi E\). In particular \(E e_i^w=(\delta_i+\rho\delta_i)/\sqrt2\), including fixed boundary faces because there the evaluation vector \(e_i^w\) has component two. We obtain
\[
           \mathbb E G_i G_j
              =\langle\Pi\delta_i,\delta_j\rangle
                      +\langle\Pi\rho\delta_i,\delta_j\rangle .      \tag{18}
\]

In each color the full curl projection is the Fourier multiplier \(d_1(k)d_1(k)^*/\sum_i|e^{ik_i}-1|^2\) away from the single zero frequency. The symbol of \(d_1\) is exterior multiplication by the vector of Fourier differences on one-forms. Its range has dimension three and the formula projects onto it. The orthogonal complement is the kernel of the adjoint multiplier, which verifies the closed range interpretation even at arbitrarily small nonzero frequencies. The trace per site is therefore nine counting the three colors. By permutation and translation symmetry each of the six orientations per color has diagonal \(1/2\). The Fourier multiplier is bounded and integrable. Its matrix entries between translated coordinates tend to zero with separation by the Riemann–Lebesgue lemma, also obtained by approximating the multiplier in \(L^1\) by trigonometric polynomials. Thus the second term in (18) on the diagonal tends to zero as the depth increases. At the initial plane it doubles the full magnetic covariance instead.

For every fixed \(k\), take the subsequential limit of \((Vk)^{-1}\mathbb E tS_{0:k}\). It is the average over \(j=0,\ldots,k-1\) of
\[
 \tfrac12\left(
     \sum_{\rm electric}\mathbb E|X_{j}|^2
       +\tfrac12\sum_{\rm magnetic}
                 (\mathbb E|X_{j}|^2+\mathbb E|X_{j+1}|^2)\right)
\]
with one spatial position and three-component norms per orientation. This uses spatial symmetry of the prices only. Substitute (16). The Gaussian part of the average tends to \(9/2\) as \(k\to\infty\) by (18) and the preceding trace computation. The constant magnetic part contributes exactly \(\tfrac12\sum_{\rm magnetic}\mathbb E|Y_0|^2\) at every depth. Bound (11) forces this last sum to vanish. We conclude that \(X=G\) and the half-space covariance is (18). At a boundary magnetic face it is the identity in color components.

The argument started with arbitrary choices of \(s\ge s_0\) and arbitrary subsequential limits along (1). All such limits agree. This proves the asserted uniform local convergence, including fixed joint moments by the patch estimates. It also rules out a random constant flux in this limit without assuming a particular distribution of finite-volume holonomies.

### 7. Self-averaging on two independent open arms

Let \(x,y\) be the ending and starting fields on **different independent arms**, both with law (5). By time reversal each endpoint has the same boundary marginal. For the three spatial orientations \(a\), write \(p_{v,a}\) for the plaquette based at spatial site \(v\). Then
\[
            \mathcal A(x,y)=\frac1V\sum_v\sum_{a=1}^3
                          t p_{v,a}(x)\,t p_{v,a}(y)
                     \longrightarrow \frac{27}{4}
                   \quad\text{in }L^2 .                            \tag{19}
\]
Indeed \(t p\) converges in moments on each finite patch to half the squared Gaussian color norm, by the identity for \(|X_t(p)|^2\) and Lemma C. Its boundary mean tends to \(3/2\) by (18). The two arms are independent, so the expected summand per site tends to \(3(3/2)^2\).

Here is the averaging argument, also used below. For any fixed block of spatial sites, average the site statistic over that block and call the average \(B_{\rm loc}\). Averaging its translates over the torus gives the full average exactly. Jensen and spatial translation symmetry imply, for any constant \(a\),
\[
           \mathbb E|\text{full average}-a|^2
                               \le\mathbb E|B_{\rm loc}-a|^2 .
\]
Take (1) first, keeping the block fixed. The right side tends to the corresponding second moment under two independent half-space Gaussian limits. For local polynomial functions of these Gaussian fields at bounded depths, the covariance of two translates tends to zero as the spatial displacement tends to infinity. Indeed all cross entries of (18) tend to zero, so the joint Gaussian law tends to the independent product, with convergence of moments. Thus the variance of the limiting block average tends to zero as the block side increases. For example split pairs at a fixed large separation, count the bounded-distance pairs as a vanishing fraction and then use the small covariance away from them. This proves (19) by taking \(a=27/4\). No concentration theorem at a growing block size in the original cylinder has been assumed.

We record the same reasoning for spatially translated observables supported on a fixed finite set of boundary links. Suppose each observable is separately site-gauge-invariant on \(x,y\), and in a local tree gauge the scaled versions converge in joint moments on every fixed set of translates to polynomials in finitely many linear curls of the two Gaussian fields. Suppose the limit is the translate of a single such polynomial, with the same coordinate convention at every site. Then its full spatial average minus its mean tends to zero in \(L^2\). This follows by the same two limits. The gauge and moment conditions for the particular observables to be used next are verified in Section 8.

### 8. Centered seam interactions

We state the inputs from the connected expansion of YM-R281 explicitly. With \(Q=D e^{-3s}\le Q_*\), write \(c_s=\sum_{j\ge4} c_{s,j}\) by the Taylor degree of the selected link factors in the log of the seam. Each term is the four-term difference at \((x,y),(x,\mathbf1),(\mathbf1,y),(\mathbf1,\mathbf1)\) of the log coefficients of degree \(j\). They are sums over connected edge supports \(E\) with no leaves and \(|E|\le j\), separately invariant in the two link fields. For fixed degree the contributions are smooth in the local fields, continuous with all fixed derivatives in \(s\) on compact positive intervals, and computed from the links of the support only. This follows from the finite coefficient formula YM-R281 (6), which uses integrations over independent site spins and a formal log at constant term one.

For \(4\le j<n\) the absolute value of \(c_{s,j}\) is bounded by a bilinear sum of the nonnegative plaquette prices with a nonnegative matrix of row and column sums at most \(C j^{18}Q^j\). This is the termwise bound in YM-R281 (7). The total contribution from \(j\ge n\) is bounded in absolute value by \(8VQ^n\). In particular with the stated \(C_1\) of that note the row and column sums for the full bilinear majorant of the nonwinding part are at most \(C_1Q^4\).

Fix \(A<\infty\) and consider any sequence in (1) with \(s\ge s_0,\ \alpha_s\le A\). The first boundary moment is \(O(1/t)\) uniformly, by Lemma C, or by (8) of YM-R281 using \(\log t=o(r)\). By the **independence of the two input arms**,
\[
 \mathbb E\left|\sum_{j>J} c_{s,j}(x,y)\right|
     \le 8VQ^n + C\frac{VQ^4}{t^2}
                     \sum_{j>J}j^{18}Q^{j-4}\qquad(4\le J<n).       \tag{20}
\]
Here \(VQ^4/t^2=D^4\alpha_s\) is bounded. Also \(VQ^n\le n^3 2^{-n}\). Hence expectation of the tail is uniformly small in the limit as \(J\to\infty\).

First suppose \(s\to\infty\). Only degree four is needed in (20). Every leafless connected support of four edges is an elementary spatial square since \(n\ge8\). In the log coefficient there is no contribution from products of lower positive degrees, all of which vanish by the absence of a smaller cycle. On the four chosen edges the leading part of the heat expansion is the product of the degree-one spherical projection kernels times \(e^{-12s}\). Integrating the site rotations restricts that product projection to its site-invariant part. This part is rank one on the square with normalized eigenfunction
\[
                          f_p(x)=\operatorname{Tr}(U_p(x)).
\]
In fact a tree gauge on three edges reduces an invariant function to a class function on the last edge. In the product degree-one space this must be a conjugation-invariant real linear coordinate of a unit quaternion, proportional to its real part. Conversely \(f_p\) belongs to this space because it is linear in each link or its inverse separately. Its squared norm is one by the Haar distribution of the holonomy and variance \(1/4\) of a real coordinate on the sphere. Thus the leading kernel is \(e^{-12s} f_p(x) f_p(y)\). Subtracting the separate parts gives exactly \(4e^{-12s}p(x)p(y)\).

The remaining degree-four terms on that square have derivatives up to order four bounded by \(C e^{-17s}\). In at least one factor the harmonic degree is at least two with eigenvalue at least eight, while the other three factors start at three. The differentiated sphere series used in YM-R281 Section 3 gives this bound uniformly for \(s\ge s_0\). The difference in each argument has zero first derivative at the identity by independent conjugation. In a tree gauge on the square, its only remaining chord is the plaquette holonomy. Its angular distance to identity is at most \((\pi/2)\sqrt{2p}\). Twice integrating in each argument as in YM-R281 Section 4 bounds the subtracted remainder by \(C e^{-17s}p(x)p(y)\). Hence the total expected absolute remainder here is \(O(Ve^{-17s}/t^2)=o(1)\). The degree tail in (20) with \(J=4\) is \(o(1)\) as \(Q\to0\). We have proved
\[
              c_s(x,y)=4\alpha_s\mathcal A(x,y)+o_{L^1}(1)
                         =27\alpha_s+o_{L^1}(1)                     \tag{21}
\]
along every such sequence.

For (2) we also need the case of bounded \(s\). Pass to a subsequence with \(s\to s_\infty\ge s_0\). Now \(V/t^2\) is bounded since \(\alpha_s\le A\). At each fixed degree \(j\) the supports for large \(n\) are translates of finitely many fixed edge patterns. One can count per site by rooting a support at every one of its vertices and weighting it by the inverse number of those vertices. Each rooted pattern fits a fixed box, including translates across a periodic seam. We verify
\[
                      c_{s,j}-\mathbb E c_{s,j}\to0
                                  \quad\text{in }L^2 .              \tag{22}
\]

For a single rooted pattern fix a spanning tree and rotate to the identity on the tree, in each argument separately. Each remaining chord is a fixed loop in a fixed patch. The jointly scaled logs of the chords, using shortest paths in the group and an arbitrary value of the correct length at an antipode, converge in local moments to finite linear combinations of the curvature limit in the common frame of Lemma D. To see this, fill each loop by elementary faces inside a fixed box, writing the product as a finite product of their transported holonomies or inverses. Expanding that product to first order gives the oriented sum of the transported imaginary parts, with \(O(t^{-1/2})\) error in every fixed moment after scaling. The log differs from the imaginary part by \(O(|U-1|^2)\) near identity. The same bound with a larger constant holds away from identity by boundedness of the shortest log and a positive lower bound on \(|U-1|\) there. For a finite list of supports one may transport each root to the common origin by a fixed path. Simultaneous conjugation on that support and in that argument preserves its scalar coefficient. Changing any of the fixed paths costs \(o(1)\) after scaling as in Lemma D. Choosing the same translated fillings at each site therefore produces translated polynomials in the limiting face variables. This step does not assume that unrelated color frames are independently distributed.

For the smooth support coefficient in these chord coordinates, the first derivative at the flat first argument is zero for every second argument by simultaneous conjugation in the first argument alone. The reverse statement holds as well. The four-term subtraction therefore starts at order two in each argument. More explicitly move the chord logs from zero to their values by two straight radial parameters and integrate the mixed second derivative in each parameter with weight \((1-u)(1-v)\) on the unit square. After multiplication by \(t^2\) the four directional factors are the scaled chord logs. The remaining fourth differential converges to the corresponding differential at the identity at \(s_\infty\), with the parameter weight integrating to \(1/4\). This gives a polynomial of degree two in each set of limiting chord variables. Uniform boundedness of the fourth differential on the compact ranges of the logs and heat times, and all fixed moment bounds on the scaled chord logs, justify passage in every fixed moment, also on finitely many translates. Applying Section 7 to the \(t^2\)-scaled pattern contributions proves (22) since \(V/t^2\) is bounded and there are finitely many rooted patterns at this degree.

Combining (20) and (22) yields \(c_s-\mathbb E c_s\to0\) in \(L^1\) for bounded heat times on the indicated subsequence. The same follows from (21) on sequences tending to infinity. Every sequence under consideration has a subsequence of one of these two types. Consequently
\[
          \mathbb E|c_s(x,y)-a_s|\to0,\qquad
                    a_s=\mathbb E c_s(x,y),\qquad |a_s|\le C_A      \tag{23}
\]
uniformly when \(\alpha_s\le A,\ s\ge s_0\) along (1). The absolute bound follows from the same estimate as (20) including degree four.

### 9. From the independent-arm comparison back to traces

We still need uniform integrability. In particular one cannot replace a log interaction by its mean just because (23) holds. We use the endpoint bound of YM-R281 (8) with its actual \(F_s\) factors. At either endpoint of one arm,
\[
  \log\mathbb E_{\nu_s} e^{\sum_p z_p p(x)}
            \le C_2\epsilon\sum_p z_p,\quad 0\le z_p\le1/12,
 \quad C_2=400,\qquad \epsilon=(1+(\log t)/r)/t
\]
for \(t\ge1\). In particular \(\epsilon\sim1/t\). Let \(Y(x,y)=\sum M_{pp'}p(x)p'(y)\) denote the positive bilinear majorant in YM-R281 (7), with row and column sums at most \(C_1Q^4\). By applying the preceding estimate first at \(x\) given \(y\) and then at \(y\), one obtains
\[
      \log\mathbb E e^{4Y(x,y)}
             \le 4 C_2^2\epsilon^2\sum_{p,p'}M_{pp'}
             \le12 C_1 C_2^2 V\epsilon^2 Q^4 .
\]
Indeed the first coefficients are at most \(8 C_1Q^4\) and the second at most \(4 C_2\epsilon C_1Q^4\). Since \(Q_*^4\le1/(24C_1 C_2)\) and \(\epsilon\to0\), both are at most \(1/12\) on a tail. Together with the bounded \(8VQ^n\) error this controls \(\mathbb E e^{4|c_s(x,y)|}\) uniformly at bounded \(\alpha_s\).

For \(q=2,4,6\) take independent arms \((x_i,y_i)\) with joint law \(\nu_s\) on each arm, using their two endpoint fields in order. The trace identity of YM-R281 (5) gives
\[
               Z_q(s)=J_s^q\mathbb E
                  \exp\!\left(\sum_{i=1}^q c_s(y_i,x_{i+1})\right),
                         \qquad x_{q+1}=x_1 .                       \tag{24}
\]
Each term involves distinct arms, including at \(q=2\). The terms themselves may be dependent. Split the seams into odd and even sets. Within each set the arm pairs are disjoint and independent. Cauchy–Schwarz between the two sets and the fourth exponential bound just proved give a uniform second moment for the exponential in (24). By (23) the exponent minus \(q a_s\) tends to zero in \(L^1\). Its exponential after subtracting \(q a_s\) tends to one in probability and is uniformly integrable since \(|a_s|\le C_A\). Thus
\[
                   \log Z_q(s)=q(\log J_s+a_s)+o(1)                 \tag{25}
\]
uniformly on this range. In (21) this is exactly (3).

Now \(0\le\log N(s)\le2\log Z_2(s)-\log Z_4(s)\) by positivity and the top eigenvalue bound on \(Z_4\). The right side tends to zero. Also \(\log(1+C(s))=\log Z_2(s)+\log Z_6(s)-2\log Z_4(s)\to0\). The same \(J_s\) and \(a_s\) occur in all three traces, so both cancel. This proves (2). In (4), \(s\to\infty\) and \(\alpha_s\le e^{12B}\). The consequence for the earlier crossings follows from (2) for each fixed \(B\), without interchanging a limit in the heat time with the ordinary cylinder limit.

## Not done / not checked

GAP: The proof gives no control for a general sequence with \(\alpha_s\to\infty\) and no rate on the block average in Section 7. The uniform integrability argument uses a constant depending on the fixed upper bound for \(\alpha_s\). In particular a choice of \(B\) growing at a prescribed rate in (4) is unsupported. The open-cylinder Gaussian law concerns finite lattice neighborhoods. It does not show that the physical-scale transfer is Gaussian, that the finite seed occurs, or that a continuum mass gap exists.

## Resume here

For independent checks, first compare the bulk constants and boundary conditions in Lemmas A and B. Test the first-\(k\) spatial softening with both tilt fields present in Lemma C. Check the reflected adjoint identity, the possible constant magnetic mode, and its price in Lemmas D and E. Finally verify the degree-four projection and the independence used in (20) and (24). A further advance on the remaining interval would require control of fluctuations or of the centered exponential at growing \(\alpha_s\).
