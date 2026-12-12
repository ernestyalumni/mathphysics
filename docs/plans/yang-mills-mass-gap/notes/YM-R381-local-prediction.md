# YM-R381 | Predicting a block average of the temporal transport from two caps

## Result

Use the four-dimensional periodic fundamental \(SU(2)\) Wilson probability \(\mu_N\) with product probability Haar, unit quaternions and face price \(1-\operatorname{Re}U_p\) at coupling \(t\). Let \(L=\log t\). Take integers
\[
                  \sqrt L\le b\le c_0\sqrt t,\qquad
                  N_i\ge16b,\qquad H=2b                            \tag{1}
\]
with \(c_0>0\) sufficiently small and \(t\) sufficiently large. Choose a slab with lower and upper spatial fields \(U^-,U^+\) at distance \(H\). Use \(g_x\) for the temporal transport between them at spatial vertex \(x\). On the spatial torus use products of half-open intervals of integer lengths in \([b,2b]\) as blocks. For face neighbors \(B,C\) use lifts in which they abut, including across a period seam.

Section 1 defines cap frames \(\omega^\pm_{B,x}\) for every field. For \(x\in B,y\in C\), with \(U^\pm_{xy}\) the ordered spatial transports, put
\[
 \begin{aligned}
   R_{B,x}&=\omega^-_{B,x} g_x(\omega^+_{B,x})^{-1},
     & M_B&=|B|^{-1}\sum_{x\in B} R_{B,x},\\
   P^\pm_{xy}&=\omega^\pm_{B,x} U^\pm_{xy}(\omega^\pm_{C,y})^{-1},
     & \mathcal L_{BC}w&=\mathop{\rm avg}_{x\in B,y\in C}
                             P^-_{xy}w(P^+_{xy})^{-1}.
 \end{aligned}                                                       \tag{2}
\]
The real linear map \(\mathcal L_{BC}\) on quaternions is a contraction determined by the caps alone. Our proposed bound is
\[
       \boxed{\displaystyle
          \mathbb E_{\mu_N}\,t\,|M_B-\mathcal L_{BC}M_C|^2\le C .}    \tag{3}
\]
This is an averaged error under the full stationary law. There is no uniform estimate conditional on realized caps, on the value of \(M_C\) or on a successful local record. Actual stationary averages suffice to charge a successive description of the \(M_B\) at resolution \(t^{-1/2}\). The use of averages in both entries of \(\mathcal L_{BC}\) matters.

## Labels

**conjectured**. Paper argument for independent review, conditional on YM-R374 (1)–(3) and its pressure and chart inputs at cube side \(4b\) and \(A=2\). We also use its fixed-angle concentration argument, the angular chart of YM-R326 and YM-R351 and the Jacobian formula of YM-R327. No measurements or formal replay.

## Evidence

### 1. Define the same frames on good and exceptional fields

Use a fixed order of the spatial axes for all ordered paths between lifted sites, allowing signed runs. On each cap separately use the **closed** block with the extra upper endpoints, and fix its lower corner \(p_B\). At the initial corners \(v\) take \(\omega_{B,v}=U_{p_B,v}\). Refine the intervals of lengths \(n_i\) at the positions \(\lfloor j n_i/2^k\rfloor\) from their lower ends, retaining distinct positions, up to \(K=\lceil\log_2(2b)\rceil\). Retain all old frames. For a new point \(x\) with multilinear corner weights \(\lambda_v(x)\) in a parent cell put
\[
      Z_x=\sum_v\lambda_v(x)\omega_{B,v}U_{v,x},\qquad
      \omega_{B,x}=
       \begin{cases}
           Z_x/|Z_x| & |Z_x|\ge1/2,\\
           U_{p_B,x}& |Z_x|<1/2 .
       \end{cases}                                                   \tag{4}
\]
Only face corners and paths in the face occur on a shared face. This is YM-R345 (7) against the identity connection with an explicit extension to every field.

A gauge change \(h\) at the sites acts on the frame by \(h_{p_B}\omega_{B,x}h_x^{-1}\) on the corresponding cap, even in the second case. Thus \(M_B\) transforms by left and right multiplications at the two roots of \(B\), and \(\mathcal L_{BC}M_C\) transforms in the same way. In particular \(d=|M_B-\mathcal L_{BC}M_C|\) is gauge invariant. The closures of the two blocks, the intervening ordered paths and the slab all lie in one lifted closed cube of side \(4b\). Use the score \(f=1+td^2\le1+4t\le t^2\). It suffices by YM-R374 to show in its unweighted local chart on the auxiliary periodic box \(D=(8b)^4\) that
\[
                   \big(\mathbb E_a f^{32}\big)^{1/32}
                                          \le C e^{z/128}.          \tag{5}
\]
This must hold for all translations and coordinate reflections of the score. A reflection carries along the chosen paths, roots, interpolation weights and lower and upper cap labels. In the proof we allow either direction of each axis with all parallel copies of a path oriented consistently.

### 2. Fixed-angle estimates and a bound on mean commutators

Let \(W=(8b)^4\) denote the auxiliary volume. Set \(A_i=e^{a_i}\) and
\[
       S_0=S_a(0)=2W\sum_{i<j}
                       |\operatorname{Im}A_i\times\operatorname{Im}A_j|^2,
                   \qquad z=t S_0 .
\]
Here \(a\in\mathcal A\) is in the angular domain of YM-R374, so \(\max_i 8b|a_i|<0.55\pi\) and \(a\) lies in the specified tube about collinear tuples. All expectations in Sections 2–4 are for the normalized conditional measure \(\nu_a\) on the **unweighted** transverse chart. Its field has positive links \(e^{v_{x,i}}A_i\) and its density is proportional to \(e^{-t S_a(v)}J(a,v)\) on the fixed fifth-norm ball of YM-R351. The slice has ordinary divergence zero and zero mean in each orientation. In particular the domain of integration in \(v\) does not change when differentiating in \(a\). There is no handle weight.

Write \(\Delta\) for the positive ordinary lattice Laplacian with constants omitted, and \(\|\cdot\|_-\) for the norm after slice projection and application of \(\Delta^{-1/2}\), using counting norms. The chart has negative log Hessian at least \(c t\Delta\). We use the variance inequality and the exponential version of YM-R374 (16),
\[
 \operatorname{Var}_a F\le (C/t)\mathbb E_a\|\nabla_v F\|_-^2,\qquad
 \|F-\mathbb E_a F\|_{L^p(\nu_a)}
                       \le C_p t^{-1/2}\sup_v\|\nabla_v F\|_- .       \tag{6}
\]
Take scalar components in vector estimates. The ordinary inverse has bounded diagonal in four dimensions. In particular \(\mathbb E_a|v_i|^p\le C_p t^{-p/2}\) for each link entry, by translation invariance and removal of constants. For any straight signed run \(\gamma\) of length \(1\le l\le4b\), denote the ordered products by \(H_\gamma\) in the chart field and \(A_\gamma\) in the constant field. By YM-R374 Section 5,
\[
       \Pr_a\{|H_\gamma-A_\gamma|>u\sqrt{l/t}\}\le C e^{-cu^2}.      \tag{7}
\]
In particular \(\|H_\gamma-A_\gamma\|_{L^p}\le C_p\sqrt{b/t}\) also for a path of a fixed bounded number of such runs, by the unit product inequality.

The following additional estimate addresses the **bias** in a commutator. With \(\mathcal H_\gamma(a)=\mathbb E_a H_\gamma\) for any of those paths, we show
\[
 \left\|\partial_a\mathcal H_\gamma\right\|\le C b,\qquad
 \left|\mathcal H_\gamma\mathcal H_{\gamma'}
            -\mathcal H_{\gamma'}\mathcal H_\gamma\right|
                                                  \le C\sqrt{S_0}.  \tag{8}
\]
Even the first bound is for the full fixed-angle mean, including the variation of the normalized transverse measure.

#### 2.1. A derivative of the conditional density

Fix a unit direction in the tuple \(a\) and denote that derivative by a dot. For \(\Phi=tS_a-\log J\) we claim
\[
                   \operatorname{Var}_a\dot\Phi\le C W .             \tag{9}
\]
In \(\nabla_v\dot S_a\) the constant-in-\(v\) term is removed by the slice projection, by translation invariance. The linear term has Fourier symbol bounded by \(C \rho(k)\) on nonzero modes, \(\rho(k)^2=4\sum_j\sin^2(k_j/2)\). Indeed before projection the local finite stencil of \(\partial_a S_a''(0)\) has uniformly bounded first derivatives in \(k,a\), and its symbol vanishes at \(k=0,a=0\). This last value differentiates the constant-link price on constant increments, where the action begins in degree four in \((a,v)\) by the commutator formula. Now \(|a|\le C/b\le C'\rho(k)\). The nonlinear remainder at a link is bounded by \(C\) times the sum of \(|v_i|^2\) in its fixed finite neighborhood, by smoothness. Applying \(\Delta^{-1/2}\) to the linear part uses the symbol estimate, and on the remainder costs at most \(Cb\). The second and fourth entry moments after (6) give
\[
             \mathbb E_a\|\nabla_v\dot S_a\|_-^2
                                      \le C(W/t+b^2 W/t^2).
\]
By (6) this gives \(\operatorname{Var}_a(t\dot S_a)\le C W\).

For the log density use the mean-zero gauge matrix \(M\) of YM-R327 Section 5, also YM-R360 (3), with output at link \(i=(x,j)\)
\[
    \xi_x-\operatorname{Ad}(e^{v_i}A_j)\xi_{x+j}
                      +L_{v_i}w_i+\operatorname{Ad}(e^{v_i})L_{a_j}h_j .
\]
Here \(L_s\) is the right-trivialized exponential differential, \(\xi\) has zero mean, \(w\) is on the same slice as \(v\), and \(h\) is a constant tuple. The pinning factor is independent of \(v,a\) by the simultaneous conjugation shear on the slice. Use the Hilbert input norm with squares \(\|\nabla\xi\|_2^2+\|w\|_2^2+W|h|^2\), and counting output norm. The inverse has uniformly bounded norm. At \(v=0\) this follows from the Fourier estimate of YM-R351 Section 3 in second norm. The perturbation on \(\xi\) is bounded by \(C\|v\|_4\|\xi\|_4\le C'\epsilon\|\nabla\xi\|_2\) by the ordinary four-dimensional Sobolev bound and the fifth-norm domain, with \(\epsilon\) its small radius parameter. The other columns use \(\|v\|_\infty\le C\epsilon b^{-1/5}\). Also \(\|\xi\|_\infty\le C\|\nabla\xi\|_2\) by the bounded inverse diagonal.

For any increment \(p\) of \(v\), the rows of \(\dot M,M'[p],\dot M'[p]\) have norms bounded by \(C,C|p_i|,C|p_i|\), respectively. Thus
\[
     |(\partial_v\partial_a\log J)[p,\dot a]|
                        \le C\sqrt W\,\|p\|_2 .
\]
Indeed in the trace with one mixed derivative of \(M\) sum the row bounds after composing with \(M^{-1}\). In the trace of the product of the two first derivatives composed with \(M^{-1}\) use their Hilbert–Schmidt norms \(C\sqrt W,C\|p\|_2\). After the further \(Cb\) bound on \(\Delta^{-1/2}\), (6) gives variance at most \(C b^2 W/t\le C'W\). This proves (9).

#### 2.2. Use all translations before taking the covariance

Replace \(H_\gamma\) in the definition of \(\mathcal H_\gamma\) by its average \(\overline H_\gamma\) over all \(W\) translations. Its expectation is unchanged at every \(a\). Every link occurs with multiplicity at most \(C b\) in these paths, counting repeated visits. Thus each entry derivative of the average is at most \(C b/W\) and its counting gradient norm at most \(C b/\sqrt W\). This gives \(\|\nabla_v\overline H_\gamma\|_-\le C b^2/\sqrt W\le C'\). Differentiating the normalized mean gives
\[
       \dot{\mathcal H}_\gamma=
                \mathbb E_a\dot{\overline H}_\gamma
                  -\operatorname{Cov}_a(\overline H_\gamma,\dot\Phi).
\]
The first term is bounded by \(C b\) by the product rule. The covariance is \(O(\sqrt{W/t})=O(b)\) by (6), (9) and (1). The derivatives under these finite-dimensional integrals are allowed by smoothness on the fixed bounded domain and the uniform inverse estimate. This proves the first part of (8).

At \(a=0\) the mean transport is real by simultaneous conjugation symmetry. Therefore \(|\operatorname{Im}\mathcal H_\gamma|\le C b|a|\) by the radial segment. For \(a\ne0\) choose a unit line direction \(n\) minimizing \(\delta^2=\sum_i |a_i-(a_i\cdot n)n|^2\). Projecting each \(a_i\) to this line gives a collinear tuple \(\widetilde a\), and the segment from \(a\) to \(\widetilde a\) stays in the angle domain since the component norms and distance bound can only decrease. At \(\widetilde a\) the mean imaginary part is parallel to \(n\) by rotations fixing \(n\). The component perpendicular to \(n\) at \(a\) is thus at most \(Cb\delta\). Applying the two bounds to two paths and using the imaginary cross product gives a commutator of size at most \(C b^2 |a|\delta\). Projection on a longest \(a_i\) provides the competing bound
\[
                   |a|\delta\le C
                         \left(\sum_{i<j}|a_i\times a_j|^2\right)^{1/2}.
\]
Since \(\sin|a_i|/|a_i|\) is uniformly bounded below and \(W\asymp b^4\), this finishes (8).

### 3. Compare the frames to constant-field paths

It remains to prove (5) for \(z\le256L\), since outside that range the pointwise bound \(t^2\) suffices. On the constant field, swapping two runs of lengths \(l,l'\) costs at most
\[
           2 l l'|\operatorname{Im} A_i\times\operatorname{Im} A_j|
                         \le C(ll'/b^2)\sqrt{S_0}                     \tag{10}
\]
by the sine multiple inequality, including negative orientations. Combining runs in the same direction is exact. Write \(\Omega_{B,x}=A_{p_B,x}\) for the ordered spatial transport. We claim for both caps and all vertices, uniformly,
\[
         \|\omega^\pm_{B,x}-\Omega_{B,x}\|_{L^{128}(\nu_a)}
                            \le C\alpha,\qquad
                       \alpha=\sqrt{b/t}+\sqrt{S_0}.                 \tag{11}
\]
The same statement holds for \(C\).

First take the event on which each nonempty straight run used in (4), including the initial paths, is within \(C_1\sqrt{l L/t}\) of its constant product. Its complementary probability is at most \(t^{-300}\) by (7) with a sufficiently large fixed \(C_1\), since the lists have polynomial length in \(t\). For scale \(s_k=2b/2^k,\ k<K\), a parent side is at most \(C s_k\). By (10),
\[
             |\Omega_{B,v}A_{v,x}-\Omega_{B,x}|
                                         \le C(s_k/b)\sqrt{S_0},
\]
by moving the short appended runs past the initial runs. Thus if \(e_k\) is the maximum old error at level \(k\), each unit summand in (4) differs from \(\Omega_{B,x}\) by at most
\[
                    d_k=e_k+C(\sqrt{s_k L/t}+(s_k/b)\sqrt{S_0}).
\]
Then \(|Z_x|\ge1-d_k^2/2\) by the real inner product with \(\Omega_{B,x}\). For a unit \(u\) one has \(|Z/|Z|-u|\le|Z-u|/\sqrt{|Z|}\) by expanding squares. Therefore the normalization loss is at most \((1-d_k^2/2)^{-1/2}\) while \(d_k\) is small. The initial error and sum of all additive increments are bounded by \(D_*=C'(\sqrt{bL/t}+\sqrt{S_0})\) by geometric summation. Since \(K D_*^2=o(1)\) uniformly, induction gives \(e_k\le2D_*\), all normalizers at least \(3/4\) and product of the losses at most two. Indeed these estimates up to a previous level bound each next \(d_k\) by \(3D_*\), and the product by \(\exp(C K D_*^2)\).

Now take the \(128\)-norm with the indicator of this event at each vertex. Use the deterministic upper bounds for the losses just obtained, and the convex combination of the old errors and run errors in (4). For each new vertex the weighted old contribution is at most the **maximum of the old norms**. Each new run increment has norm \(O(\sqrt{s_k/t})\) by (7), and the deterministic swap term is unchanged. Thus the recursion for the maximum of these norms gives \(C\alpha\) by geometric summation without \(L\). The exceptional event costs at most \(2t^{-300/128}\) by boundedness. This proves (11) without any independence between the frame and its paths.

### 4. Average the linear error on all paths between the two blocks

Use \(\|\cdot\|_p\) here for \(L^p(\nu_a)\) of the Euclidean quaternion norm. By (7), (10) and (11),
\[
       \|P^\pm_{xy}-A_{p_B,p_C}\|_{128}
            +\|R_{C,y}-A_{\rm time}^{\,\pm H}\|_{128}
                                                           \le C\alpha .
                                                                         \tag{12}
\]
The time sign is the common direction of the transported slab. Indeed after replacing the paths by their constant-field products, concatenate and reorder the bounded list of runs. The spatial displacements in \(R_{C,y}\) cancel, and in \(P^\pm_{xy}\) they are the displacement from one root to the other. All lifts here are fixed. The estimates also hold with \(R_{C,y}\) averaged over \(y\).

In \(\mathcal L_{BC}M_C\) replace \(M_C\) **inside** the average in (2) by \(R_{C,y}\). The resulting change has \(64\)-norm at most \(C\alpha^2\). In fact the part multiplying \(R_{C,y}-M_C\) by the same constant-field root transports on both sides sums to zero. For the remainder use (12) and Hölder with exponents 128 in each factor. With this replacement the difference from \(M_B\), taken in the order \(M_B\) minus the new prediction, is exactly
\[
      \mathop{\rm avg}_{x,y}
         \omega^-_{B,x}\,[g_x U^+_{xy}-U^-_{xy}g_y]\,
                            (U^+_{xy})^{-1}(\omega^+_{B,x})^{-1}.
\]
The bracket has \(128\)-norm at most \(C\alpha\) by (7), (10). Replacing the exterior factors by constant products costs at most \(C\alpha^2\) in \(64\)-norm by (7), (11) and Hölder. We have reduced to
\[
        F=\mathop{\rm avg}_{x,y}
          \Omega_{B,x}\,[g_x U^+_{xy}-U^-_{xy}g_y]\,
                            A_{xy}^{-1}\Omega_{B,x}^{-1}.             \tag{13}
\]
No derivative of a frame or of a success indicator occurs.

At each pair \(x,y\) the two temporal products have the same mean by translation invariance on \(D\), as do the two parallel spatial paths. Replacing each of the two product expectations inside the bracket by the product of means has error at most \(C b/t\) by Cauchy and (7). The difference of the products of means is exactly a commutator of the type (8). Thus
\[
                           |\mathbb E_a F|
                                         \le C(b/t+\sqrt{S_0}).      \tag{14}
\]

For the fluctuations in (13) each differentiated factor within a path costs at most a constant. A temporal edge can occur only with the specified \(x\) or the specified \(y\), with fraction \(O(b^{-3})\) of all pairs and at most \(O(b^4)\) possible edges. Its part of the gradient thus has counting norm \(O(1/b)\), costing \(O(1)\) in the dual norm by \(\|\Delta^{-1/2}\|\le C b\). On either cap, at an edge along one direction the two other coordinates of the ordered path are fixed to their corresponding values at \(x\) or \(y\), according to which runs came earlier. Under the **counting average** the six endpoint coordinates are independent and each is uniform on an interval of length at least \(b\). Thus a cap edge occurs with fraction at most \(C b^{-2}\), on at most \(C b^3\) edges. This gives counting gradient norm at most \(C b^{-1/2}\) on each cap. For data on one cap the scalar inverse Laplacian restricted there has operator norm at most \(C b\), since its multiplier at spatial frequency \(k\) is
\[
               (8b)^{-1}\sum_{\substack{p\ {\rm temporal}\\(k,p)\ne0}}
                             (\rho(k)^2+\rho(p)^2)^{-1}\le C b .
\]
Use the one-dimensional inverse-square sum for nonzero \(p\) and the gap for \(p=0,k\ne0\). Slice projection only decreases this quadratic bound since it commutes with the scalar inverse. Consequently each cap contribution also costs \(O(1)\) in the dual norm. By (6)
\[
                     \|F-\mathbb E_a F\|_{64}\le C/\sqrt t .         \tag{15}
\]
This argument uses uniform pairs only for deterministic path counting. It assumes no independence of link fields.

Combining (12)–(15) gives
\[
     \|d\|_{64}\le C(t^{-1/2}+b/t+\sqrt{S_0}+\alpha^2)
                                     \le C(1+\sqrt z)/\sqrt t
                                          \qquad (z\le256L).
\]
Here \(b\le c_0\sqrt t\) and \(S_0=z/t\le1\) for large \(t\) in this range. The left side of (5) is at most \(C(1+z)\le C'e^{z/128}\). All bounds allow the prescribed reflected placements since only the orientations change, with the two copies of each type of path still parallel. Applying YM-R374 (3) at side \(4b\) proves (3) under its stated inputs.

## Not done / not checked

GAP: The local comparison and its pressure and angular inputs require independent review. The auxiliary conditional law is only used to verify (5). The conclusion averages over the original stationary law and permits a random error correlated with all success decisions. This estimate gives no conditional concentration at every exterior, no long-time mixing theorem and no physical mass gap.

## Resume here

Check the normalization and domain in (9), the translation average in the angle derivative and the collinear projection in (8). Verify the cancellation in the replacement of \(M_C\), then the two different congestion counts in (13)–(15). A coding argument must average its entropy cost under the stationary law while preserving its own posterior curvature bounds.
