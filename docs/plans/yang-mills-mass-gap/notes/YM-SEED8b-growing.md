# YM-SEED8b. A growing-width obstruction from retained Wilson curvature

## Result

Use the unselected four-dimensional Wilson law and the exact retained exchange of SEED8. Let d denote the anchor separation of the two retained boundaries, so \(d-1\) layers are integrated. For \(s,\beta\to\infty\) the maximal mean accepted mass tends to zero whenever
\[
              1\le d=o\!\left(\min(\beta^{1/10},s^{1/3})\right).      \tag{1}
\]
This includes growing buffers. It allows exact joint restoration of everything between the two boundaries. The witnesses are bounded functions of spatial plaquettes and transporters **within each retained face separately**. Even consistent gauge changes of the retained patches leave them unchanged.

More precisely, for any sufficiently large integer scale R with \(1\le d\le R,\ s\ge C_0 R^3\),
\[
       \alpha_{\max}\le
       C\left[R^{-1/2}+R^5/\sqrt\beta+(R^3/s)^3\right].              \tag{2}
\]
Constants can depend on one fixed smooth test. The result excludes this retained assignment for the small label-product test at the indicated separations. At the physical separation \(j-i\ge s/2\) it gives no obstruction and no upper bound on the binary cost.

## Labels

**Conjectured** pending independent paper review. Conditional on the ordinary single-face moment of SEED4 (6). The argument is on paper, with no runs. No general Gaussian approximation on growing boxes is assumed.

## Evidence and relation to the local limit

SEED8 at 7d3b70910 gives the disintegration, optimal accepted mass and a different proof at fixed d and bounded positive coupling. R267 §§1–4 and its review R267r supply the method of framed curvature and its fixed-patch Gaussian interpretation. We use their coordinate variations directly at finite cutoff. A high spatial difference and a finite-range approximate Hodge decomposition control the residual for the particular growing probes. This avoids applying a fixed-patch weak limit with a varying test. The first-action asymptotic of R161b is not needed here. A same-family reader checked the proposed scaling and the issue of the frame paths during derivation.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 7d3b70910:"$N/YM-R267-local-limit.md" | grep -n '^###'
git show 7d3b70910:"$N/YM-SEED4-first-mask.md" | sed -n '90,95p'
git show 7d3b70910:"$N/YM-SEED8-buffer.md" | grep -n '^###'
~~~

### 1. Two parallel spatial probes

On the \(4s,8s,8s,8s\) torus take the ordinary density proportional to \(e^{-\beta S}\) against independent positive-link Haar, where \(S=\sum_f(1-\operatorname{ReTr}U_f/2)\). Time is coordinate 0. With \(B_k=[-k,s-1+k]^4\), retain the links anchored in \(B_i\) and those outside \(B_{i+d-1}\), for the allowed \(0\le i\le s/4\) and \(i+d\le j\le s\) of SEED8. The involution exchanges the two inner copies and leaves both exteriors. Denote the product retained law by A and its image by \(A'\). Then \(\alpha_{\max}=1-\operatorname{TV}(A,A')\) by SEED8 (3). The sign and noise have been marginalized. This identity holds for all heat times because the observation travels with the selected inner field.

Use local time zero on the positive time face of \(B_i\). Choose a spatial center on it and the corresponding one at time d. Lift the neighborhood to integer coordinates about the first center. Use coordinate paths from the root, first in time and then in spatial order, with signs chosen according to displacement. For each vertex v let \(g_v\) be the transport to v along its path. Write
\[
 U^g_{vw}=g_v U_{vw}g_w^{-1},\qquad
 F(f)=\sqrt\beta\,\operatorname{Im}(g_v U_f g_v^{-1})\in\mathbb R^3
\]
for a face based at v. We use the unit quaternion convention. Only a neighborhood of max radius \(C_1 R^3\) is used. Take \(C_0\) large enough for all such neighborhoods to lift without winding. The whole neighborhood need not be retained.

Let \(A_{\rm sp}\) be the positive nearest-neighbor scalar Laplacian in the three spatial coordinates. Choose a nonnegative, nonzero smooth bump \(\psi\) supported in the open unit spatial cube about the origin. Take the real spatial 12-face cochain on time t, zero elsewhere,
\[
 h_t(t,x)=R^{-1}(R^2 A_{\rm sp})^3\psi(x/R),\qquad
                     t\in\{0,d\}.
\]
The differences act on the sampled bump. Set \(V_t=\sum_f h_t(f)F(f)\), and use the bounded observable
\[
         L_t=\int_{S^2}\cos(n\cdot V_t)\,d\sigma(n)
\]
with probability surface measure. At time d the entire temporal part of every path to the test is the same. Its conjugation rotates all color vectors together and disappears from \(L_d\). Thus each L can be computed from the spatial links of its own retained face if the spatial margin exceeds \(R+5\). No cross-buffer transporter is read.

### 2. A finite-support decomposition

On the infinite integer lattice use the forward exterior derivatives \(d_1,d_2\) from edges to faces and faces to cubes, with counting inner products and oriented positive cells. Write
\[
 A_4=d_1d_1^*+d_2^*d_2,\qquad P=1-A_4/32,\qquad
 L=R^3,\quad S_L=\tfrac1{32}\sum_{k=0}^{L-1}P^k .
\]
The symbol of exterior differentiation is exterior multiplication by \((e^{ik_j}-1)_j\), so \(A_4\) is just the positive four-dimensional scalar Laplacian on each component. Thus P is a lazy walk with probability \(1/32\) for each signed coordinate step. For \(h=h_t\) define \(v=d_1^*S_L h,\ w=d_2 S_L h,\ e=P^L h\). Then
\[
 h=d_1 v+d_2^*w+e,\qquad
 \|e\|_1\le C/R,\qquad
 \sum_x(1+|x|^2/R^2)(|v(x)|+|w(x)|)\le C R^3.                      \tag{3}
\]
All supports fit the stated lift since the walk runs at most L steps. Norms here sum over cell types as well as bases. The same estimates apply with a fixed unit color.

Here are details of the kernel bounds. For any fixed product of m forward or backward first differences, write \(D^m\) for that product and \(p_k\) for the walk kernel. Then
\[
 \|D^m p_k\|_1\le C_m(k+1)^{-m/2},\qquad
 \sum_x |x|^2 |D^m p_k(x)|\le C_m(k+1)^{1-m/2}.                    \tag{4}
\]
For one difference choose a coordinate with probability \(1/8\) each per step, doing nothing with the remaining probability \(1/2\). On the chosen coordinate take steps \((-1,0,1)\) with probabilities \((1/4,1/2,1/4)\). Given the choices the displacements are independent centered binomials with \(2n\) trials of probability \(1/2\) for a coordinate selected n times. Its first difference has absolute sum twice its maximum, \(O((n+1)^{-1/2})\) by the central binomial bound. The absolute second-weighted sum is \(O(\sqrt{n+1})\) by summing the monotone tails by parts, since consecutive squared weights differ by at most \(2|x|+1\) and the first absolute moment is \(O(\sqrt n)\). The other coordinates cost at most k times the absolute sum. Averaging uses \(E(n+1)^{-1/2}\le(E(n+1)^{-1})^{1/2}\le\sqrt{8/(k+1)}\) by binomial integration. Split k into m comparable times, apply one difference per convolution factor and use \(|\sum x_j|^2\le m\sum|x_j|^2\). This proves (4), with the undifferentiated case given by ordinary walk moments.

By smoothness and finite differences,
\(\|h\|_\infty\le C/R,\ \|h\|_1\le CR^2,\ \|h\|_2\le C R^{1/2}\), with radius \(O(R)\). Alternatively \(h=R^5 A_{\rm sp}^3\psi_R\) on its time plane and \(\|\psi_R\|_1\le C R^3\). Apply (4) to the six differences to get \(\|e\|_1\le C R^8 (L+1)^{-3}\). For v,w bound a first difference of \(P^k h\) in the weighted sum of (3). For \(k\le R^2\) use \(C R^2(k+1)^{-1/2}(1+(k+1)/R^2)\). For larger k transfer all seven differences to the kernel and use \(C R^8(k+1)^{-7/2}(1+(k+1)/R^2)\). The shift by the initial support costs a constant in this weight. Summing gives (3).

### 3. A finite-cutoff characteristic function estimate

Denote a scalar component of either test by \(H_a=F(h_a)\), including the color in the cochain. Work with the six components in one patch, or with two patches whose lifted neighborhoods, paths and incident plaquettes are disjoint. For two patches use separate frames. Define a covariance matrix C with entries within a patch
\[
                  C_{ab}=(\Pi h_a,h_b),
\]
where \(\Pi\) projects onto the closure of the square-summable curl range on the infinite lattice, independently per color. Set cross-patch entries to zero. We claim that uniformly on any fixed bounded set of coefficients \(\xi\),
\[
 \left| E\exp(i\xi\cdot H)-\exp(-\xi^{\mathsf T} C\xi/2)\right|
                  \le C_\xi^* (R^{-1/2}+R^5/\sqrt\beta).            \tag{5}
\]
Here the constant can be chosen for the whole bounded set. Independence at a distance is not assumed.

By SEED4 (6), \(\|U_f-1\|_{L^p}\le C_p/\sqrt\beta\) in every fixed finite moment for \(\beta\ge1\). A coordinate path followed by a link at distance r and the inverse endpoint path reduces by \(O(1+r)\) face interchanges. Indeed move the appended step through the later coordinate runs and combine at its own axis. Consequently
\[
 \|U^g_e-1\|_{L^p}\le C_p(1+r)/\sqrt\beta,\qquad
 E|(d_2 F)(x)|\le C(1+|x|)^2/\sqrt\beta .
\]
For the second bound the product of the four hatted links, with inversions according to orientation, has imaginary part equal to the linear curl of their imaginary parts up to a sum of products of two deviations times bounded factors. Inversion reverses the imaginary part. Apply \(d_2d_1=0\) to the linear term and Cauchy–Schwarz to the rest. In particular by (3)
\[
             E|F(h_a)-F(d_1v_a)|\le C(R^{-1}+R^5/\sqrt\beta).       \tag{6}
\]

Let \(D_v\) be the sum of link derivatives by left multiplication at e based at x in direction \(g_x^{-1}v(e)g_x\). The paths are simple. In each summand the path to x either does not use e or uses its inverse as the last step. In the latter case the derivative is a right multiplication with coefficient independent of that link. Thus Haar divergence is zero in either case. The following two estimates use \(v=v_a\) from (3):
\[
 \begin{split}
 E|\sqrt\beta D_v S-F(d_1v)|&\le C R^4/\sqrt\beta,\\
 E|\beta^{-1/2}D_v H_b-(d_1v,h_b)|&\le C R^5/\sqrt\beta .
 \end{split}                                                       \tag{7}
\]
For a single unit link variation the direct derivative on each incident hatted plaquette inserts the color vector with the incidence sign, up to factors of nearby hatted links. Replacing these factors by identities costs \(O((1+r)/\sqrt\beta)\) in second norm by the path estimate. For the first line differentiate \(|U_f^g-1|^2/2\). The frame commutator does not change this scalar, and \(\sqrt\beta\,|U_f^g-1|\) has bounded second norm. Summing against \(|v(e)|\) yields the first line. For the second, the direct term pays also \(\|h_b\|_\infty\). A derivative of the face transport along its path contributes a commutator bounded by \(2|U_f^g-1|\) after removing the scaling. Each path uses the varied edge at most once. This costs at most \(C\|h_b\|_1\|v\|_1/\sqrt\beta\). For a different patch the test derivative and the local inner product are both zero.

Within a patch \(\Pi d_2^*=0\) and \(\Pi d_1v=d_1v\). Therefore
\[
 |(d_1v_a,h_b)-C_{ab}|\le\|e_a\|_2\|h_b\|_2\le C R^{-1/2}.
\]
Integrate \(D_{v_a}\exp(i\xi\cdot H)\) by parts against \(e^{-\beta S}\) and divide by \(\sqrt\beta\). Equations (6)–(7) give
\[
 E[H_a e^{i\xi\cdot H}]
 = i\sum_b C_{ab}\xi_b E e^{i\xi\cdot H}
                 +O_\xi(R^{-1/2}+R^5/\sqrt\beta).
\]
Integrating the resulting first-order equation along the segment from 0 to \(\xi\) gives (5), since the homogeneous propagator has absolute value at most one. This proof does not invert the covariance.

### 4. A correlation bounded away from zero

For the two vectors within one Gaussian comparison block the variance per color is \(c_R(0)\), and the cross covariance per color is
\[
 c_R(d)=\int_{[-\pi,\pi]^3}|\widehat h_0(k)|^2
       \frac{\kappa_{12}(k)e^{-d\omega(k)}}{\sqrt{\kappa(k)(4+\kappa(k))}}
       \frac{d^3k}{(2\pi)^3},\qquad
 \omega=2\operatorname{arsinh}(\sqrt\kappa/2).
\]
Here \(\kappa=\sum_{j=1}^3(2-2\cos k_j)\), \(\kappa_{12}\) takes the first two terms and the hat is spatial Fourier transform by summation. Indeed the diagonal symbol of \(\Pi\) for a 12-face is \(\kappa_{12}/(\kappa+2-2\cos k_0)\). This follows by projecting onto the range of exterior multiplication by the four-dimensional difference symbol. Integrating the time frequency at separation d gives the displayed coefficient by the geometric series in \(e^{-\omega}\), since \(2\cosh\omega=2+\kappa\).

Uniformly for large R and \(d\le R\) one has
\[
                       0<c_*\le c_R(d)\le c_R(0)\le C_* .           \tag{8}
\]
In fact \(\widehat h_0(k)=R^5\kappa^3\widehat\psi_R(k)\). For bounded \(\xi\), \(R^{-3}\widehat\psi_R(\xi/R)\) converges uniformly on compact sets to the ordinary Fourier transform of the bump by Riemann sums. Take a fixed small region with \(|\xi|\) and \(\xi_1^2+\xi_2^2\) bounded away from zero and that transform bounded away from zero, possible since \(\int\psi>0\). There \(|\widehat h_0(\xi/R)|\ge cR^2\), the multiplier is at least \(c/R\) and the volume in k is of order \(R^{-3}\). For the upper bound, repeated differences along a largest frequency coordinate give
\(|\widehat\psi_R(k)|\le C_N R^3(1+R|k|)^{-N}\) for every fixed N. Each difference costs \(O(R^{-1})\) on the bump and the symbol on that coordinate has magnitude at least \(c|k|\). Use \(\kappa\le |k|^2\), the multiplier bound \(C|k|\), and substitute \(\xi=Rk\) to obtain the upper estimate.

The Gaussian covariance of \(L_0,L_d\) is
\[
      e^{-c_R(0)}\left(\frac{\sinh(c_R(d))}{c_R(d)}-1\right).
\]
Indeed average the joint cosine moment over two independent unit directions. Their dot product is uniform on \([-1,1]\). By (8) this covariance has a strictly positive lower bound independent of d and R in the stated range.

### 5. Many retained pairs

Take \(N\ge c(s/R^3)^3\) spatial centers with the disjointness required in §3, using a regular grid of spacing a sufficiently large constant times \(R^3\) and the same margin from the edges. On each center r use the reading
\[
        Z_r=(L_{0,+}-L_{0,-})(L_{d,+}-L_{d,-}),\qquad
                    Z=N^{-1}\sum_r Z_r .
\]
The subscripts are the original copy labels. In law A the mean of each \(Z_r\) is twice the one-copy covariance. In law \(A'\) the statistic Z is negated. For \(e_R=R^{-1/2}+R^5/\sqrt\beta\), (5) compares the mean to twice the positive Gaussian covariance with error \(O(e_R)\). It also gives \(|\operatorname{Cov}_A(Z_r,Z_{r'})|\le C e_R\) for different centers. To see this expand the products into complex exponentials and average over the unit directions. At most two patches per independent copy enter, with bounded coefficients. Their comparison matrix is block diagonal, so the Gaussian moment factors. No estimate on a joint law of N patches is used.

Thus \(\operatorname{Var}_A Z\le16/N+C e_R\), and \(E_A Z\ge c>0\) when \(e_R\) is small enough. Testing the two laws by \(Z>0\) and applying Chebyshev gives
\[
            1-\operatorname{TV}(A,A')\le2\Pr_A(Z\le0)
                        \le C(1/N+e_R).
\]
By enlarging C the bound is trivial for larger \(e_R\). This proves (2). Under (1) one can take
\(R=d+\lfloor\min(\beta^{1/12},s^{1/4})\rfloor\).
All errors tend to zero. The minimum orbit-preserving two-run label product of SEED8 therefore tends to one, since it is at least \(\operatorname{TV}(A,A')^2\).

## Not done / not checked

**GAP:** This is a bound on stationary mass of a specified exchange of retained readings, conditional on the single-face estimate. It also applies if a transition exchanges only the indicated inner gauge-invariant test values and preserves the indicated outer ones on its flip, by projecting the flip submeasure as in SEED8. It does not treat arbitrary sequences that can change those tests during the flip. In particular it gives no obstruction to a sufficiently wide redraw, to the selected-label force calculation in SEED7, or to the mass gap.

The scale restrictions use lattice units. With \(s=\lceil L/a_{\rm mesh}\rceil\) at fixed L and \(\beta,s\to\infty\) they can be checked along the actual family without interchanging the cutoff and returned volume. They exclude the physical separation d comparable to s from this argument. No assertion that the issued family satisfies additional hypotheses is needed for the finite estimate.

## Resume here

The \(R^3\) support comes from terminating a lazy walk by its deterministic step range. The \(R^5/\sqrt\beta\) cost includes summing frame derivatives and a quadratic estimate for the discrete Bianchi defect. Improvements would need to justify cancellations in those bounds. Even a larger window of local Gaussian behavior would still need an independent estimate at physical separation.
