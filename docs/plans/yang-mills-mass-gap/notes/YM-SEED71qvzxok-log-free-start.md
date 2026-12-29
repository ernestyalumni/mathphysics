# YM-SEED71qvzxok. Removing the logarithmic loss in the short-time thermal density

## Result

In the ordinary periodic four-dimensional fundamental SU(2) Wilson model, let t be the coupling, with price \(1-\operatorname{Re}U_f\) per elementary square in unit quaternions and probability Haar on every link. For three spatial periods B, volume \(V_B\) and positive gauge-projected transfer \(T_B\), put
\[
 U_B=T_B/\|T_B\|,\quad z_B(h)=\log\operatorname{Tr}U_B^h,\quad
 K(h;B)=2z_B(h)-z_B(2h).
\]
Take
\[
       L=\log t,\qquad b=\lfloor t^{3/100}\rfloor,\qquad
       A=2\lceil b L^{1/3}/2\rceil .
\]
We propose the following bound with an absolute C at all sufficiently large t, for arbitrary integer lengths satisfying the indicated lower bounds,
\[
 \boxed{\quad
    0\le z_B(h)\le K(h;B)\le C V_B/b^3
                     \qquad (B_i\ge A,\ h\ge2b).
       \quad}                                                        \tag{1}
\]
The spatial triple and coupling are unchanged at the two times. All positive eigenvalues count with multiplicity.

The point is to control the initial value of a long sequence of comparisons with critical factor \(1/8\) per doubling of separation. Using the same side length in all directions in the short-box argument would leave an extra L in (1). We absorb the record entropy by taking spatial volume comparable to \(b^3 L\) while keeping the short time \(2b\). The proof uses an elementary small chart at this one width. It requires neither an increasing expansion order nor an assertion on the sign of the later response.

**Conjectured** subject to the following paper **Source-claims**. The transfer and variational comparison are R388 (1)–(2), including its rectangular extension. The information proof uses the convex-domain logarithmic Sobolev and Haar estimates in R397 §§2–5 and the single-face estimate of SEED71qvzxd §1. The chart uses the conventions of R351, with a direct proof at the present aspect. For the application only, use SEED71qvzvf and SEED71qvzvg (VF and VG).

**Evidence.**

~~~sh
git ls-tree -r --name-only 10412a3b3 docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-(R(351|388|397|398)|SEED71qvz(xd|vf|vg))-'
~~~

### 1. A small chart with varying aspect

Work on four periods \(b\le N_i\le 2A\), \(W=\prod N_i\). Use counting norms, with \(\sqrt W\,|c|\) for constant link arrays. On the imaginary quaternion arrays take
\[
 (\partial\xi)_{x,i}=\xi_x-\xi_{x+i},\quad
 \mathscr V=\{v:\partial^* v=0,\ \sum_x v_{x,i}=0\text{ for every }i\}.
\]
On the site or link space let D be the componentwise positive Laplacian. On nonconstant modes D is at least \(c A^{-2}\). Use the map
\[
       U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1,
\]
where v is in \(\mathscr V\) and \(a_i\) are imaginary. Impose the open restrictions
\[
 \|v\|_\infty<A^{-6},\qquad
 \max_i N_i |a_i|<.55\pi,\qquad
 {\rm dist}(a,\mathcal C)<A^{-6},                                   \tag{2}
\]
where \(\mathcal C\) denotes collinear tuples, including zero. Use the sixteen sign images obtained by multiplying links across each wrapping seam by an independent choice of common center sign for that axis. Each such change preserves Haar and every plaquette.

**Differential.** In moving orthogonal frames and using right-trivialized link variations, at \(v=0\) the differential is
\[
    Y_{x,i}=\xi_x-\operatorname{Ad}(A_i)\xi_{x+i}+w_{x,i}+L_{a_i}c_i,
    \qquad A_i=e^{a_i},\quad
    L_a=\int_0^1 e^{s\operatorname{ad}a}\,ds .
\]
Here \(w\in\mathscr V\) and the site velocity \(\xi_x=g_x^{-1}\dot g_x\) is pinned at zero. First allow \(\xi\) to have mean zero instead. The mean of Y determines c with \(\sqrt W |c|\le C\|Y\|_2\). On a nonzero momentum p set \(z_i=1-e^{\mathrm i p_i}\) and \(B_i(p)=I-e^{\mathrm i p_i}\operatorname{Ad}(A_i)\). Since
\[
 \|B_i-z_i I\|\le2|a_i|\le 1.1\pi/N_i,\qquad
            |z_i|\ge4/N_i\quad(z_i\ne0),
\]
we have
\[
 \left\|\sum_i\bar z_i B_i-|z|^2 I\right\|
                                 \le (1.1\pi/4)|z|^2 .
\]
Thus the ordinary longitudinal part determines every remaining site mode with \(\|\partial\xi\|_2\le C\|Y\|_2\), hence \(\|\xi\|_2\le C A\|Y\|_2\). Recover w by subtraction with the same latter bound. To pin, subtract \(\xi_0\) from all site velocities and add \([\xi_0,a_i]\) to each \(c_i\). The differential stays fixed by simultaneous conjugation. This increases the input norm by at most \(C\sqrt W|\xi_0|\).

The square pinned differential therefore has inverse norm \(\le C A^3\), in the product of the indicated counting metrics. At nonzero v its operator perturbation is at most \(C\|v\|_\infty\), by smoothness and bounded incidence. Thus the inverse bound holds throughout (2) with an absolute constant, even without the collinearity condition.

**Uniqueness.** For two triples with the same links let \(k_x=(g'_x)^{-1}g_x\). Then
\[
      k_x e^{v_{x,i}} A_i=e^{v'_{x,i}} A'_i k_{x+i},\qquad
      |k_x-A'_i k_{x+i} A_i^{-1}|\le 2 A^{-6}.
\]
The orthogonal real-linear map \(q\mapsto A'_i q A_i^{-1}\) differs from identity in operator norm by at most \(1.1\pi/N_i\). The componentwise Fourier comparison above therefore gives
\[
        \|\partial k\|_2\le C\sqrt W A^{-6}\le C A^{-4}.
\]
From \(k_0=1\), summing along paths of length at most \(8A\) gives \(\|1-k\|_\infty\le C A^{-7/2}\). The link identity and local logarithm give the same bound on \(|a-a'|\).

Use pinned exponential coordinates \(\xi=\log k\). In ambient quaternions compare the two inputs \((\xi,a,v)\) and \((0,a',v')\) of the local map \(e^{\xi_x}e^{v_{x,i}}e^{a_i}e^{-\xi_{x+i}}\). On their joining segment the differential differs from that at \((0,a',0)\) by operator norm \(O(A^{-7/2})\), by bounded incidence and the maximum bounds. The starting lower singular bound is \(c A^{-3}\). Integrating along the segment proves equality of the inputs. This proves injectivity for each sign. Different images can overlap.

**Curvature.** Denote by \(J(a,v)\) the absolute Jacobian of the pinned map, up to fixed volume factors. It is independent of g by invariance of the link metrics. For unit counting transverse directions, first and second directional derivatives of the square differential have bounded operator norm by the same local stencil bounds. Therefore
\[
             \|(\log J)_{vv}''\|\le C W A^6
\]
by differentiating the log determinant. Also \(|\nabla_a\log J|\le C W A^3\) in ordinary angular units. These coarse bounds are sufficient.

For exactly collinear a the background is flat. At \(v=0\), differentiating the price \(|1-U_f|^2/2\) twice gives the square of the linearized curvature. On simultaneous eigenvectors of the commuting adjoint rotations, in a momentum p, this is
\(\sum_{i<j}|B_i w_j-B_j w_i|^2\), using the scalar symbols of the corresponding color. Indeed compare the two paths around the elementary square and differentiate their transports in a common right frame. The slice has \(\bar z\cdot w=0\). The lower bound
\[
               |B\wedge w|^2\ge
                 \frac{|\bar z\cdot B|^2}{|z|^2}|w|^2
\]
and the Fourier comparison in §1 give action Hessian at least \(cD\).

For a in (2) choose the projection onto the closest line and project the whole tuple onto it. This achieves the indicated distance and cannot increase any component length. The Hessian changes from the collinear zero-field one by \(O(A^{-6})\) in operator norm, by bounded third derivatives of each face and bounded incidence. Since \(W A^8=o(t)\), the scaled potential has
\[
               (t S_a-\log J)_{vv}''\succeq c tD                    \tag{3}
\]
throughout the transverse domain. Also \(|\nabla_a(t S_a-\log J)|\le C W(t+A^3)\). The lower curvature constant is independent of aspect.

### 2. Coverage under the original law

With probability at least \(1-t^{-20}\) every face chord is bounded by \(\eta=C t^{-1/2}\sqrt L\), by SEED71qvzxd §1 and a union bound. In brief, softening one square by half uses a decreased normalized electric convolution at one step, after rotating one of its axes into time. The other steps yield a positive power against which this can be traced. The normalization change is at most \(2^{3/2}\), giving \(E\exp(t|1-U_f|^2/4)\le2^{3/2}\).

Take the four positive coordinate handles \(H_i\) based at zero and choose wrapping signs so the principal logs have length at most \(\pi/2\). Write \(a_i^0=N_i^{-1}\log H_i\). Whole-period rectangles give \(|H_iH_j-H_jH_i|\le N_iN_j\eta\) by moving one step past another. The quaternion commutator formula and the lower bound on sinc on this range give \(|a_i^0\times a_j^0|\le C\eta\). Project onto a longest vector when it exceeds \(\sqrt\eta\), and otherwise take zero, to see that \({\rm dist}(a^0,\mathcal C)\le C\sqrt\eta\). The elementary commutator chords of \(e^{a_i^0}\) are at most \(C\eta\).

Use the ordered positive coordinate paths to each vertex in its fundamental representative. Denote the transports in the signed field by \(P_x\) and in the constant \(e^{a^0}\) by \(Q_x\). Away from a wrap, appending an edge and sorting costs \(C A\eta\). On a wrap one brings the completed period to the front, costing at most \(C A^2\) exchanges. The leading transport is then the same \(H_i\) in both fields. Consequently the frame \(g_x=P_x^{-1}Q_x\) has
\[
           g_x^{-1}U_{x,i}g_{x+i}=e^{u_{x,i}}e^{a_i^0},
                 \qquad\|u\|_\infty\le C A^2\eta .
\]

Continue the inverse of (2) along \(e^{s u}e^{a^0}\) from \(s=0\) to 1. The total input variation is at most \(C A^3\sqrt W A^2\eta\le C A^7\eta\) until any first exit from the angular or transverse bounds. This is \(o(A^{-6})\) because \(A^{13}\eta=o(1)\), and \(\sqrt\eta=o(A^{-6})\). Thus the path stays in a compact inner domain and continues to the end. Undo the frame, which is pinned at zero. We obtain the chart with
\[
     \max N_i|a_i|\le.53\pi,\quad
       {\rm dist}(a,\mathcal C),\,\|v\|_\infty\le A^{-6}/2.            \tag{4}
\]
This argument requires no probability estimate inside a chosen coordinate image.

### 3. Information at short time and moderate spatial aspect

For a finite label Y with positive priors \(\pi_i\), smooth strictly positive gauge-invariant likelihoods \(f_i\) of mean one under the ordinary Wilson law \(\mu\), and \(\sum_i\pi_i f_i=1\) pointwise, put \(\bar E=\sum_i\pi_i\mu(|d_U\sqrt{f_i}|^2)\) in round link metrics. On periods \(N=(n,A,A,A)\), \(b\le n\le 2b\), we claim
\[
              I(Y:U)\le C[L+W/s^4]+C_E(s^2/t)\bar E ,
                             \qquad 1\le s\le b.                     \tag{5}
\]
We detail the aspect dependence and the treatment of overlapping images.

In each image take a gauge-invariant Lipschitz cutoff \(\chi_j\) equal to one through (4) and zero beginning midway to (2)'s outer thresholds. Extend by zero. The cutoffs are invariant because repinning under a site change only conjugates v and a simultaneously. As in R397 §1, use amplitudes
\[
 c_j=\sin(\pi\chi_j/2)\prod_{k<j}\cos(\pi\chi_k/2),\qquad
 c_\perp=\prod_j\cos(\pi\chi_j/2).
\]
Choose a record with probabilities \(c_j^2,c_\perp^2\). Fallback has mass at most \(t^{-20}\). The additional sum of squared gradient integrals is at most \(C A^{18}\) by the inverse norm and cutoff slopes \(O(A^6)\). Here \(A^{20}/t=o(1)\), so even this crude price suffices.

At each retained sign record the angle bin as well, with side \(t^{-3}\) in the twelve coordinates. Each relevant bin is inside the angle domain. For one such record e let \(\mu_e\) be the unselected image restricted to that bin, before the factor \(c_j^2\). Its mass is at most one. In chart coordinates one can omit the independent pinned gauges because the selection and labels are gauge invariant. Compare the true record law to the normalized \(\mu_e\). Their density ratio is bounded by \(1/p_e\), where \(p_e\) is the record probability. Total record entropy is \(O(L)\).

Begin at radius \(u_0=2A\) with no readings, then halve down to s, shortening the last step. At each new u read all modes of v strictly below \(1/u\) in Laplace frequency, with independent Gaussian noise of variance \(u^2/t\) in orthonormal real coordinates. Each dimension is bounded by \(C(1+n/u)(1+A/u)^3\). Above b the total is at most \(C(A/b)^3\) by geometric summation, and through s it is at most \(C W/s^4\). This initial portion pays for the actual minimum frequency in the elongated box.

In the comparison posterior under any previous outputs the logarithmic Sobolev constant at the last acquired radius u is at most \(Cu^2/t\) in metric \(\|dv\|_2^2+W|da|^2\).
Indeed freeze a at the bin center. Curvature (3) controls the frequencies at or above \(1/u\), and the latest observation supplies precision \(t/u^2\) below. Initially the minimum nonzero frequency suffices. Use the convex-domain bound of R397 §3 and tensor with the uniform bin, \(W t^{-6}=o(t^{-1})\). The cumulative observation likelihood depends only on v. Restoring a changes the log weight by \(O(t^{-3}W(t+A^3))=o(1)\). Bounded density comparison thus applies uniformly to the whole history.

For the output information use R397 §4. For each reading subtract its comparison conditional mean and divide by the fresh noise standard deviation. Under the comparison law the resulting vector has conditional exponential moment of c times its squared norm at most \(\exp(C\,{\rm dimension})\) for a small absolute c. This follows by applying the preceding logarithmic Sobolev bound to linear tests at the previous resolution, using the factor at most two between steps and integrating against a Gaussian test vector. Iterate and use the entropy inequality with cost \(-\log p_e\) once on all outputs. The expected sum of normalized squared errors in the true law is at most \(C(-\log p_e+W/s^4)\). Gaussian comparison and the chain rule then bound the label information in the readings by this same quantity.

For the remaining information compare the final label posteriors to the common reference posterior. At fixed record and output their square root density ratios are constants times \(c_j\sqrt{f_i}\), since the likelihood of the output cancels. Integrate the logarithmic Sobolev estimate against the true probabilities. The normalization factors cancel, the output likelihood integrates to one and the bins of each sign are disjoint. At fixed g the map from the indicated metric to raw links has bounded differential. Thus by R397 §5 the contribution is at most \(C(s^2/t)(\bar E+A^{18})\). The fallback contribution, using the Haar estimate there on \(c_\perp\sqrt{f_i\,d\mu/d{\rm Haar}}\), is at most
\[
 C t^{-1}(\bar E+A^{18})+C W(t+L)t^{-20}.
\]
This follows by the global bound \(C Wt^2\) on the squared Wilson log gradient. These estimates and the record entropy prove (5).

### 4. One short box

Write \(A^3\) as an argument of z for the spatial triple with all three periods A. Set
\[
 \rho=3/4,\quad J_0=\lceil2L/|\log\rho|\rceil,\quad h_0=2b,
 \quad k_j=\lfloor(1-\rho^{1/512}) b\rho^{j/512}/8\rfloor,
 \quad h_{j+1}=h_j-2k_j.
\]
Use \(0\le j<J_0\). All times are even in \([b,2b]\), and \(k_j\gtrsim b t^{-2/512}\) tends to infinity uniformly. Increase \(C_E\) in (5) to at least one. At each current time apply R388 (2) with
\[
             s=k_j/\sqrt{1440\sinh(2) C_E}.
\]
Indeed its slice information is at most (5) by data processing. The factor \(C_Es^2/t\) is exactly its energy penalty. Thus
\[
     z_{A^3}(h_j)\le \rho z_{A^3}(h_{j+1})+
                          C\big[L+bA^3/k_j^4\big].
\]
The weighted fourth powers cost \(O(A^3/b^3)=O(L)\) by a convergent geometric sum. The face bound \(z_{A^3}(n)\le 12tnA^3\) contributes \(O(b A^3/t)=o(1)\) at the terminal step. We obtain
\[
                         z_{A^3}(2b)\le C L .                       \tag{6}
\]
This is a one-box estimate with an elongated spatial triple. No pressure input was needed for coverage.

### 5. Exact spatial comparison

Here we can use arbitrary fixed spectator periods and coupling. Write \(g(x,y)\) for log partition with two variable axes of lengths x and y, and \(\Lambda(x)\) for the log Perron value with x spatial and y temporal. Let \(z_x(y)=g(x,y)-y\Lambda(x)\), suppressing the spectators. For \(X\ge A>h\ge3\) set \(\gamma=(X-h)/(A-h)\). Then
\[
 \begin{aligned}
 z_X(h)
  &\le\gamma [z_A(h)-z_h(A)]+z_h(X)\\
  &\le\gamma z_A(h).                                                 \tag{7}
 \end{aligned}
\]
Indeed \(g(x,y)\) is symmetric. At fixed y it is convex in x on the integer lattice by the positive trace formula. Dividing by y and letting y increase to infinity gives the same convexity for \(\Lambda\). Consequently
\[
     z_X(h)-z_h(X)=X\Lambda(h)-h\Lambda(X)
\]
is concave in X and vanishes at \(X=h\). Take its right secant through A, then use \(z_h(X)\le z_h(A)\). This proves (7), which also implies \(z_A(h)\ge z_h(A)\) by letting X increase without bound.

Apply (7) once in each spatial direction with \(h=2b\), keeping all already enlarged axes as spectators. We get
\[
 z_B(2b)\le z_{A^3}(2b)\prod_{i=1}^3\frac{B_i-2b}{A-2b}
           \le \frac{CL V_B}{(A-2b)^3}\le C' V_B/b^3 .              \tag{8}
\]
In particular all upper comparisons used a single initial triple. Decreasing z gives \(z_B(h)\le K(h;B)\le2z_B(h)\), proving (1) even at odd target times and with no upper limit on spatial volume.

### 6. Consequence for the signed response

Take \(B_i=2m,\ \log m\asymp t,\ H=2\lfloor m/2\rfloor\). In VG use \(a_0=b\), \(a_i=2^i b\) and stop at the largest l with \(2a_l\le H\). All tested conditional laws are on this same H-ring. Write \(\gamma_i\) for the spectral coefficient of VG (3) at separation \(a_i\), with the full link sequence and noise integral. Namely, in the direct sum with the actual observation laws, let f denote the single-sided prediction increment and R the conditional prediction operator between the two reflected sides. Then
\[
 \gamma_i=
   \frac{\langle f,2R(I+R)^{-1}f\rangle}{\|f\|^2}\in[0,1]
\]
when the denominator is positive, and zero otherwise. The noises are shared between the two predictions.

VG (1),(5) and (8) above give
\[
 z_B(m)\le2 z_B(2b)\prod_{i<l}\gamma_i
          \le C_*\prod_{i<l}(8\gamma_i) .                            \tag{9}
\]
Here \(m/(2^l b)\le 4+o(1)\), so \(C_*\) is independent of t. One can use the short-box quantity in (6) directly in the sharper coefficient
\[
 C_*(t)=2\,z_{A^3}(2b)
                 \left(\frac{2m-2b}{2^l(A-2b)}\right)^3 .
\]
This gives a valid coefficient at the specified t, and (6) shows it stays bounded. A rigorous numerical use would require a directed upper bound.


Consequently, for positive coefficients it suffices to have
\[
  \sum_{i<l}\log(1/(8\gamma_i))
           \ \ge\ \log(C_*(t)/.030)+o(1) .                          \tag{10}
\]
A zero factor already closes the upper comparison. The right side is bounded above, so the average excess logarithmic attenuation required here is at most \(O(1/\log m)\). The same conclusion applies with the directed upper factors in VG §4 and its vanishing additive error. This is a cumulative condition allowing unfavorable individual steps. VG's Gaussian calibration gives the role of the value \(1/8\) away from the last few steps.

Under (10), \(\limsup K(m;B)\le.060\) by \(K\le2z\). This is below .061. The usual physical length and ordered return conditions would still be required to use that threshold.

**Not done.** No upper bound of the required size on the last product, no directed computation of its value, no continuum mass gap. The estimates above concern the unmodified Wilson transfer under the cited inputs. They make no numerical measurements.
