# YM-R266 | A single-crossing force certificate for the ordinary Wilson trace

## Result

Take the fundamental \(SU(2)\) Wilson law on an even time ring of length \(m=2r\ge4\) with spatial sides \(2m\), spatial site count \(V\), and coupling \(t>0\). Use unit round metrics and probability Haar. Let \(X\) be one spatial slice and \(G\) the derivative in \(X\) of the log forward step weight, **before** integrating its temporal links. Each component involves the adjacent temporal plaquette and the magnetic staples at that spatial link. For a smooth, site-gauge-equivariant real vector field \(B\) on the spatial slice, define
\[
 \begin{split}
   U_B&=\mathbb E\left[
           \operatorname{div}_X(B-G)+|B|^2-|G|^2\right],\\
   Q_B(f)&=\int|\nabla f-Bf|^2\,dx,\qquad
   H_B=-\Delta+\operatorname{div}B+|B|^2 .
 \end{split}                                                       \tag{1}
\]
The divergence in the first line is taken with all other raw links fixed. Use the second eigenvalue \(\nu_2(B)\) of the form in (1) on site-gauge-invariant slice functions in Haar, counting multiplicity from one. No spatial center sector is discarded. Write \(S_j=Z_j/\lambda_0^j\), where \(Z_j={\rm Tr}\,T^j\) for the projected Wilson step \(T\) and \(\lambda_0\) is its top eigenvalue. Then
\[
 \boxed{\quad
       U_B\ge\nu_2(B)(1-1/S_m),\qquad
       U_B<(1-e^{-1/40})\,\nu_2(B)
             \quad\Longrightarrow\quad K_m=2\log S_m-\log S_{2m}<1/20 .
 \quad}                                                            \tag{2}
\]
One may choose the trial operator independently of the transfer spectrum. For \(B=\nabla\log\phi\) with positive invariant trial function \(\phi\), its second eigenvalue is the invariant gradient gap of the trial density proportional to \(\phi^2\). No hypothesis on the true Wilson slice gap is used in (2).

This criterion uses one ordinary ring, one signed step average, and a trial spectral inequality. It avoids a layer insertion, a partition normalization estimate and a time tail. There is also an exact positive conditional form, and a version permitting a specified exceptional low subspace. The uncorrected one-step squared residual cannot work at large volume. Even the signed test requires a very accurate slice predictor. A massive Gaussian control illustrates the required spatial dependence.

## Labels

**conjectured**. Paper argument with a parallel Codex derivation for independent review. Uses the projected transfer of YM-R215 and the square-root row viewpoint of YM-R258. Compare the length-bit and marked insertion criteria of YM-R263. The physical trial and the necessary force cancellation are open. No measurements, formal replay or physical mass-gap claim.

## Evidence

### 1. A local gradient and a reflected square

Write \(P(x)\) for the sum of magnetic plaquette prices on a spatial slice, with each price \(1-\operatorname{ReTr}(U_p)/2\) counted once. If \(u\) is the outgoing temporal layer and \(x'\) the next spatial slice, the unintegrated step weight is
\[
       W(x,u,x')=\exp\left[-\tfrac t2(P(x)+P(x'))
              +t\sum_e(x_e\cdot(u\cdot x')_e-1)\right].
\]
Here \(u\) acts by site rotations and the dot product is that of unit quaternions. The positive symmetric projected kernel is \(T(x,x')=\int W(x,u,x')\,du\). Its operator spectrum is nonnegative by the tensor series of the exponential and the commuting gauge projection. Write \(G^+=\nabla_X\log W\) for the forward mark \(G\). With \(Y_e=(u\cdot x')_e\), its link component is
\[
       G_e^+=J_e^+-\tfrac t2\nabla_e P(x),\qquad
       J_e^+=t\left(Y_e-(x_e\cdot Y_e)x_e\right).                   \tag{3}
\]
Frame coordinates can be taken in any fixed left-multiplication quaternion frame at the link. Form \(G^-\) by reversing the incoming crossing to start at \(X\), with the time links inverted. The two marks have the same conditional law given \(X\).

Let \(Z\) denote the opposite slice, and put
\[
        k(x,z)=T^r(x,z)/\sqrt{Z_m},\qquad
        p(x)=\int k(x,z)^2 dz,\qquad d\mu=p\,dx .
\]
The joint density of \(X,Z\) is the pointwise square \(k^2\). The two arc interiors are conditionally independent mirrors given \(X,Z\), with their respective spatial half weights. Differentiation of their finite integrals gives
\[
 g(x,z)=\mathbb E[G^+\mid X=x,Z=z]=\nabla_x\log k(x,z),\qquad
 b(x)=\mathbb E[G^+\mid X=x]=\tfrac12\nabla\log p(x).
\]
All kernels and densities used here are smooth and positive on compact products at fixed inputs.

Define
\[
 \begin{split}
 \Gamma&=\mathbb E|g(X,Z)-b(X)|^2
       =\sum_e\mathbb E\left|
           \mathbb E[J_e^+\mid X,Z]-\mathbb E[J_e^+\mid X]\right|^2,\\
 {\rm Err}(B)&=\mathbb E|B(X)-b(X)|^2 .
 \end{split}                                                       \tag{4}
\]
The magnetic force cancels in the first line. Conditional orthogonality and reflection give
\[
 \begin{split}
 \Gamma+{\rm Err}(B)
     &=\mathbb E|g(X,Z)-B(X)|^2\\
     &=\mathbb E\langle G^+-B(X),G^--B(X)\rangle\\
     &=\iint|(\nabla_x-B(x))k(x,z)|^2\,dx\,dz .                      \tag{5}
 \end{split}
\]
The middle line uses only two neighboring crossings. All conditional means here are population quantities. An estimated predictor would have its own approximation and estimation errors. It is nonnegative in expectation, with no sign assertion on individual fields.

In fact one neighboring crossing suffices. The gradient in \(X\) of the full log weight with the other links fixed is \(G^++G^-\). Integrating the divergence of \(G^+\) gives
\[
       \mathbb E\langle G^+,G^-\rangle
                     =-\mathbb E(\operatorname{div}_X G^++|G^+|^2).
\]
Likewise \(\mathbb E\langle B,G^++G^-\rangle=-\mathbb E\operatorname{div} B\). Expanding (5) now proves the exact identity
\[
                        U_B=\Gamma+{\rm Err}(B).                   \tag{6}
\]
This explains the sign of the force square in (1). In particular, replacing that signed formula by a pointwise positive squared prediction error of the raw crossing loses an entire conditional variance.

### 2. An auxiliary Hamiltonian on the spatial slice

On the compact slice the quadratic form \(Q_B\) on first-order Sobolev functions has the operator in (1), by integration by parts. Equivariance makes the form invariant under the site action. Restrict to the closed subspace of invariant real functions, or equivalently average over the site group. The bounded smooth potential gives compact resolvent by compact Sobolev embedding. The spectrum is nonnegative by the square in (1).

For each \(z\) the function \(k(\cdot,z)\) is invariant. It follows from (5) that \(U_B\) is the trace of \(H_B\) against \(T^m/Z_m\), in the quadratic form sense. Explicitly, for an orthonormal invariant eigenbasis \(\psi_j\) of \(H_B\) with eigenvalues \(\nu_j\), expand the form of each column and integrate the nonnegative terms to get
\[
     U_B=\sum_{j\ge1}\nu_j
                 \langle\psi_j,(T^m/Z_m)\psi_j\rangle .
\]
Indeed the integral operator \(k\) composed with its adjoint is \(T^m/Z_m\). The step satisfies \(T=P_{\rm site} T P_{\rm site}\) by the gauge averaging, so no trace weight is lost outside this invariant basis. The weights sum to one since \(\iint k^2=1\). Each weight is at most \(1/S_m\) by operator norm. Thus the total weight from the second eigenfunction onward is at least \(1-1/S_m\), proving the first inequality in (2). As \(S_{2m}\ge1\), \(K_m\le2\log S_m\), proving the strict implication.

If \(B=\nabla\log\phi\), multiplication by \(\phi\) converts \(Q_B\) into \(\int|\nabla f|^2\phi^2 dx\) on the weighted space. Indeed \((\nabla-B)(\phi f)=\phi\nabla f\). The bottom eigenvalue is zero, simple by connectedness, and \(\nu_2\) is the positive invariant gap of that space. An explicit invariant trial can therefore be tested without identifying the stationary ground function. For a general \(B\) a shifted inequality also follows,
\[
        U_B-\nu_1\ge(\nu_2-\nu_1)(1-1/S_m).
\]
This alternative needs separate control of \(\nu_1\). In fact the shift is exactly a change to a gradient trial. Let \(\phi>0\) be the ground function of the full scalar Schrödinger operator \(H_B\) in (1). It exists and is simple on the connected compact product, by minimization, elliptic regularity and the strong maximum principle applied to a nonnegative minimizer. Simplicity follows also by expanding the form about this positive function as below. Invariance of the potential makes the normalized positive function invariant by uniqueness, so the bottom energy is \(\nu_1\) also on the restricted space. With \(B_*=\nabla\log\phi\) the eigenfunction equation gives
\[
 \operatorname{div}B_*+|B_*|^2=\Delta\phi/\phi
                          =\operatorname{div}B+|B|^2-\nu_1,
 \qquad H_{B_*}=H_B-\nu_1 .
\]
Its zero form forces \(f/\phi\) to be constant, proving simplicity. It follows from (1) and (6) that \(U_{B_*}=U_B-\nu_1\) and \({\rm Err}(B_*)={\rm Err}(B)-\nu_1\). Even for a local \(B\), this calculation gives no locality for \(B_*\).

### 3. Exact removal of interior noise

Let \(\omega\) consist of all interior spatial links and all temporal links of the forward half, with endpoints \(X,Z\) excluded. Write \(w(x,z,\omega)\) for its unnormalized product of step weights. Given \(x,z\) the conditional law is proportional to \(w\) in product Haar. Allow one smooth interior vector field \(W_j\) per scalar frame component \(j\) of the mark. Define the vector \(D_W\) by
\[
               (D_W)_j=w^{-1}\operatorname{div}_\omega(w W_j).
\]
The fields may depend on the endpoints. Every such correction has conditional mean zero given \(X,Z\). Therefore its use in each separate arm preserves the reflected pairing in (5). Also
\[
       \boxed{\qquad U_B=
        \inf_W\mathbb E|G^+-B(X)+D_W|^2 .\qquad}                   \tag{7}
\]
The lower bound follows by projection onto \(X,Z\). For equality, at each \(x,z\) solve the product Haar Poisson equation
\[
          \Delta_\omega u_j=w(x,z,\omega)(g_j(x,z)-G^+_j(x,\omega)).
\]
The right side has zero Haar mean by definition. On the connected compact product the mean-zero inverse exists and maps smooth mean-zero functions to smooth functions. This follows by the Laplacian eigenfunction expansion and elliptic regularity. Smooth dependence on the two endpoints follows by applying the same fixed inverse to differentiated smooth data. Take \(W_j=w^{-1}\nabla_\omega u_j\). This yields equality. The infimum is over unrestricted smooth fields. Constructing fields of bounded range or with effective estimates is a separate problem. Any explicit interior choice gives an upper bound without solving this equation. The signed single-crossing formula in (1) needs no chosen correction.

### 4. A low-subspace option

Put \(H(x)=k(x,\cdot)/\sqrt{p(x)}\) as a vector in \(L^2(dz)\), so \(\|H(x)\|=1\). Then
\[
       \int\|\nabla H\|^2d\mu=\Gamma,\qquad
       \|\mu H\|^2=\langle\sqrt p,(T^m/Z_m)\sqrt p\rangle
                        \le1/S_m .
\]
Thus (4) measures precisely the change in the square root of the conditional law when the first endpoint varies. Let \(\Pi\) be the projection of the invariant slice gradient operator in \(L^2(\mu)\) onto eigenvalues in \((0,\Lambda)\). Let \(\alpha\) be the supremum of the first norm of real unit-second-norm vectors in its range, zero on an empty range. Then
\[
                 1-1/S_m\le\tfrac{\pi}{2}\alpha^2+\Gamma/\Lambda .
                                                                    \tag{8}
\]
Indeed high energies cost at most \(\Gamma/\Lambda\). For the low part write \(D=\|\Pi H\|_2^2\). Its values lie in a finite-dimensional subspace of the vector space of the feature by compact resolvent. Pair it with a standard Gaussian in that span. Taking the first absolute moment, applying the definition of \(\alpha\), and using Cauchy–Schwarz on the Gaussian average yields
\(\sqrt{2/\pi}\,\mathbb E_\mu\|\Pi H\|\le\alpha\sqrt D\).
But \(D=\mathbb E_\mu\langle\Pi H,H\rangle\le\mathbb E_\mu\|\Pi H\|\). This proves (8). This option requires information on the entire selected low subspace in the **true** slice marginal. It allows slow modes concentrated on small sets. The coefficient \(\Gamma\) can be bounded by any \(U_B\) in (6).

### 5. A volume obstruction for the raw force

There are absolute \(c,C>0\) such that for \(t\ge1\) and every smooth equivariant \(B\),
\[
 \begin{split}
       {\cal R}_B&=\mathbb E|G^+-B(X)|^2\ge U_B+c t V,\\
       \nu_2(B)&\le \frac d{d-1}{\rm Err}(B)+C d^2 t
                           \qquad(d=3,5,7,\ldots).                  \tag{9}
 \end{split}
\]
In particular along growing volumes with positive \(\nu_2(B)\),
\[
       \liminf {\cal R}_B/\nu_2(B)\ge1 .
\]
Indeed \({\rm Err}(B)\le{\cal R}_B\) by conditional expectation. First fix \(d\) and then send \(d\) to infinity in (9). The same conclusion holds for \(U_B/\nu_2(B)\) whenever \({\rm Err}(B)/t\to\infty\), by (6). Even if one starts with a signed or corrected estimator, a large total score error cannot be compensated by choosing a large trial second eigenvalue in (2).

For the first line of (9) condition on all links except the single new spatial link entering \(Y_e\) in (3). Its conditional law after rotation has density proportional to \(e^{\kappa v\cdot y}\) on the unit three-sphere, with \(v\) unit and \(0\le\kappa\le6t\), since the six incident plaquette traces are linear in this link. Each unit direction orthogonal to \(v\) has variance at least \(c_1/(1+\kappa)\). For \(\kappa\le1\) use comparison with Haar. For \(\kappa\ge1\) the radial angle from \(v\) has density proportional to \(\sin^2\theta\,e^{-\kappa(1-\cos\theta)}\). Its normalizing integral is at most \(C_1\kappa^{-3/2}\) by \(1-\cos\theta\ge2\theta^2/\pi^2\). The interval \([1/(2\sqrt\kappa),1/\sqrt\kappa]\) has probability bounded below by a constant, using \(1-\cos\theta\le\theta^2/2\) and \(\sin\theta\ge2\theta/\pi\) there. Conditional on the angle the transverse direction is uniform on the two-sphere, giving the stated variance. At least two orthogonal directions survive projection onto the tangent space of \(x_e\). The other terms and \(B(X)\) are fixed under this conditioning. This gives a lower bound of order \(t\) per link. The conditioning field includes \(X,Z\) because the next spatial slice is distinct from both endpoints when \(m\ge4\). Thus each such conditional variance bounds from below, after averaging, the corresponding mean squared deviation of \(G^+\) from \(g(X,Z)\). Sum over the \(3V\) spatial links and apply \({\cal R}_B=U_B+\mathbb E|G^+-g|^2\).

For the second line of (9), take the angle \(\theta\in[0,\pi]\) of a single magnetic plaquette on the slice. Its density under \(\mu\) is at most \(C_2\sqrt t\). To prove this, condition in the entire raw space-time ring on every link except one member of that plaquette. Its product, possibly after inversion and translations, has the spherical law above, for a tilt direction making an angle \(\beta\) with the identity. The radial variable now measures the angle from the identity. Its conditional density is bounded by
\[
 C_3(1+\kappa)^{3/2}\sin^2\theta\,
       \frac{\exp[-\kappa(1-\cos(\theta-\beta))]}
                       {1+\kappa\sin\theta\sin\beta} .
\]
Indeed the two-sphere average of the transverse exponential is \(\sinh z/z\le2 e^z/(1+z)\), \(z=\kappa\sin\theta\sin\beta\), interpreted continuously at zero. The normalizing lower bound follows from the same radial interval estimate. If \(\sin\beta\ge\sin\theta/2\), the denominator gives the desired bound by \(C_4\sqrt{1+\kappa}\). Otherwise \(|\theta-\beta|\ge\sin\theta/2\) and the exponential gives it. Average over the other links.

Let \(u\) be the cumulative distribution function of that angle evaluated at the random angle. It is uniform on \([0,1]\), since the angle has positive continuous density in the interior. It is a site-gauge-invariant Lipschitz slice function with \(|\nabla u|\le C_5\sqrt t\) almost everywhere, since distance to the identity is one-Lipschitz on the group and each of the four factors acts isometrically when varied alone. For \(d=2k+1\) take the \(d\) functions \(f_j\) consisting of one and the sine and cosine pairs \(\sqrt2\sin(2\pi l u),\sqrt2\cos(2\pi l u)\) for \(1\le l\le k\). They are orthonormal in \(\mu\), satisfy \(\sum f_j^2=d\) pointwise and \(\sum|\nabla f_j|^2\le C_6 d^3 t\). Test \(Q_B\) with the orthonormal invariant Haar functions \(\sqrt p\,f_j\). The total cross term vanishes since \(\sum f_j\nabla f_j=0\). Thus
\[
         (d-1)\nu_2(B)\le\sum_j Q_B(\sqrt p\, f_j)
                          \le d\,{\rm Err}(B)+C_6 d^3 t .
\]
The lower bound follows from the eigenbasis expansion, since total weight on one first eigenfunction is at most one. This proves (9). In particular, setting \(d=3\) shows that any successful test (2) must satisfy \(U_B\le 9C t\,\delta/(1-3\delta/2)\) with \(\delta=1-e^{-1/40}\), since \({\rm Err}(B)\le U_B\). At a shifted bottom the same statements apply with \(B_*\), \(\nu_2-\nu_1\) and \({\rm Err}(B)-\nu_1\). These are necessary bounds. An \(O(t)\) cost alone does not ensure a sufficiently small ratio.

### 6. A massive scalar calibration

To check the scale, consider the ordinary periodic real Gaussian field with precision \(t(-\Delta_{\rm lat}+a^2/M^2)\), \(a>0\), spatial sides \(2m\) and \(m=LM\). In a real orthonormal spatial mode basis with frequencies \(k\) on that grid, counting real multiplicities, set
\[
             2(\cosh\omega_k-1)=a^2/M^2+
                                      4\sum_{j=1}^3\sin^2(k_j/2).
\]
The one-mode step is proportional to
\(\exp[-t(\cosh\omega_k(x^2+y^2)-2xy)/2]\).
It has ground function proportional to \(e^{-t\sinh(\omega_k)x^2/2}\) by completing the square. Its ground transition is \(Y=e^{-\omega_k}X+\xi\), with independent centered Gaussian \(\xi\) of variance \(e^{-\omega_k}/t\), and stationary variance \(1/(2t\sinh\omega_k)\).

Use the product trial \(B_k(x)=-t\sinh(\omega_k)x_k\). On one mode the excited transfer ratios are \(e^{-j\omega_k}\) and the trial energies are \(2jt\sinh\omega_k\) for \(j=0,1,\ldots\), in the common basis after multiplication by the ground function. Indeed in the stationary variable standardized to unit variance the Hermite generating function \(\exp(sz-s^2/2)\) is mapped to the same function with \(s\) replaced by \(e^{-\omega_k}s\) under the transition. The standard Gaussian generator \(-\partial_z^2+z\partial_z\) acts as \(s\partial_s\) on this generating function. Polynomials are complete in Gaussian second norm by exponential integrability and uniqueness of the Fourier transform applied to any orthogonal complement. Taking products proves the stated spectra. The quadratic form identity in Section 2 applies directly by these convergent series, or by Gaussian integration by parts.

The second trial energy is \(2t\sinh\omega_0\), of order \(t/M\), and
\[
          \frac{U_B}{\nu_2(B)}
             =\sum_k\frac{\sinh\omega_k}{\sinh\omega_0}
                          \frac1{e^{m\omega_k}-1}
                         \le C_a e^{-c_a L}                        \tag{10}
\]
for \(M,L\ge1\). To check uniformity, write \(k=\pi j/m\) with centered integer representatives \(j\). On the bounded range of these frequencies,
\(m\omega_k\ge c_a(L+|j|)\) and
\(\sinh\omega_k/\sinh\omega_0\le C_a(1+|j|/L)\)
by the elementary sine bounds and the comparison of \(\cosh v-1\) with \(v^2\) on bounded intervals. Sum the resulting geometric tail on \(\mathbb Z^3\). This calibration uses a spatially nonlocal multiplier. It does not justify substituting a raw force variance for the signed energy.

For comparison, in this scalar model a predictor using only a fixed neighborhood at each site has squared error at least \(c_R t V\) against the true half score for all sufficiently fine meshes at fixed \(L\). Indeed the time-zero variance in mode \(k\) is \(\coth(m\omega_k/2)/(2t\sinh\omega_k)\). To verify it, the inverse of the infinite time tridiagonal precision has entries \(e^{-|i-j|\omega_k}/(2t\sinh\omega_k)\) by direct multiplication. Periodize this exponentially converging series and sum its diagonal. Thus the half score multiplier is \(-t\sinh\omega_k\tanh(m\omega_k/2)\). At a single site the best arbitrary local predictor is linear because the joint law is Gaussian. This follows by taking its orthogonal linear regression, whose Gaussian residual is independent of the local coordinates. Local linear multipliers divided by \(-t\) are trigonometric polynomials supported on the fixed offsets. The mode variances are at least \(c_a/t\). Thus the per-site error is bounded below by \(c_a t\) times the squared distance in normalized grid second norm from
\(\sinh\omega_k\tanh(m\omega_k/2)\) to that polynomial space. These targets approach uniformly the symbol
\[
        \tfrac12\sqrt{\kappa(\kappa+4)},\qquad
               \kappa=4\sum_j\sin^2(k_j/2).
\]
The mass tends to zero and \(\sinh\omega_k(1-\tanh(m\omega_k/2))\le C_a/m\). The limiting distance is positive by the cusp on any coordinate line through zero. Convergence of the distances follows by the Riemann sums for the finitely many Fourier coefficients and the squared norm, since the fixed exponential basis is orthonormal on sufficiently fine grids. This proves the lower bound after summing over sites.

### 7. Scope of the physical test

For an invariant trial gap at least \(c t/M\) with fixed \(c>0\), it suffices that \(U_B<(1-e^{-1/40})c t/M\) along arbitrarily fine simultaneous meshes at one fixed multiplier \(L\), \(m=LM\). Thus the per-link cost relative to \(t\) would have to be of order \(1/(MV)\) with a sufficiently small constant at that trial scale. A stronger trial gap would change the required absolute cost, subject to (9). An explicit trial based only on a fixed-radius slice predictor should be checked against the independent local Gaussian obstruction. The implications (1)–(9) here need no local limit theorem.

The length-bit criterion in YM-R263 involves pairs on a family of ordinary rings, and its layer response uses deformed ensembles. The current test has one physical width but imports a trial spectral estimate. A small raw one-step variance would have avoided cancellations. Section 5 rules out that substitution for the unshifted criterion. A successful estimate can use the signed single-step formula, the reflected pairing or interior corrections.

## Not done / not checked

GAP: No Wilson predictor with a certified trial gap and small signed energy has been obtained. The inverse in (7) is only an existence argument. The actual force response and any exceptional low-span hypothesis in (8) remain unproved. These are sufficient tests for a finite transfer bound, with no physical mass gap, continuum construction or uniqueness established.

## Resume here

Try a spatially nonlocal trial with an independently controlled invariant gradient gap. The trial must approximate a half score of the ordinary slice. YM-R267 and YM-R270 study obstructions for that task in the Wilson law, separately from the Gaussian computation in Section 6. The single-crossing sign in (1) and the independently variable interior divergences in (7) give two different routes for checking its energy. Any analysis of a shifted bottom level must include the cost of identifying that level.
