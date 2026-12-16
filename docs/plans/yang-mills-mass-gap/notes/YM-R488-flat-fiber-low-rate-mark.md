# YM-R488. Low-rate marked weight in the flat Wilson fiber

Consider the SU(2) Wilson law with every straight factor-two
coarse link prescribed to be the identity. Assume the flat-fiber
bounds of R483b (f45bad6e), R487 (cc9beb25), and R487b (b4285bc5).
A bounded scalar mark on one even time plane has small spectral
weight below a fixed positive coarse-time rate. The bound is
uniform in the transverse torus and tends to zero at large beta.

## 1. The even-plane mark and transfer

Use dimension \(d\ge3\) and rectangular periodic fine extents
\(L_i=2m_i\) with \(m_i\ge2\). Direction zero is time. First fix
the transverse extents and let the number \(M=m_0\) of even
planes grow. The cited bounds extend to these rectangles. The
plaquette path proof of R483b uses bricks of side length at most
two. The slab proof of R487 uses the cycle of slabs in each
direction separately. The translation average of R487b uses the
product group with \(m_i\) translations in direction \(i\).
The constants depend on the dimension and are uniform over
these rectangles.

Choose a free spatial link \(e\) on an even time plane. For
example, take a link in direction two with base parity one in
direction one and zero in the other directions. The first
nonzero parity rule makes it a free link. Let \(g_x\) and \(g_y\)
be the products of forest links from their respective coarse
roots to its endpoints. Put
\[
      V_e=g_xU_e g_y^{-1},\qquad
      f_\beta=\min\{1,\beta(1-\tau(V_e))\},
      \qquad \tau(U)=\tfrac12\operatorname{Re}\operatorname{tr}U.
\]
The forest paths remain on the chosen time plane. The mark
lies between zero and one. It is invariant under the plane
gauge group with value one at the marked sites, since those
sites contain both coarse roots. A common conjugation of all
roots also preserves the trace. In the rooted forest
coordinates \(V_e\) is the free link itself.

On an even plane let \(\rho\) be the probability Haar
disintegration at the spatial straight coarse products
equal to one. Include half the spatial energy of each
even plane in each neighboring slab. The middle time plane
has ordinary spatial Haar link coordinates. Fixing the first
crossing links by its site gauges leaves the two-step crossing
products. Those products are identity at the marked sites,
and their Haar integrals at other sites implement the
orthogonal gauge average \(\Pi\). With \(A\) the crossed
kernel including the even-plane half weight and the
middle-plane square-root weight, R487 gives the coarse step
\[
                         K=\Pi A^*A\Pi .
\]
The two fine crossing actions are identical after translating
their slices. A second average at the opposite boundary gives
the same operator because the kernels are simultaneously
gauge covariant. The conditioned planes and the middle
planes are compact probability spaces, and their crossed
kernels are bounded and continuous at any fixed transverse
graph and beta. Thus \(A\) is Hilbert–Schmidt and \(K\) is
positive and trace class. Every weight in the crossing,
middle, and boundary integrals is strictly positive at finite
beta, so the integrated kernel on \(L^2(\rho)\) is strictly
positive. This argument also applies with two coarse slabs,
whose fine crossing links have distinct labels.

The largest eigenvalue \(\lambda_0>0\) is simple and its
normalized eigenvector \(\psi_0\) is positive. Replacing a real
top eigenvector by its absolute value increases its Rayleigh
quotient strictly if the vector has both signs on sets of
positive measure. Applying the kernel to the nonnegative
vector then gives a positive representative. Two independent
real top eigenvectors would give orthogonal top eigenvectors
of fixed sign, which is impossible. Use \(T=K/\lambda_0\) on
the range of \(\Pi\). The eigenvector \(\psi_0\) lies in this
range, and multiplication by \(f_\beta\) preserves it.

Let \(C_{\beta,M}(k)\) be the connected covariance of the
two marks \(k\) coarse steps apart on a periodic fiber of
\(M\) coarse steps, with \(0\le k<M\). Its uncentered
two-point reading is
\[
 \frac{\operatorname{Tr}(f_\beta K^k f_\beta K^{M-k})}
      {\operatorname{Tr}(K^M)} .
\]
The one-point reading has the same cyclic form with one
mark. For fixed \(k\) and fixed transverse extents,
\(T^{M-k}\) converges in trace norm to the projection on
\(\psi_0\) by summability of the eigenvalues and simplicity
of the largest eigenvalue. Hence the vacuum covariance is
\[
 C_\beta(k)=\lim_{M\to\infty}C_{\beta,M}(k)
     =\langle f_{\beta,c}\psi_0,\ T^k f_{\beta,c}\psi_0\rangle,
 \qquad f_{\beta,c}=f_\beta-\langle\psi_0,f_\beta\psi_0\rangle .
                                                        \tag{1}
\]
It is a moment of a positive measure on the normalized
transfer spectrum. Centering removes the vacuum eigenvector.

## 2. A covariance bound uniform in separation

Scale the forest free link logarithms by \(\sqrt\beta\).
For any one or two links at arbitrary relative positions,
R487b (23) and Pinsker's inequality bound the total variation
distance to the corresponding Gaussian marginals by
\(O_d(\beta^{-1/2})\). The Gaussian has scalar covariance
\(D_0^{-1}\) in each of the three quaternion colors. In the
scaled logarithm \(X_e\) the mark differs uniformly by
\(O(\beta^{-1})\) from
\[
                            \varphi(X_e)=\min\{1,|X_e|^2/2\}.
\]
For bounded \(|X_e|\) this is the cosine Taylor estimate.
For \(|X_e|\ge3\) both marks equal one within the principal
logarithm chart, by
\(1-\cos u\ge2u^2/\pi^2\) for \(0\le u\le\pi\).
The Gaussian mark is bounded and globally Lipschitz.
Comparing the two-point test and the two one-point tests
controls the covariance difference by \(O_d(\beta^{-1/2})\)
uniformly in \(M\), the transverse extents, and the separation.

The R483b Green function bound gives a Gaussian cross
covariance between the two link variables of size
\(C_d e^{-c_d\min(k,M-k)}\). Interpolate their Gaussian
joint law between independent marginals and its actual
cross covariance, keeping the two diagonal covariances
fixed. Gaussian integration by parts differentiates the
test expectation along this interpolation as a sum of
cross-covariance entries times expectations of products
of first derivatives of the two marks. Smooth approximations
to \(\varphi\) have the same uniform Lipschitz bound and
converge to the test. This gives the same exponential
bound for the Gaussian connected covariance. The coincident
test is bounded by its variance. Thus, with constants
\(c,C>0\) depending only on the dimension and this choice
of mark, for \(\beta\ge1\),
\[
 |C_{\beta,M}(k)|\le
       C\bigl(e^{-c\min(k,M-k)}+\beta^{-1/2}\bigr).
\]
Taking the time limit in (1) for each fixed \(k\) gives
\[
                    0\le C_\beta(k)\le
                       C(e^{-ck}+\beta^{-1/2}).             \tag{2}
\]
The estimate uses a two-link marginal even when the
separation grows.

## 3. Low physical-rate marked weight

Let \(\mu_\beta\) be the spectral measure of the centered
vacuum mark in (1), written in the coarse-step variable
\(x=-\log t\) for an eigenvalue \(t\) of \(T\). A zero
eigenvalue is at \(x=+\infty\). For \(0\le s<c\) and any
integer \(k\ge1\), positivity and (2) give
\[
       \mu_\beta([0,s])
           \le e^{sk}C_\beta(k)
           \le C\bigl(e^{-(c-s)k}+\beta^{-1/2}e^{sk}\bigr).
\]
Choose \(k=\lfloor(\log\beta)/(2c)\rfloor\) at large beta and
enlarge the constant on a bounded beta range. Uniformly in
the transverse extents,
\[
                     \mu_\beta([0,s])
                    \le C'\beta^{-(1-s/c)/2}.               \tag{3}
\]
In particular the marked weight below the fixed coarse
rate \(c/2\) is \(O(\beta^{-1/4})\).

For fine physical time spacing \(a\), the physical energy
is \(x/(2a)\). For every fixed \(\Lambda<\infty\) and
\(2a\Lambda<c\), equation (3) bounds the physical marked
weight on \([0,\Lambda]\) by
\[
                     C'\beta^{-1/2+a\Lambda/c}.
\]
Along \(a\to0\) and \(\beta\to\infty\) this is
\(\beta^{-1/2+o(1)}\). If \(a\log\beta\) stays bounded,
the bound is \(O(\beta^{-1/2})\) at each fixed \(\Lambda\).
A multiplicative renormalization \(Z(a,\beta)\) of the
centered mark multiplies the bound by \(|Z(a,\beta)|^2\).
The corresponding vanishing requires that product to
tend to zero.

The estimate concerns one bounded mark in the exactly
flat conditional vacuum. A statement about the whole
transfer spectrum would require further control of
spectral weights. A physical Wilson conclusion would
also require a comparison with the unconditioned law
and the renormalized observables of its returned theory.
