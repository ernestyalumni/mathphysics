# YM-R501. Exponential local covariance bounds on the hard flat Wilson fiber

## Result

For the exact periodic SU(2) Wilson law with every straight factor-two
coarse link prescribed to be the identity, consider two marks with fixed
finite supports \(F,G\) in the free link logarithms. Their connected
covariance is bounded by
\[
   \frac{C}{\beta} L_f L_g
          \left(e^{-\alpha d(F,G)}+e^{-b\beta}\right),       \tag{1}
\]
where \(L_f,L_g\) are their Lipschitz constants in the unscaled
logarithms. The constants are uniform in the torus sizes and the support
positions. Only a neighborhood of the first support is restricted
temporarily to a small chart. For the R488 one-link mark in the exact
hard flat conditional vacuum this implies exponentially small spectral
weight below any fixed coarse rate less than a constant given by (1).

## Labels

**Conjectured.** Conditional paper argument using the free-coordinate
coercivity and finite range in R483b (4), the exact flat-fiber moments in
R487 (18), and the transfer representation in R488 (1) for the last
conclusion. The estimates do not use the Gaussian marginal entropy of
R487b. Constants may depend on the fixed lattice dimension and the
support sizes. They are independent of the number of integrated
coordinates.

## Evidence

### 1. Coordinates, distances and moments

Take periodic fine extents \(L_i=2m_i\) with \(m_i\ge2\), in fixed
dimension \(d\ge2\), and use the rooted factor-two forest of R483b.
A free link coordinate \(y_e\) belongs to the radius-\(\pi\) principal
ball in \(\mathbb R^3\). In these coordinates the exact flat-fiber
probability \(\nu\) has density proportional to
\[
 e^{-\beta H(y)}\prod_e j(y_e),\qquad
 j(y)=\tfrac{1}{2\pi^2}\left(\tfrac{\sin|y|}{|y|}\right)^2.
\]
Each plaquette term depends on a bounded set of free links. Use
the torus \(\ell^1\) distance of the link base sites plus one if
their orientations differ. Let \(R\) bound the distance between
any two links in one plaquette and write \(d(F,G)\) for distance
between supports in this metric. A radius-\(r\) neighborhood of
\(F\) has at most \(C_d |F|(1+r)^d\) links.

Lipschitz continuity of \(f(y_F),g(y_G)\) refers to the Euclidean
norms on products of principal balls. Values assigned at the cut
loci are null for \(\nu\). No regularity across the group cut is
needed. In particular the chart bound
\[
 |f(y_F)-f(0)|\le L_f\left(\sum_{e\in F}|y_e|^2\right)^{1/2}
\]
holds along the segment inside the chart. R487 (18) gives, for
\(\beta\ge1\), every fixed \(p\ge2\), and any fixed \(r_0>0\),
\[
 \begin{split}
 \|f-f(0)\|_{p,\nu}&\le C_{p,d} L_f\sqrt{|F|/\beta},\\
 \nu\{|y_e|>r_0\}&\le C_d e^{-a\beta},\qquad
                       a=c_d r_0^2>0.                    \tag{2}
 \end{split}
\]
The moment bound uses Minkowski on the sum of squares and uniform
single-link moments. It holds for \(g\) as well. In particular
Cauchy--Schwarz gives the finite contact bound
\[
 |\operatorname{Cov}_\nu(f,g)|\le
       C_d L_fL_g\sqrt{|F||G|}/\beta.                       \tag{3}
\]

### 2. Weighted covariance with a good boundary

Let \(Q\) be any finite set of free links. Let \(\partial Q\) be
the exterior free links occurring with \(Q\) in a plaquette. Fix
boundary coordinates \(u_b\), \(b\in\partial Q\), with
\(\max_b|u_b|\le r_0\). Write \(\nu_{Q,u}\) for the conditional
law on \(Q\) further restricted to \(\max_{e\in Q}|y_e|\le r_0\).
Outside links beyond \(\partial Q\) contribute only an overall
constant to the conditional density.

There is a dimension-dependent \(r_0>0\) for which the quadratic
form of the plaquette Hessian in \(Q\), on this product of balls,
is bounded below by a positive constant. Indeed, at zero with
flat boundary this is the principal compression of the matrix
\(D_0=C_f^*C_f\), which is bounded below by R483b (4). The
operator norm change is \(O_d(r_0)\), since every Hessian block
changes by \(O_d(r_0)\) and the number in each row and column is
bounded. This also bounds the change at \(y_Q=0\) with any of
the stated boundary values.

For clarity, use a convex wall approximation to avoid boundary
regularity at corners of the product of balls. For each
plaquette involving \(Q\), take its degree-two Taylor polynomial
in its interior coordinates about zero, holding \(u\) fixed.
Extend this polynomial to the full Euclidean space and add the
Taylor remainder times a product of smooth cutoffs. The cutoff
on each interior link equals one up to radius \(r_0\) and
vanishes from radius \(2r_0\) outward. The degrees zero through
two of the Taylor remainder are zero at the expansion point.
Its derivatives of orders zero, one and two on the cutoff
support have bounds \(C_d r_0^{3-j}\) at order \(j\). Including
the derivative powers \(r_0^{-1},r_0^{-2}\) of the cutoffs,
the modified remainder has Hessian \(O_d(r_0)\) everywhere.
The bound on the block row and column sums is uniform in \(Q\).
The extended energy agrees with the original on the small balls
and has Hessian at least \(mI\) on the full space for a
fixed \(m>0\), after choosing \(r_0\) sufficiently small.

The radial function \(h=-\log j\) has
\(h''(r)=2(\csc^2 r-r^{-2})\ge0\) and \(h'(0)=0\).
Extend \(h\) to a smooth radial convex function with bounded
Hessian by keeping \(h''\) near \([0,r_0]\) and tapering it
smoothly to zero before radius \(\pi\). Add a radial convex
wall at each link of strength \(n\) that vanishes on the closed
radius-\(r_0\) ball and is strictly positive outside. For
example integrate a bounded smooth nonnegative second radial
derivative that is zero up to \(r_0\) and positive thereafter,
with zero initial value and slope. For each finite wall strength
the full potential \(V\) has globally bounded Hessian and
\(\nabla^2 V\ge m\beta I\). The Haar and wall terms add only
diagonal link blocks. The off-diagonal Hessian blocks have
range at most \(R\) and absolute block row and column sums at
most \(K_d\beta\), independent of wall strength and \(Q\).
By dominated convergence as \(n\to\infty\), the finite-wall
laws converge to \(\nu_{Q,u}\), including the moments of
Lipschitz functions of finitely many coordinates.

Here is the weighted covariance estimate with all wall-dependent
diagonal blocks kept in the lower bound. For a smooth Lipschitz
\(g\) supported on \(B\subset Q\), set
\(W_e=e^{\alpha d(e,B)}I_3\). For every \(y\),
\[
 \|W^{-1}(\nabla^2 V(y))W-\nabla^2 V(y)\|_{2\to2}
                       \le K_d\beta(e^{\alpha R}-1).
\]
This follows from the block row and column sums, since diagonal
blocks have no weight change. Choose \(\alpha>0\) with
\(K_d(e^{\alpha R}-1)\le m/2\).
For the diffusion \(dY_t=-\nabla V(Y_t)\,dt+\sqrt2\,dB_t\)
on the full space, its derivative in the starting coordinates
satisfies
\(\dot J_t=-(\nabla^2V(Y_t))J_t\), \(J_0=I\).
The previous norm estimate and the lower Hessian bound give
\(\|W^{-1}J_t W\|_{2\to2}\le e^{-m\beta t/2}\).
Because
\(\nabla P_t g(y)=\mathbb E_y[J_t^{\mathsf T}\nabla g(Y_t)]\),
Jensen's inequality and stationarity yield
\[
               \|W\nabla P_tg\|_2
                    \le e^{-m\beta t/2}\|\nabla g\|_2.
\]
The norms are for the finite-wall probability. The diffusion
has the gradient-form integration by parts
\(-\mathbb E[f(\Delta-\nabla V\cdot\nabla)h]
 =\mathbb E[\nabla f\cdot\nabla h]\).
Strong convexity also contracts synchronously coupled initial
conditions, giving \(P_t g\to\mathbb E g\) in \(L^2\)
for Lipschitz \(g\) at each fixed finite volume. Integrate the
time derivative of \(\mathbb E[f P_tg]\) and restrict
\(\nabla f\) to its support \(A\subset Q\). This proves
\[
   |\operatorname{Cov}_{\nu_{Q,u}}(f,g)|
       \le \frac{2}{m\beta} L_f L_g e^{-\alpha d(A,B)}.
                                                               \tag{4}
\]
In passing to the wall limit one may extend each test in the
Euclidean norm on its own coordinates with the same Lipschitz
constant, and smooth that extension without adding coordinates.
This uses only the small balls for the conditional tests.

For the all-link good event, (4) already applies with \(Q\)
equal to all free links. Its complement has probability at
most \(C_d N e^{-a\beta}\) by (2), where \(N\) is the number
of free links. Total variation from conditioning is exactly
that complement probability. This bounds the covariance error
for bounded marks by \(6\|f\|_\infty\|g\|_\infty\) times the
probability. The global comparison is useful when
\(N e^{-a\beta}\) is small. Its error gives no bound as the
period grows at fixed \(\beta\).

### 3. Local removal of the cutoff

Write \(s=d(F,G)\), assume \(s\ge2\) and nonempty supports,
and choose
\[
 r=\min\{\lfloor s/2\rfloor,\lfloor\beta\rfloor\},\qquad
 Q=\{e:d(e,F)\le r\}.
\]
Then \(F\subset Q\) and \(G\subset Q^c\). Denote by \(\mathcal A\)
the good event on \(Q\cup\partial Q\) and by \(q=\nu(\mathcal A^c)\)
its complement probability. The geometric bound and (2) give
\[
                 q\le C_d |F|(1+r)^d e^{-a\beta}.            \tag{5}
\]
For sufficiently large \(\beta\), depending on the fixed support
size, \(q\le1/2\). For \(q\le1/2\), the centered variables
\(f-f(0),g-g(0)\) and the equality
\(\mathbb E_\nu h-\mathbb E_{\nu\mid\mathcal A} h
   =q\mathbb E_{\nu\mid\mathcal A} h-
      \mathbb E_\nu[h1_{\mathcal A^c}]\)
give
\[
 \left|\operatorname{Cov}_\nu(f,g)-
        \operatorname{Cov}_{\nu\mid\mathcal A}(f,g)\right|
 \le C q^{1/2}\|f-f(0)\|_{4,\nu}\|g-g(0)\|_{4,\nu}.         \tag{6}
\]
For the product use Cauchy--Schwarz and the fourth moments.
For the first means use the second moments in the same
identity and \((1-q)^{-1}\le2\). This keeps the prefactor
\(\beta^{-1}\) for unscaled Lipschitz marks.

Under \(\nu\mid\mathcal A\), the conditional expectation of
\(f\) given the full exterior is \(m(u)=\mathbb E_{\nu_{Q,u}} f\).
Compare it to \(m(0)\) along \(t u\), \(0\le t\le1\). The
derivative exists in the finite-volume integral on the same
product of balls. Each exterior-link term in the derivative
is \(-\beta\operatorname{Cov}_{\nu_{Q,tu}}(f,
u_b\cdot\partial_{u_b}H(\,\cdot\,,tu))\), with \(\partial_{u_b}H\)
evaluated as the derivative with respect to the boundary argument
at \(tu\). The second test has inside-coordinate Lipschitz bound \(C_d |u_b|\) and gradient support among the links in \(Q\) within
distance \(R\) of \(b\). This follows from the bounded mixed
derivatives of plaquettes meeting \(b\). Each such link has
distance at least \(r-R\) from \(F\). By (4) the factor \(\beta\)
cancels and
\[
        |m(u)-m(0)|
              \le C_d L_f e^{-\alpha(r-R)}
                             \sum_{b\in\partial Q}|u_b|.   \tag{7}
\]
The right side has \(L^2(\nu\mid\mathcal A)\) norm at most
\(C_d L_f \beta^{-1/2}|F|(1+r)^d e^{-\alpha(r-R)}\).
Indeed each \(\|y_b\|_{2,\nu\mid\mathcal A}\le
(1-q)^{-1/2}\|y_b\|_{2,\nu}\) and (2) applies.

The other mark \(g\) is a function of the exterior. Its
covariance under \(\nu\mid\mathcal A\) therefore equals
\(\mathbb E_{\nu\mid\mathcal A}[
       (m(u)-m(0))(g-\mathbb E_{\nu\mid\mathcal A}g)]\).
The second factor has norm at most
\((1-q)^{-1/2}\|g-g(0)\|_{2,\nu}\). Cauchy--Schwarz,
(6) and (7) give (1). In detail the two errors, after
factoring out \(L_fL_g/\beta\), are bounded by constants
depending on the fixed support sizes times
\((1+r)^d e^{-\alpha r}\) and
\((1+r)^{d/2}e^{-a\beta/2}\), respectively. Since
\(r\le\beta\) and \(r\ge\min(s/2,\beta)-1\), each is bounded
by \(C(e^{-\alpha' s}+e^{-b\beta})\) for some
\(\alpha',b>0\). For bounded \(\beta\), contacts or overlapping
supports, (3) suffices after enlarging the constant. At no
step is the exterior away from \(\partial Q\) required to stay
in the small chart.

### 4. Exact conditional transfer and its limit

For the time-plane mark of R488, in its free-link coordinate
\(y_e\) take \(f_\beta=\min\{1,\beta(1-\cos|y_e|)\}\).
It lies in \([0,1]\) and has Lipschitz constant at most
\(\sqrt{2\beta}\) in the principal chart. Where unsaturated,
\(\beta^2\sin^2 r\le 2\beta^2(1-\cos r)\le2\beta\).
Translations of this mark by \(k\) coarse time steps have
time separation \(2\min(k,M-k)\) on a torus of \(M\) coarse
time steps. Form the finite-period covariance by subtracting
the product of the two finite-period means in the exact law.
Equation (1), including (3) at contact, yields
\[
 |C_{\beta,M}(k)|\le
       C\big(e^{-c\min(k,M-k)}+e^{-b\beta}\big).             \tag{8}
\]
This is a bound on the exact finite-period law. The constants
are uniform in \(M\) and the transverse extents. In particular
the small-chart restriction is absent before taking any limit.

At fixed \(\beta\), fixed transverse torus and fixed \(k\), use
the exact conditional transfer \(K\) from R488 and its positive
simple top eigenvector \(\psi_0\). The cyclic trace tends to the
vacuum two-point function because
\((K/\lambda_0)^{M-k}\) tends to the vacuum projection in trace
norm. The subtracted finite-period means tend to the vacuum
mean, so the limiting vector is the centered
\((f_\beta-\langle\psi_0,f_\beta\psi_0\rangle)\psi_0\).
Writing \(x=-\log t\) for the normalized positive transfer
spectral value \(t\), its measure \(\mu_\beta\) is positive and
has moments \(C_\beta(k)=\int e^{-kx}\,d\mu_\beta(x)\) for
\(k\ge1\). The limit of (8) gives
\(C_\beta(k)\le C(e^{-ck}+e^{-b\beta})\). For \(0\le h<c\),
positivity yields
\[
 \mu_\beta([0,h])\le
 C\left(e^{-(c-h)k}+e^{-b\beta+hk}\right).
\]
Taking \(k=\lfloor b\beta/c\rfloor\) at large \(\beta\), and
bounding by the variance at bounded \(\beta\), gives
\[
                   \mu_\beta([0,h])\le
                   C' e^{-b\beta(1-h/c)}.                 \tag{9}
\]
The bound remains uniform in the finite transverse torus.
The order of limits used is \(M\to\infty\) at fixed \(\beta\)
for each \(k\). The subsequent choice of \(k\) in (9) depends
on \(\beta\).

## Not done / not checked

The additive error in (8) remains positive at fixed \(\beta\)
as the separation tends to infinity. Equation (9) bounds the
weight of a single bounded mark and does not exclude support
in that interval. This concerns the exactly hard flat
conditional fiber. There is no estimate for the ordinary
unconditioned law or for a growing collection of marks.
The model-family review and a human or kernel check are
pending. This is a paper argument and no measurements ran.
