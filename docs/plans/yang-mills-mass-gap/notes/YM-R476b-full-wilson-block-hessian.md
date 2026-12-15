# YM-R476b. True one-block Wilson action on the small boundary chart

The R476 restricted comparison extends to the full interior
integral, uniformly for boundary chords in its small product
chart. Use all faces of the closed block, including its boundary
faces, and call the full negative log integral \(F_{\rm full}(u)\).
Terms from the lattice outside the block are outside this
definition. The boundary Haar coordinate density may be multiplied
afterwards. It contributes a separate bounded Hessian.

## Uniformly small omitted probability

For an arbitrary block configuration let
\(\Theta^2=\sum_p\theta_p^2\), where \(\theta_p\) is the plaquette
angle. First apply the ordered axial tree gauge on the full box.
Every link in the ordered axial gauge, including every non-tree
link traversed by an R475 loop, has angle at most \(C_db^{1/2}\Theta\).
Indeed its rooted edge loop is the strip formed by sliding the
edge past \(O_d(b)\) transverse steps along the ordered paths.
Its distinct faces are contained in the closed block and give
this bound by Cauchy–Schwarz. In the
R475 boundary-tree and column gauge each chord angle is the
angle of a rooted loop of length \(O_d(b)\), regardless of
the gauge in which that loop is evaluated. Estimating it in
the axial gauge gives a bound \(C_db^{3/2}\Theta\).

For \(\|u\|_\infty\le\rho_B=C_db^2r\), the center displacement
of each interior chord in R476 is at most
\(C_db^{(d+6)/2}r\). Take a larger fixed constant for the
radius
\[
                       \mathcal R = C_R b^{(d+6)/2}r
\]
of the shifted chart, with \(\mathcal R\) still small.
An omitted configuration has a chord angle at least
\(\mathcal R/2\), using the change of variables described
below. The preceding global angle bound and
\(1-\cos\theta\ge 2\theta^2/\pi^2\) give
\[
             S_{\rm Wilson}\ \ge\ c_d C_R^2 b^{d+3}r^2 .
\]
For a uniform lower bound on the full normalizer, restrict
each interior chord to the identity ball of radius \(r\).
The \(O_d(b^{d-1})\) faces touching boundary chords cost at
most \(C_d\rho_B^2\) each. The remaining faces cost at most
\(C_d r^2\) each. Thus \(S_{\rm Wilson}\le C_db^{d+3}r^2\)
on that product, with Haar mass at least
\(\exp[-C_db^d(1+|\log r|)]\).
Choose \(C_R\) large enough. The omitted conditional mass
\(q(u)\) satisfies
\[
 q(u)\le \exp[-c_d\beta b^{d+3}r^2+C_db^d(1+|\log r|)] .    \tag{1}
\]
This bound is uniform on the boundary chart. For example the
R476 scales make the first term dominate the second. The
larger constant \(C_R\) preserves its small-radius Hessian error.

## Put both derivatives on fixed domains

Choose a smooth compactly supported cutoff in an identity
exponential chart on SU(2), equal to one on a fixed smaller
ball. For each small vector \(a\) flow for time one along the
chart vector field \(\chi(X)a\), extended by zero. Its group
diffeomorphism \(G_a\) agrees with \(X\mapsto X+a\) for every chart point whose swept
segment \(X+ta\), \(0\le t\le1\), lies in the fixed inner ball.
Choose the boundary and integration radii so all such segments
remain there. Its group
displacement is at most \(C|a|\) everywhere. Both the full
integral and the restricted integral can therefore use the
same smooth potential on the full Haar product, with
\[
        U_{\rm interior}=(G_{(Lu)_e}(Y_e))_e.
\]
The restricted domain is the fixed product \(|\log Y_e|\le
\mathcal R\). The Jacobian of this change accounts for the
same interior Haar factors as R476 after passing to log
coordinates inside the product. Outside the product some
\(Y_e\) has angle above \(\mathcal R\). Choose \(C_R\) so its
displacement under the flow is at most \(\mathcal R/2\).
This supplies the omitted angle used in (1).

## Derivative error and comparison

In a boundary direction \(\xi\), the derivative of the
transformed potential on the full product is bounded
pointwise by
\[
 C_d(\beta+1)b^{(d+3)/2}\|\xi\|_2 .
\]
This uses the sum of boundary and interior link displacements,
Cauchy–Schwarz over the links, \(\|L\|\le C_db^{3/2}\),
and uniform derivatives of the compact flow. The second
derivative in that direction is at most
\(C_d(\beta+1)b^3\|\xi\|_2^2\) in absolute value by
bounded face incidence and the same displacement bound.
Include the flow log Jacobian in both estimates.

The full and restricted log integral Hessians are both the
mean second derivative minus the variance of the first.
Their probability laws differ by total variation \(q(u)\).
The preceding derivative bounds give an operator-norm
difference at most
\(C_d q(u)(\beta+1)^2 b^{d+3}\).
The harmonic Schur form on boundary chords has smallest
eigenvalue at least \(c_db^{-(d+4)}\). This follows by
minimizing the full coercive quadratic form over the
interior. Relative to \(\beta S_{\rm harm}\), the difference
is at most \(C_d q(u)\beta b^{2d+7}\) for \(\beta\ge1\).
It tends to zero uniformly at the R476 scales.

Combining with R476 gives a two-sided Hessian bound for
the genuine full \(F_{\rm full}\), with total relative
error \(C_d b^{d+4}(\rho_X+\beta^{-1})+
C_d q(u)\beta b^{2d+7}\). Adjoint symmetry gives
\(DF_{\rm full}(0)=0\), and the boundary product chart is
convex, so the estimate also compares the increment above
the zero-boundary effective action. This uses ordinary
SU(2) Wilson probabilities on one block. The comparison
of interacting coarse blocks, including boundary chart
transitions and repeated scales, remains open.

**Status.** The fixed-domain flow and uniform omission argument
were supplied by an independent Codex reviewer of R476. The
argument uses the same block action and conventions as R475
and R476. An independent Kimi K3.1 review agreed with the one-block
bound and requested the explicit strip and swept-flow clauses above.
Its review digest is
`60f8d50ea3c6580a69fffccabbce8855e3e980e865b9d9c9ad6812546eba8649`.
For the restricted Prékopa lower bound in R476, subtract only
the boundary quadratic or keep the remaining Gaussian factor
in the interior integrand.
