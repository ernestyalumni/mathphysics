# YM-R475. A fixed-boundary block variance bound with a rare-event defect

In the ordinary periodic SU(2) Wilson law take a rectangular block
\(\mathcal B\) that embeds without wrapping, with lattice sides
between \(b\) and \(2b\). Condition on all links except those
having at least one endpoint in the strict interior. Every
plaquette incident to a varying link is entirely in the block.
Let \(y\) denote the fixed exterior and \(\mu_y\) the conditional
law. Put \(p_y=\Pr(\text{some block plaquette angle exceeds }r\mid y)\).

For gauge-invariant real observables \(f\) smooth in the block
variables and \(b^{7/2}r\) sufficiently small, the proposed bound is
\[
 \operatorname{Var}_{\mu_y}(f)
   \le \frac{C_d b^3}{\beta}
            \mathbb E_{\mu_y}\sum_{\text{free chords }e}
                  |\nabla_e f|^2
        +p_y\,\operatorname{osc}(f)^2 .                        \tag{1}
\]
The chord gradients refer to the exact conditional tree gauge below.
This is a local estimate with a defect for fields outside a
convex chart. In the ordinary law R473 bounds the averaged defect
by \(C_db^d e^{-c_d\beta r^2}\) when \(\beta r^2\) is large and
\((\log\beta)/V\) is bounded.

## Exact conditional variables

Choose a deterministic tree of depth \(O_d(b)\) on the boundary
graph, rooted at a corner. Freeze its gauge using the exterior.
Extend inward by vertical columns from the bottom plane at each
strictly interior transverse coordinate. Include their edges from
the bottom up to the last interior plane. The final vertical edge
to the fixed top is a chord. The columns give one tree edge per
strict interior vertex. Product Haar in the varied links becomes
product Haar in the interior gauge variables and in the remaining
chords, by triangular multiplication along the rooted columns.
Each chord transformation is left and right translation conditional
on the gauge variables. The conditional action and a physical
observable do not depend on the interior gauge variables.
The fixed boundary gauge extended to the original exterior
preserves the conditional gauge-invariant law.

The loop consisting of a tree path to one edge endpoint, that
edge, and the return tree path has length \(O_d(b)\).
Commute adjacent perpendicular unit steps to group the axes,
then cancel inverse steps in a closed loop. Every interchange
uses a square contained in the block because both coordinate
intervals in the interchange are contained in the box. There
are \(O_d(b^2)\) interchanges. In the group this gives a product
of conjugated plaquettes. If all plaquette angles are at most
\(r\), all tree-gauge link angles are at most \(\rho=C_db^2r\).
If \(p_y<1\), a good completion makes this same bound hold
for the frozen boundary in its fixed gauge.

## A \(b^3\) linear curl bound

Put the variations \(v\) of frozen and tree links equal to zero.
At each level below the top, each transverse variation is a
partial vertical sum of mixed curls, because the transverse
variation on the bottom is zero and the vertical tree
variations vanish. Summing the squared bounds gives at most
\(C b^2\|d_1v\|_2^2\) for the transverse links. The top vertical
chords form a transverse function \(w\) vanishing on the
side boundary. Its transverse differences are full vertical
sums of mixed curls because both end transverse layers are
fixed. Thus \(\|\nabla_\perp w\|_2^2\le Cb\|d_1v\|_2^2\).
The Dirichlet Poincaré inequality on the transverse box gives
\[
                       \|v\|_2^2\le C_d b^3\|d_1 v\|_2^2 .
\]
A long-wavelength transverse Dirichlet mode for \(w\), with
the transverse link variation ramping from zero at the
bottom up to the last interior plane, distributes its mixed
curl evenly over the vertical column. Its norm-to-curl
ratio has order \(b^3\) in this tree gauge.

## The convex chart

Use small exponential coordinates \(X_e\) of radius at most
\(\rho\) on the varied chords, with the frozen coordinates
as constants. In addition impose the affine face constraints
\(|(d_1 X)_p|\le C(r+\rho^2)\). Each constraint is the inverse
image of a convex Euclidean ball. The product of link balls
intersected with these face constraints is a convex set
\(\mathcal C_y\). It contains every good configuration in
the chart by the product logarithm expansion. Thus
\(\mu_y(\mathcal C_y^c)\le p_y\).
For \(p_y<1\) the chart has positive conditional measure.

On this chart write \(F_p=\log U_p\). The four-link product
has uniformly bounded derivatives near the identity. In
particular
\[
 \begin{split}
 |F_p|&\le C(r+\rho^2),\\
 D F_p[v]&=(d_1v)_p+O\!\left(\rho\sum_{e\subset p}|v_e|\right),\\
 |D^2F_p[v,v]|&\le C\sum_{e\subset p}|v_e|^2.
 \end{split}
\]
For \(1-\cos|F_p|\), its Hessian in \(F_p\) is bounded
below by a fixed positive multiple of the identity near
zero. Its gradient at \(F_p\) is \(O(|F_p|)\).
The chain rule and Cauchy–Schwarz therefore lower-bound
the second variation on chord coordinates by
\[
       c|(d_1v)_p|^2-C(r+\rho^2)\sum_{e\subset p}|v_e|^2 .
\]
Sum over faces and use the bounded face incidence and
the \(b^3\) curl estimate. If \(b^3(r+\rho^2)\) is small,
the action Hessian is bounded below by \(c_d b^{-3}I\).
This follows from \(b^{7/2}r\) sufficiently small, with
the chosen \(\rho=C_db^2r\).

In exponential coordinates the negative log Haar density
adds \(-2\log(\sin|X_e|/|X_e|)\) for each chord. This is a
convex radial function on the small ball, by its radial
first and second derivatives. The conditional density
restricted to \(\mathcal C_y\) is therefore strongly
log-concave with curvature \(c_d\beta b^{-3}\).
Apply the Brascamp–Lieb variance bound on a convex domain.
One may use smooth convex approximations of the domain.
The exponential coordinate and round-metric chord derivatives
have uniformly comparable norms there.

For the full conditional variance choose the restricted
mean as the comparison constant. The inside contribution
has the variance bound just obtained times the mass of
the chart. The outside contribution is at most \(p_y\)
times squared oscillation. This gives (1) without any
inverse chart-probability factor. If \(p_y=1\) the
oscillation bound alone suffices. Averaging the defect in
the actual Wilson law gives the asserted bound from R473's
one-face tail and the number of plaquettes in a block.
Markov's inequality also gives a typical-boundary version.

## Scale and source

For \(r=\beta^{-\eta}\) and \(b\) of order \(\beta^\sigma\),
take \(0<\eta<1/2\) and \(0<\sigma<2\eta/7\).
The conditional variance coefficient is \(O(\beta^{3\sigma-1})\)
and the averaged additive defect is
\(O(\beta^{d\sigma}e^{-c\beta^{1-2\eta}})\). These rates
permit a block side tending to infinity in lattice units.
The exterior-supported fluctuations and the interaction of
the coarse blocks are separate terms in a total variance.

The underlying small- and large-field gauge-fixing context
is classical. See Bałaban, *Spaces of regular gauge field
configurations on a lattice and gauge fixing conditions*,
Commun. Math. Phys. 99 (1985), 75–102, and the convex-domain
Brascamp–Lieb variance inequality. No priority claim is made.
The forest estimate and the affine face constraints were
derived independently by a second Codex calculation.
This block estimate supplies neither mixing of the unrestricted
global law nor decay at fixed physical separation.
