# YM-LEM8gjr — Stress review of convex heat-bath and compact chart estimates

**Verdict:** REVIEW accept for LEM8g at
4b697772c4bece500af740a909801151d2d94c0b and LEM8j at
31c0f076d7a92a96be014312b6d3304de7470e42, as finite-dimensional
conditional estimates. The all-origin normalization and local freezing
qualification are made explicit below. The good-chart probability
at physical volume and the full compact-Wilson (F) remain open.

## 1. The Bochner block form and its domain

For \(f=Lh\), \(P_B L_Bh=0\) follows by integrating only the chosen
coordinate derivatives against the conditional density. Since each
coordinate occurs r times, \(\sum_B L_B=rL\). Orthogonal projection
of f and Cauchy--Schwarz on the block-indexed direct sum give the
displayed (2) with exactly \(r^{-1}\) in both squared norms.
The partial Bochner identity is the full identity on the conditioned
coordinate space. Its Hessian term is bounded by \(\Lambda\) times
the restricted gradient square. Each coordinate gets weight one
and each Hessian-square entry weight at most one after averaging.
The full Bochner form has lower Hessian bound \(\lambda\), so the
comparison constant is \(\Lambda/\lambda\).

For the range argument, orthogonality of \(g\in L^2(\mu)\) to the
range of L on compact smooth functions gives
\(\operatorname{div}(e^{-U}\nabla g)=0\) in distributions.
On each compact set the smooth strictly positive coefficient gives
the required local elliptic regularity. With a smooth cutoff
\(\chi_R\), multiplication of the equation by \(\chi_R^2g\)
and Young's inequality gives
\[
 \int \chi_R^2|\nabla g|^2\,d\mu
 \le4\int |\nabla\chi_R|^2|g|^2\,d\mu
 \le4C^2R^{-2}\|g\|_{L^2(\mu)}^2.
\]
For arbitrarily large R this forces g to be constant. The finite
sum of conditional projection forms is continuous on \(L^2\),
so density of this range in the centered space suffices for
the all-function inequality.

On the bounded product of smooth connected convex cell domains
I checked the additional boundary term. At the face of cell i the
outward normal is supported only in that cell and the second
fundamental form vanishes in all other product directions.
A Neumann tensor eigenfunction product has the required normal
derivative zero on each face. For a partial operator that includes
i its boundary Hessian contribution is identical to the full
one there. If it omits i there is no such partial integration
boundary. The r-fold count therefore preserves the nonnegative
full boundary term. Lower-dimensional intersections of faces do
not contribute extra integrals for these smooth product functions.

The weak solution of the weighted Neumann equation exists on the
finite connected product by its ordinary finite-domain Poincare
bound and the bounded positive density on the closure. The
variational equation tested with \(e^U\phi\), for unweighted
\(H^1\) test functions \(\phi\), gives
\[
 \int \nabla h\cdot\nabla\phi\,dz
   =\int(f-\nabla U\cdot\nabla h)\phi\,dz .
\]
Thus h belongs to the graph domain of the unweighted Neumann
Laplacian, with the displayed right side in \(L^2(dz)\).
The product Neumann tensor eigenbasis approximates in that graph
norm and in \(H^1\), and \(\nabla U\) is bounded on the compact
product. It follows that its smooth truncations approximate
Lh in the weighted \(L^2\) norm. The argument needs actual
product factors and smoothness up to their boundaries, as
stated; it does not apply to general coupled convex charts.

For regular cubes of side u no larger than half the fitting
periodic side, the normalized pair coverage is the product of
the one-dimensional overlap fractions
\((1-d_a/u)_+\) in the four periodic coordinate distances.
The elementary product inequality gives
\(1-w_{ij}\le\min(1,\sum_a d_a/u)\).
The row-moment estimate on the Hessian difference then follows
by symmetry and \(2|h_i h_j|\le h_i^2+h_j^2\).
This independently verifies (3), including the normalization.
Freezing whole independent coordinate cells retains the coverage
r and the principal-submatrix bounds. If scalar components of
a log ball are frozen separately, the remaining positive-radius
sections are balls in lower dimension; a degenerate section
must be interpreted on its actual remaining affine space.

The noncompact application assumes the uniform physical Hessian
comparison of LEM8f. LEM8's chart insertion norm squared is at
most 22 and the plaquette quadratic form at most 24, by the
source incidence calculation. Its zero-average or zero-path
coercivity lower bound \(1/224\) applies on the remaining
constraint fiber. Hence the LEM8g constants
\(\lambda/224\) and \(528\Lambda_*\) follow under that input.
The proof supplies no first spatial moment for the effective
nonlinear Hessian merely from its quadratic comparison.

## 2. Covariant reference and explicit coercivity

I reopened Hexagon v7 main.tex:25091–25142 (block tree and linear
average), 32939–32956 (projected average), 33059–33090 (global
root inverse), 33354–33372 (conditional fiber density), and the
local counts in 25142–25182.

For the projected tangent put
\(g(t)=e^{tX_0}c,\ell_a(t)=e^{tX_a}c,u_a(t)=e^{tY_a},
w_a(t)=e^{tY'_a}\). Since the reference relative paths
are identities, differentiation of the first and second
relative paths gives
\[
 A'(0)=\tfrac1{16}\sum_{a\ne0}
  [\operatorname{Ad}_{c^{-1}}(-2X_0+2X_a+Y_a)+Y'_a].
\]
The projected link left tangent is \(X_0+\operatorname{Ad}_c A'(0)\).
Setting it to zero gives the LEM8j formula (1), including the
root coefficient \(1-14/16=1/8\).

The proposed uniform coercivity can be made explicit. In a block,
for an active inside link of direction \(\mu\), let the higher
nonzero offset bits be cleared in descending order. The
plaquette between each successive \(\mu\)-link has both
transverse \(\nu\)-links on the tree, since all the higher
bits have already been cleared. After at most three steps
the \(\mu\)-link is itself on the tree. Hence its tangent equals
a signed sum of these internal plaquette curls. If an internal
plaquette has directions \(\mu<\nu\), its total squared
Cauchy--Schwarz weight over the participating active links is
at most
\[
 2^{3-\nu}(c+1)+(3-\nu)2^{2-\nu}\le8
\]
where c is the number of higher-than-\(\mu\) offset bits below
\(\nu\). This follows by choosing independently the
cleared higher bits above \(\nu\); the path length is
\(c+1\) plus their count. Thus \(I=\sum_{\rm inside}|Y|^2
\le8Q_0\), with \(Q_0\) the internal curl-square sum.

On a fixed pair the eight crossing tangents lie on the
transverse cube \(\{0,1\}^3\). A type-one plaquette written
as crossing, inside, reverse crossing, reverse inside gives
the left logarithmic derivative
\(X_a-X_b+\operatorname{Ad}_cY_R-Y_L\), up to the orientation
of that plaquette. Consequently
\(\|X_a-X_b\|^2\le3(\|P_p\|^2+\|Y_R\|^2+\|Y_L\|^2)\).
In the transverse cube use the Walsh characters independently:
the ordinary graph Laplacian has eigenvalues \(2|S|\)
indexed by the subsets S of the three coordinates. Its
nonzero gap 2 gives
\[
 \sum_a|X_a-\bar X|^2
 \le\tfrac32\sum_{\rm edges}
          (|P_p|^2+|Y_R|^2+|Y_L|^2).
\]
By (1),
\(\bar X=-\tfrac1{16}\sum_{a\ne0}(Y_a+\operatorname{Ad}_cY'_a)\).
There are fourteen terms, so
\(8|\bar X|^2\le(7/16)\sum_{a\ne0}(|Y_a|^2+|Y'_a|^2)\).
Both bounds hold with arbitrary c, since the transports are
orthogonal. An inside \(\nu\)-link occurs at most once in
a type-one plaquette for each transverse \(\mu\ne\nu\),
and in at most two longitudinal mean terms. Summing over
pairs and using the decomposition about the mean gives
\[
 \sum_{\rm inside}|Y|^2+\sum_{\rm nonroot}|X|^2
 \le (1+3\cdot3/2+2\cdot7/16) I+\tfrac32 Q_1
 \le51 Q_0+\tfrac32 Q_1.
\]
Here \(Q_1\) is the type-one curl-square sum and we used the
larger all-crossings norm as a bound on the free norm. Thus
\(d_*=1/51\) is one valid constant in LEM8j (2). The exact
counts are local coordinate counts and remain valid at
periodic seams when the fitting blocks and their neighbors
are distinguished (the source fitting period is at least
two coarse blocks). No flat coarse holonomy assumption was
used in this coercivity estimate.

## 3. Compact inverse, Haar density and support

The source Theorem 441 gives the analytic inverse of the
projected path map on a fixed finite product of SU(2)'s with
positive Jacobian at every point. Its non-root inputs are only
the seven crossings of the pair and the inside links in its
two endpoint blocks in the pair direction. Composition with
the exponential of the independent log coordinates, and
compactness of that finite parameter product, bound every
fixed finite derivative order uniformly in c. Proposition
444 gives exactly the conditional Haar density with the
product of inverse Jacobians. The independent \(15\) tree
gauge variables can be retained as fixed throughout the
fiber projection on invariant functions.

For each type-zero and type-one plaquette the reference
holonomy is I. Its action Hessian in the quaternion angle
normalization is the square of the first holonomy variation,
since the action derivative vanishes at I. The type-two
reference holonomy is the coarse plaquette. When it is
small the logarithm is smooth and the radial action
\(1-\cos|Z|\) is convex near zero with gradient \(O(\delta_0)\).
The chain rule bounds only its potentially negative term by
\(C\delta_0\) on its finite support. After deleting the other
type-two terms as specified, bounded support incidence and a
uniform third derivative give \(Cr_0\) in operator form for
the variation of the Hessian throughout the chart. The
positive lower bound just proved therefore survives at
sufficiently small fixed \(\delta_0,r_0\). The log Haar
factor and positive local inverse Jacobians have bounded
second derivatives on the same fixed balls. Their additive
Hessian bound is independent of beta and volume, and can be
absorbed at sufficiently large beta. Finite interaction
range gives the uniform first moment \(O(\beta)\).

An inside free link in block y and direction \(\mu\)
changes the reconstructed root of its outgoing pair and
the root of the pair based at \(y-e_\mu\) only. A nonroot
crossing changes its own root only. If a fine exterior is
held fixed and all chart variables outside the last
\(m-1\) block layers of an aligned \(m\)-block cube are
fixed, varying the retained chart cells therefore changes
no exterior link. Conditional on c and the independent
tree variables, the fine exterior is measurable from the
fixed chart data. Nested conditional expectations give the
stated variance direction.

To apply the aligned estimate to the source all-origin fiber
form, use the geometry in YM-AM3. For a fine cube of side N
choose the contained aligned cube of
\(m=\lfloor(N-1)/2\rfloor\) blocks, beginning at the smallest
even base point in the cube componentwise. Each aligned
origin has sixteen fine preimages on an even periodic torus.
A larger variation set has larger conditional variance, with
c retained in the conditioning. Thus
\[
 \Phi_N\ge(2m/N)^4\Phi_{\rm al}.
\]
The source all-origin (F) receives the explicit factor
\((N/(2m))^4\) in addition to the LEM8g/J aligned constant.
This tends to one as N grows. No silent omission of a
volume or coverage normalization is needed.

## 4. Deterministic chart localization and defective charge

The inside-link loop argument above also works on the group
before linearization. Clearing a higher offset bit changes
the link by a conjugate of one fine plaquette, with the
transverse tree links identity. The angle of any inside
active link is at most \(3\alpha\) if all inside plaquette
angles are at most \(\alpha\). Each adjacent crossing relation
then changes the crossing by distance at most
\(\alpha+3\alpha+3\alpha=7\alpha\).
A transverse path of at most three steps gives distance
at most \(21\alpha\) to the root. In the projected formula
the fourteen relative paths are at distance at most
\(24\alpha\) to I. Projection has the source Lipschitz
bound, also after converting to the angle normalization,
so \(|A|\le21\alpha\). The nonroot link's relative angle to
c is then at most \(42\alpha\), hence inside the log ball
if alpha is small enough.

At a coarse plaquette the four root paths form the
boundary of a two-by-two fine face tiling: their offset-zero
inside links are tree links. Cancelling common oriented
edges after the appropriate transports expresses this
holonomy as the product of four conjugated fine plaquettes.
Angle subadditivity gives \(4\alpha\), and replacing each
root by its projected link adds at most \(21\alpha\) for
each edge from the corresponding local two-block data.
The coarse angle is at most \(88\alpha\) when all the
finitely many relevant plaquettes are small. These explicit
loose bounds verify the claimed fixed-neighborhood failure
implications including seams.

For the good-chart measure the weighted comparison to the
full \(c\)-fiber is just minimization of squared distance
to functions of its exterior, restricted to the good event.
This holds without independence of that event and the
exterior. The law of total variance with the good mean as
a candidate gives the bad mass times oscillation squared.
Taking the trivial bound on coarse-bad fibers shows that
the integrated defective coefficient can be bounded by the
probability of either a bad coarse plaquette or a bad chart
coordinate. Only the integrated probability is used.
The local implication bounds this probability by a union
bound over fine faces, with a lattice-volume factor. At
fixed finite volume it can be small as beta tends to
infinity (the partition has a polynomial lower bound from
a small product of identity neighborhoods and the bad face
has positive action cost), with no corresponding uniform
estimate along the physical refinement furnished here.

For the suggested further local freezing, every
interaction factor meeting an out-of-ball coordinate must
have its entire free-variable support frozen, and every
deleted bad coarse-plaquette term must be made constant by
freezing all its chart arguments. This precise support
buffer ensures that factors depending on the remaining
variables only see good coordinate values. Merely freezing
the bad coordinates while retaining adjacent free variables
would not justify comparison with the good chart. The law
of the random frozen information still needs a separate
estimate. No such comparison or volume-local defect follows
from the two reviewed packets themselves.
