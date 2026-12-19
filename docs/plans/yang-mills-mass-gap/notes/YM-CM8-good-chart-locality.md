# YM-CM8. Conditional all-function screening on the fixed native good chart

## Result and dependencies

Assume CM7 at 89ea3367a on a fixed product of balls of
SU(2) relative log coordinates, with the whole relevant
read buffer good. This note proves a quantitative
conditional locality consequence of its Hessian estimate.
The proof is for the positive finite-range conditional
potential on the good chart. The repair and signed-gas
comparison, and the selection/reveal argument transferring
the comparison back to the actual law, are separate
inputs.

Write \(I\) for the free positive fine links in a
canonical block-tree chart, \(X_i\in\mathbb R^3\) for
the logarithm at one link, and
\(\Omega=\prod_{i\in I}\{|X_i|<u_i\}\), with fixed
positive radii. Radii may differ between links. The
chart center, radii, and all conditioning pins are fixed
when calculating the covariance. The smooth conditional
density is proportional to \(e^{-V(X)}\) with
\[
  H=\nabla^2 V\succeq\lambda I,\qquad
  \sup_a\sum_b |H_{ab}|e^{\chi d(a,b)}\le M .                   \tag{1}
\]
Here \(a,b\) are the scalar link/color coordinates and
\(d(a,b)\) is the periodic max-distance of their
positive-link bases. Each of (1) is uniform over the
closed product domain, and survives further fixing a
subset of its coordinates by links. Use
\[
   \mu=\min\{\chi/2,\chi\lambda/(4M)\},\qquad
     \lambda=\beta/[48e^8(\log b)^5],\quad
     M=C\beta(\log b)^{16}.                                    \tag{2}
\]
In CM7 the lower bound on \(\chi\) then gives
\(\mu\ge c/(\log b)^{23}\). A smaller certified
\(\lambda\), larger \(M\), or smaller \(\chi\) is
also admissible.

For any square-integrable functions \(f,g\) of the
coordinate sets \(A,B\), respectively, the following
bound is uniform in fitting torus, domain size,
the good pinned exterior, and further pinned links:
\[
 |\operatorname{Cov}(f,g)|
 \le \min\{1,2e^{-\mu d(A,B)}\}
               \sqrt{\operatorname{Var}f\operatorname{Var}g}.
                                                               \tag{3}
\]
This gives conditional maximal correlation on the
admitted product conditional law for arbitrary Borel
functions, including indicators.

A second consequence controls mean sensitivity to
varying exterior pins and coarse observations within a
common good chart. It requires one more assumption on
the path of specifications: the same product domain
must remain valid with (1) and all buffer gates along
the path. Thus (3) works pointwise on arbitrarily chosen
fixed good charts, while the interpolation comparisons
below cannot move the integration domain without
accounting for the resulting boundary derivative.

## 1. Gradient covariance operator with convex boundaries

Set \(L=-\Delta+\nabla V\cdot\nabla\), with scalar
Neumann conditions on every product-ball face. Its
closed quadratic form is the usual weighted Dirichlet
form. The connected compact product domain and
positive smooth density give a spectral gap for the
centered inverse. A quantitative gap of at least
\(\lambda\) follows from the Bochner identity below.

For a vector field \(w\), impose zero normal component
on each boundary face. Let \(\mathcal A\) be its
positive self-adjoint form operator
\[
 \mathfrak a(w,w)
   =\mathbb E\left(\sum_a|\partial_a w|^2+w^T H w\right)
      +\sum_{\text{faces}}\int_{\text{face}}
          \mathrm{II}(w_\tau,w_\tau)\,Z^{-1}e^{-V}\,dS,        \tag{4}
\]
where \(\mathrm{II}\) is the outward second fundamental
form. On a ball face for link \(i\), it is \(1/u_i\)
times the tangential squared norm in that link slot;
all other slots have curvature zero. The normal
constraint is closed in the Sobolev trace sense.
Intersections of product faces contribute no surface
term. The form is at least \(\lambda I\).

Here are the needed identities with this boundary.
For a smooth scalar \(\phi\) satisfying the Neumann
condition,
\[
 \mathbb E (L\phi)^2
   =\mathbb E\|\nabla^2\phi\|^2
       +\mathbb E[(\nabla\phi)^T H\nabla\phi]
       +\sum_{\text{faces}}\int \mathrm{II}
          (\nabla_\tau\phi,\nabla_\tau\phi)\,Z^{-1}e^{-V}dS .
\]
One can integrate by parts in the individual ball
factors and use their Neumann traces; differentiating
the condition \(\partial_n\phi=0\) tangentially gives
the displayed positive curvature correction. The same
integration with a tangential vector test field gives
\(\mathfrak a(\nabla\phi,w)=\langle\nabla L\phi,w\rangle\)
when \(L\phi\) is Sobolev. The differential expression
in the interior is the ordinary commuting gradient
identity \(\nabla L=(L\otimes I+H)\nabla\).
These identities extend to the inverse of \(L\) on
centered Sobolev functions. For clarity, one way to
justify the product corners is to expand in the
tensor Neumann eigenbasis of the unweighted Laplacian
on the balls. Its graph norm controls all second
derivatives by the single-ball convex Bochner
estimate and the product eigenvalues. The bounded
smooth first-order term of \(L\) is relatively
bounded with arbitrarily small graph relative
bound by interpolation. Since \(e^{-V}\) is smooth
and strictly positive on the finite closed domain,
the unweighted and weighted norms are equivalent
for this domain argument. Thus the scalar Neumann
operator has the same graph domain, and smooth
tensor Neumann cores approximate the scalar form
identities. The static density equivalence here is
only a regularity justification for each finite
domain, with no uniform constant needed. The uniform
constants come instead from (1) and (4). On the
vector side integrate over the individual faces with
the tangential test condition, then close the
positive Sobolev form. This gives the stated weak
commuting-gradient identity on the inverse domain.

For centered Sobolev \(f,g\) solve \(L\phi=g\).
The scalar Dirichlet integral and the vector
commuting identity imply
\[
             \operatorname{Cov}(f,g)
                  =\langle\nabla f,\mathcal A^{-1}
                                          \nabla g\rangle .
                                                               \tag{5}
\]
In particular the energy norm
\(\|\mathcal A^{-1/2}\nabla f\|^2=\operatorname{Var}f\).
Equation (4) also gives
\(\operatorname{Var}f\le\lambda^{-1}\mathbb E|\nabla f|^2\).
The proof uses neither a dimension-dependent density
ratio nor the global chart probability.

## 2. Weighting the vector operator

Fix a set of link bases \(A\), a distance \(D\ge0\),
and use a plateau weight
\[
 W_a=\exp[\mu\min\{D,d(a,A)\}].
\]
It is a scalar on every link slot, independent of
configuration. Thus \(W\) and \(W^{-1}\) preserve the
tangential face condition and the vector form domain.
The diffusion and boundary parts of \(W\mathcal A W^{-1}\)
are unchanged exactly: in the conjugated bilinear
form the configuration derivatives commute with these
constant slot multipliers, and each boundary curvature
tensor commutes too. Its difference from \(\mathcal A\)
is the bounded multiplication matrix
\(\mathcal E=WHW^{-1}-H\).
Since
\[
 |\mathcal E_{ab}|
 \le |H_{ab}|\,\mu d(a,b)e^{\mu d(a,b)},
\]
the absolute row and column sums are both bounded by
\(M\mu \sup_{s\ge0}s e^{-(\chi-\mu)s}\le2M\mu/\chi\).
Here the column estimate uses symmetry of \(H\) and
the same absolute-distance majorant, so it applies
despite conjugation being nonsymmetric. The Schur
operator bound and (2) give
\(\|\mathcal A^{-1/2}\mathcal E\mathcal A^{-1/2}\|
\le1/2\).
The form inverse therefore satisfies
\[
 \|\mathcal A^{1/2}W\mathcal A^{-1}W^{-1}
                    \mathcal A^{1/2}\|\le2.                    \tag{6}
\]
This follows from the Neumann series for the bounded
operator \(I+\mathcal A^{-1/2}\mathcal E\mathcal A^{-1/2}\);
it is not an assumption that the conjugated operator
remains self-adjoint.

Now set \(D=d(A,B)\). The gradients of \(f_A,g_B\)
have support in \(A,B\) and \(W=1,e^{\mu D}\) on
their respective supports. Equations (5)--(6) bound
their covariance by
\(2e^{-\mu D}\|\mathcal A^{-1/2}\nabla f\|
                  \|\mathcal A^{-1/2}\nabla g\|\).
This proves (3) for the Sobolev marks. General
\(L^2\) marks with the respective coordinate
dependence follow by approximation of each mark
by smooth functions on its own coordinate domain.
The projected densities on those domains are
positive and finite; ordinary \(L^2\) density is
sufficient. Centering and Cauchy--Schwarz give the
trivial bound 1. Conditional expectations onto
either coordinate sigma-field therefore have
centered operator norm at most the stated
coefficient when restricted to the other sigma-field.

A related version for a general differentiable \(g\)
uses the non-plateau weight \(W_a=e^{\mu d(a,A)}\),
finite on each torus. Equations (5)--(6) yield
\[
 |\operatorname{Cov}(f_A,g)|
   \le {2\sqrt{\operatorname{Var}f_A}\over\sqrt\lambda}
       \left(\mathbb E\sum_a
               e^{-2\mu d(a,A)}|\partial_a g|^2\right)^{1/2}.
                                                               \tag{7}
\]
No differentiability of the bounded \(f_A\) is
needed after the same limiting argument.

## 3. Fixed-chart influence of remote fine pins

Consider varying one fixed scalar exterior coordinate
\(B_e\), whose base is \(e\), within a common good
product chart. The negative-log energy includes its
interactions with the free coordinates; terms depending
only on pins have no effect. Assume the CM7 weighted
Hessian rows for this enlarged set, including the
exterior slot, so that
\(\sum_a e^{\chi d(a,e)}
                     |\partial_a\partial_e V|\le M\).
CM7's local derivative majorants supply this
if the enlarged read sets remain good.

For an indicator \(f_A\) of a Borel interior event,
differentiate its expectation at fixed integration
domain:
\[
      \partial_e\mathbb E f_A
                    =-\operatorname{Cov}(f_A,\partial_e V).
\]
Use (7), \(\sqrt{\operatorname{Var}f_A}\le1/2\), and
the triangle inequality
\(d(a,A)\ge d(e,A)-d(a,e)\). The weighted \(\ell^2\)
norm in (7) is at most its pointwise weighted \(\ell^1\)
bound. Thus
\[
         |\partial_e\mathbb E f_A|
                    \le M\lambda^{-1/2} e^{-\mu d(e,A)}.        \tag{8}
\]
This estimate is uniform in the indicator, so it
integrates to total variation (supremum over events).
For a simultaneous change of pins on a distant set
\(F\), integrate along the straight log-coordinate
path in the same good product domain. If
\(\max_e|B_e-B'_e|\le2u\), summing the three scalar
components of each changed link gives
\[
  {\rm TV}(\pi_A^B,\pi_A^{B'})
    \le {6uM\over\sqrt\lambda}\sum_{e\in F}
                                        e^{-\mu d(e,A)} .      \tag{9}
\]
Restricting all pins to the same good relative chart
ensures the interpolation stay in the good domain.
Even if this sum is taken over all exterior links
at distance at least \(D\), it is at most
\(C|A|(1+\mu^{-4})e^{-\mu D/2}\) for \(0<\mu\le1\).
Indeed sum over bases of \(A\), four link types,
and periodic shells with count bounded by their
cover \(\mathbb Z^4\) shell count. Split off half of
the exponent before summing. Thus (9) is superpolynomial
in the native mesh if the collar distance \(D\) is a
fixed physical length and \(|A|\) is at most a
physical-volume count. The same conclusion holds
for shorter collars with \(\mu D\) dominating the
logarithm of that prefactor.

This compares arbitrary good pins, including further
subset conditioning. It gives no comparison between
disconnected good charts or between a good and an
exceptional field for which a gate turns on.

## 4. Fixed-chart coarse observation scores

Keep a common chart and the fine-pinned exterior fixed.
Vary an observed coarse link \(c_e\) only by parameters
for which all CM7 bounds hold with this same coordinate
domain. The chart may be centered at a reference
coarse field \(c^0\). In CM7 (7) a changed observed
value contributes just the additional mismatch
\(\max|c_e-c_e^0|\); this preserves the proof if
it is \(b^{-1/2}P^{1/2}(\log b)^{O(1)}\).
The Min/Best selector is a function of the fine field
and its fixed source kernel, so it is unchanged by
varying the observation itself. The density of the
fully observed posterior has the exact score, for a
unit coarse left generator \(Y\),
\[
                S_e=\rho\langle Yc_e,Q_e(U)\rangle .
\]
The scalar gradient is supported in the
radius-\(h_1\) fine read box \(B_e\).
By CM3 (12), \(\sum_a|\partial_a S_e|\le
\sqrt3\,\rho S_1\); to see the \(\ell^1\) claim,
test with the coordinate signs whose Euclidean
norm in each three-component link slot is at most
\(\sqrt3\). Therefore its variance is at most
\(3\rho^2S_1^2/\lambda\), and (3) gives
\[
 |\operatorname{Cov}(S_e,S_f)|
 \le {6\rho^2 S_1^2\over\lambda}
              e^{-\mu d(B_e,B_f)}.                             \tag{10}
\]
This is the finite-volume mixed log partition
derivative for distinct observed bonds; the direct
mixed derivative of their additive likelihood
energies is zero. In coarse base distance,
\(d(B_e,B_f)\ge (L d_c(e,f)-2h_1-O(1))_+\).
For perturbations along two geodesic coarse link
segments that stay in the admitted observation
neighborhood, integrating the mixed derivative
gives the corresponding two-link interaction
oscillation, bounded by the right side of (10)
times the two angular path lengths. For disjoint
coarse cube changes, sum the ordered pair bounds
over their links. Thus any polynomial link-count
prefactor is harmless at physically separated cubes.

For one score and a general bounded interior
indicator, (7) gives instead
\[
 |\partial_Y\mathbb E f_A|
       \le \sqrt3\,\rho S_1\lambda^{-1/2}
                                   e^{-\mu d(A,B_e)}.          \tag{11}
\]
It follows by differentiation and integration that
changes of a set of remote observed coarse links
within the common admissible observation chart have
uniformly small total effect on any event of the
interior coordinates. The same weighted-shell count
as for (9) applies with the coarse base lattice
and the read radius \(h_1\) removed from the separation.

Equations (9)--(11) are conditional good-domain
statements. A domain recentered on each observed
field has a moving boundary, so differentiating
its truncated partition would produce additional
terms. Nor does this argument compare coarse
conditionals obtained by integrating over different
sets of unknown interior observed bonds. An actual
comparison to the ordinary native marginal must
use an independently justified common chart,
event reveal, or another method of controlling
the removed mass and the change of conditionals.
For example, a one-dimensional Gaussian with potential
rho (X-y)^2/2 restricted to |X|<u, at y=u,
has half its full-law mass removed as rho u^2 grows.
Its fixed-chart score is of order sqrt(rho) in magnitude,
while the corresponding full or recentered symmetric
score is zero. Strict convexity alone cannot control this
change of domain. The coarse-collar reveal uses one common
observed c and one common product domain throughout a
successful good-window comparison.

## Review targets

Check the product-ball vector Neumann form and
commutation (4)--(5), especially tangential traces
and integration over the individual faces; the
uniform conjugation norm (6) and variance
normalization in (3); the Hessian row use for
enlarged pin regions in (8); and the fixed
integration-domain hypothesis in the mixed score
derivative. No new measurement, numerical solver,
or Lean run. This packet does not assert the missing
physical averaged Wilson estimate or any continuum
mass gap.
