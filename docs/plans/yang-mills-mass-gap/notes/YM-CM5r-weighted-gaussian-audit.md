# YM-CM5r. Weighted Gaussian posterior audit and hereditary extension

## Verdict

**REVIEW accept with a signed-orientation proof clarification**
for CM5 at b3397cbbf, conditional on the stated CM4 positive flat
Hessian bound. Its weighted row constant remains valid by using
the actual slot-length budgets after signed reanchoring; alternatively
one can pay a harmless extra factor \(e^\chi\) on the path part.
The Gaussian conclusions can be extended to arbitrary common fine
pins and entire far support sets with no support-size prefactor,
as below. These are same-family paper results. The new extension
requires independent-family review.

The statements concern the real linear Gaussian conditional
family. Its prior quadratic form may be nonpositive before
the observation term is added. Nothing here constructs an
ordinary coarse marginal if that prior is not a probability.
No compact nonlinear posterior, frame-failure event or
continuum inequality follows from this audit.

Source references are at November pin
c1bb5a5566b2bad9d593980d470439f815895317 under lean/YM.
No measurements or Lean replay.

## 1. Weighted rows, including signed reanchoring

The path budgets of RG/PathActions.lean 24–43, 71–80 and
158–165 give the fixed row and loop coefficients with their
actual exponential slot-length weight. A slot's length is
its walk length plus four, not just the displacement.
At the identity the transported curvature derivative is just
the oriented curl derivative, since the linear contribution from
the adjoint transport multiplying curvature at identity vanishes.
The positive-face curl has four scalar link coefficients for
each color, and a link appears in six such faces, with base
distances at most one. Thus the weighted norms of this incidence
and its adjoint are at most \(4e^\chi\) and \(6e^\chi\).
The quadratic row map has row bound \(C\); its adjoint
has bound \(6C\) because for any fixed input curl and output
orientation each translated slot has a unique possible row
anchor. Two ordered curl-slot products in a loop atom give
bound \(2\Lambda\) using the full absolute color coefficient
sum and the length of the two slots. These yield the direct,
row-square and loop bounds of CM5 Section 2.

A detail in averaging signed orientations needs care with
the stated **positive link base** metric.
Lattice/Path.lean 145–146 defines the pull via reading the
rotated positive step at the transformed base. A reversed
step reads the inverse positive link at its preceding site.
Consequently a negative-axis orientation can reanchor a
positive link by a unit displacement. For instance the
base distance of a link in the reflected direction to an
orthogonal link with its original base at the same site
can change from zero to one. Signed reorientation of the
positive-face base analogously shifts by at most one in
each coordinate that participates in that face. The
relative shifts of two reanchored face bases have max-norm
at most one, because each such shift has components in
\(\{0,-1\}\) in the transformed axes.

The bound in CM5 (4) can nevertheless be kept unchanged.
Reindex the transformed face rows by their positive-face
base and orientation. The signed curl is still the usual
positive-face incidence with possible overall signs
on rows, preserving the incidence bound. A transformed
slot displacement between its row's base and its input
face's base is at most its walk length plus one, which
is within the original slot-length budget including four.
The relative displacement between two transformed input
slots in a loop is at most the sum of their walk lengths
plus one, within the atom-length budget. Thus the same
row counts and \(C,6C,2\Lambda\) weighted estimates apply
directly in each orientation. Averaging the whole action
as in RG/PathActions.lean 222–229 keeps the bound.
An alternative safe argument would retain the unsymmetrized
bound and multiply the entire path contribution by \(e^\chi\)
to account for link-base reanchoring; that changes only a
uniform factor and no exponent.

For the regular terms the source Lattice/Support.lean 49–74
gives a cover by balls with connected union, not necessarily
connected support itself. A chain of cover centers has
successive distance at most \(2B+1\), and at most \(s-1\)
steps for \(s\) centers; allowing the two end balls
gives support diameter at most \((2B+1)s\).
Its number of sites is at most \(s(2B+1)^4\).
The anchor is in the support by
RG/Activities.lean 37–40. Regularity and locality
under the same file's 70–75 and RG/Masks.lean 153–167
give the derivative bounds for the masked terms at flat
field. At the flat field conjugation invariance forces first
derivatives of a gauge-invariant scalar to vanish. Thus the
ordered left second derivatives agree with the exponential
coordinate mixed Hessian (any commutator correction multiplies
a zero first derivative). The two coordinate test directions
scaled by \(t_0\) obey the global direction bound, giving
each Hessian entry at most \(b_i/t_0^2\) for a term
whose nonzero entries must be internal to its support.
The anchor cap in RG/Activities.lean 98–101 and
RG/Masks.lean 145 is on precisely \(b_i e^{\kappa s}\).
The absorption of \(s e^{-\kappa s/2}\) by \(2/(e\kappa)\)
and the remaining exponent in the anchor distance in
CM5 (3) are correct. The resulting \(M_R\) is a convergent
absolute row sum independent of the torus side.

The flat predictor rows obey the stated fixed support
and coefficient budgets from CM4 and RG/Block.lean 31–37.
A fixed fine base can lie in at most \((2J+13)^4\) coarse
base boxes of radius \(h_1=L(J+6)\), with four output
orientations. Thus the adjoint bound used in (4) is safe.
The remainder estimates for loop and regular Hessians use
absolute upper bounds, even if individual contributions are
indefinite.

## 2. Resolvent, Hermite covariance and scaling checks

Conjugation by \(D_{ii}=e^{\mu d(i,j_0)}\) has the exact
entry difference in CM5 Section 3. With
\(\mu\le\chi/2\), the scalar estimate
\[
 |e^{\mu(d(i,j_0)-d(j,j_0))}-1|
    \le \frac{2\mu}{e\chi}e^{\chi d(i,j)}
\]
follows by maximizing \(r e^{-(\chi-\mu)r}\).
Since \(H\) is real symmetric the weighted column bound is
the same as the row bound. With the chosen \(\mu\)
the conjugation perturbation is strictly less than
\(\lambda/2\), and the Neumann inverse bound is
\(2/\lambda\). This proves the stated inverse entry
decay including all non-tree coordinates.

For the maximal correlation inequality, whitening and taking
the singular value decomposition of the cross block produces
independent matched scalar Gaussian pairs with correlations
the singular values. Orthogonal Hermite polynomials have
cross moments zero between different degrees, and the
same positive degree gives the corresponding correlation
power by the Gaussian generating functions.
Cauchy–Schwarz on the centered product coefficients,
extended by their \(L^2\) closure, yields the maximal
correlation norm as an upper bound for all bounded-function
covariances, not just linear functions.
The lower and upper precision bounds give the two
whitening norm factors and the covariance entry bound gives
the Frobenius cross estimate stated in CM5 (6).

For the linear score, each row has absolute magnitude at
most \(S_P\), with the unit color-vector factor at most
\(\sqrt3\), so the score-score entry sum contributes
\(6\rho^2 S_P^2/\lambda\). The support distance loses at
most \(2h_1\); the definition of \(\chi\) and \(\mu\)
gives \(2\mu h_1\le 1/2\), validating (8).
Under CM4's expressly conditional subpower stage assumptions
and those added in CM5, \(\chi\) is bounded below by
\(\widehat\beta^{-o(1)}\), \(\lambda\) by
\(\widehat\beta^{1-o(1)}\), and \(M_\chi\) above by
\(\widehat\beta^{1+o(1)}\). Thus
\(\mu L\ge\widehat\beta^{-o(1)}\) and the score prefactor
is at most \(\widehat\beta^{1+o(1)}\).
The preceding source's scale-succ and Gentle conditions
at Lattice/Scale.lean 117–123 do imply the limit of scale
ratios used in CM5. These asymptotics remain conditional
on all the listed stage-size relations and on the positive
actual flat Hessian (CM4).

## 3. Size-free exponential covariance after arbitrary common pins

There is a simple strengthening of CM5 (7) appropriate to
posterior comparison with far exterior events.
For \(s>0\) define the finite lattice sum
\[
                   W_s=\sum_{x\in\mathbb Z^4}e^{-s\|x\|_\infty}.
\]
Periodic shortest-coordinate representatives inject the
sites into this lattice for the purpose of bounding such a sum.
There are at most 12 scalar non-tree link/color
coordinates per site. For any disjoint coordinate sets
\(A,B\) at distance \(d=d(A,B)\), each absolute row sum
of the cross covariance is therefore at most
\[
          (24/\lambda)\,W_{\mu/2}\,e^{-\mu d/2}.
\]
This is because each entry has \(e^{-\mu d(i,j)}\) decay,
split into a factor \(e^{-\mu d/2}\) and a summable
factor \(e^{-\mu d(i,j)/2}\). The same bound holds for
columns. Hence the cross matrix operator norm is no greater
than that number. Each of its whitening factors has
norm at most \(\sqrt{M_\chi}\). By the same Hermite
argument,
\[
 |\operatorname{Cov}_{\Gamma_W}(F(A),G(B))|
 \le \min\!\left(1,\frac{24M_\chi}{\lambda}
                          W_{\mu/2}e^{-\mu d/2}\right)
          \sqrt{\operatorname{Var}F(A)\operatorname{Var}G(B)} .
                                                                    \tag{1}
\]
Unlike the Frobenius bound this applies with \(A\) an entire
far exterior without a support cardinality factor.

If arbitrary fine coordinates are pinned, the remaining
Gaussian precision is the principal submatrix of \(H\), not
the corresponding covariance submatrix of the original law.
It satisfies the same lower bound and the same weighted
row bound, because a principal restriction cannot increase the
row bounds and preserves the uniform spectral lower bound.
Repeating the inverse and cross-block estimates on this
restricted precision proves (1) for every such pinned law.
It is uniform in the pinned values, which affect only the mean.
This is a hereditary estimate in the genuine linear
conditional Gaussian law, including pins far away and
arbitrary finite coordinate subsets.

In particular the local score of a single linear output
coordinate variation in unit color \(X\), considered after
arbitrary fine pins, has standard deviation at most
\(\sqrt3\rho S_P/\sqrt\lambda\) by its remaining linear
coefficient and the covariance upper bound \(1/\lambda\).
With a fine exterior event \(E\) at distance \(d\) from
that score's unpinned support, \(\operatorname{Var}(1_E)\le1/4\)
and (1) give
\[
  |\operatorname{Cov}_{\Gamma_W^\zeta}(1_E,S_e^{\rm lin}(X))|
  \le \frac{\sqrt3\rho S_P}{2\sqrt\lambda}
         \min\!\left(1,\frac{24M_\chi}{\lambda}
                           W_{\mu/2}e^{-\mu d/2}\right).          \tag{2}
\]
This is the score-to-event, hereditary-pinned test of CMV3,
in the linear Gaussian analogue. No supremum norm of the
unbounded linear score is used. Its constant term from
the observation and pinned coordinates has no effect on
its covariance.

## 4. Conditional TV of complete far Gaussian exteriors

Fix a common fine pin set and its values. Let \(H_F\) be
the precision restricted to the other, free coordinate set
\(F\), and \(P_F\) the columns of the predictor restricted
to that set. Observe two real vectors \(W,W'\) differing
on some finite set of coarse links. The conditional Gaussian
covariances of the free coordinates are identical,
\(H_F^{-1}\); the difference of their means is
\[
           \Delta m_F= \rho H_F^{-1}P_F^*(W-W').
\]
The same formula holds for arbitrary common fine pin values
because their contributions to the linear terms cancel.

Let \(T\) be the union of the free fine supports of the
changed coarse scalar coordinates. Let \(A\) denote any
subset of free fine coordinates at distance at least \(d\)
from \(T\), possibly the entire far exterior.
The cross-block row/column estimate above gives
\[
 \|\Delta m_A\|\le (24\rho/\lambda)W_{\mu/2}
                e^{-\mu d/2}\,\|P_F^*\|_{2\to2}\|W-W'\|.
\]
The predictor's unweighted row and column bounds in
CM5 Section 2 imply
\(\|P_F^*\|_{2\to2}\le2(2J+13)^2 S_P\).
The marginal laws on \(A\) have the same covariance, bounded
below by \(M_\chi^{-1}I\). For two Gaussian laws of identical
positive covariance \(C_A\) and mean difference \(\Delta m_A\),
direct integration of their log density ratio gives relative
entropy \(\frac12\Delta m_A^TC_A^{-1}\Delta m_A\).
Pinsker then gives the event-total-variation bound
\[
 \left\|\Gamma_W^\zeta|_A-\Gamma_{W'}^\zeta|_A\right\|_{\rm TV}
   \le \min\!\left(1,
     \frac{24\rho(2J+13)^2S_P\sqrt{M_\chi}}{\lambda}\,
                 W_{\mu/2}e^{-\mu d/2}\,\|W-W'\|\right).        \tag{3}
\]
The prefactor is uniform in the number of free exterior
coordinates and in the common fine pins.
For distance measured from the changed output-link embedded
bases, subtract the fixed predictor support radius \(h_1\).
If the output changes lie in a bounded-coordinate cube,
their Euclidean norm cost is at most its scalar dimension's
square root times a uniform coordinate change.
The conditional Gaussian family itself allows unbounded
observations, so no uniform difference norm over arbitrary
pairs is asserted.

The distributions may be maximally coupled to agree exactly
on this far exterior with disagreement probability bounded
by (3). The common-noise translation coupling of Gaussians
with different means would generally not have this equality
property. Moreover (3) holds with arbitrary common fine
pins; it can be used for sequential outer-first coupling
of disjoint far-shell pieces as in CMV3.
Both extensions (2) and (3) remain entirely at the flat
quadratic conditional level. The nonlinear compact field,
fallback branches, forced exact-cover gas and required
physical probability law are separate issues.
