# YM-PAIR1e. Independent audit of short-window exposure and parity block updates

Reviewed 93378e89e4127077fe88f0a28b9e88bcb30e16c3,
YM-PAIR1e-local-exposure.md, Sections 1–3.
Verdict **ACCEPT**. Independent same-family paper review.
The benchmark free-triple estimate, relative window exposure,
and parity block gap for the full conditional column law
are valid. The temporal slab boundary conventions required
for the exact conditional update are made explicit below.
Absolute CL score exposure remains unresolved.
No measurement or hardware use.

## 1. Earlier two-spin input and one-sided reweighting

R133 at d7ffb3e73 derives the normalized two-spin maximal
correlation bound \(\rho\le\min(1,\beta/4)\) for arbitrary
linear external fields via the chordal inequality of R136 (2).
It is also Lemma 23 of Leake and Li, arXiv:2611.05228v1.
The R133 proof contracts the chord Lipschitz constants of the
two conditional maps and applies both to a nonconstant
Lipschitz eigenfunction of their composition. A nonzero
centered norm has such an eigenfunction by compactness and
smoothing of the positive continuous conditional kernels.
A fixed edge orthogonal rotation is absorbed into one
variable with unchanged normalized Haar. Hence
\(q\le\beta^2/(16-\beta^2)\le9/16\) for \(\beta\le12/5\).

For the one-sided reweight \(d\mu'=w(Y)d\mu/E_\mu w\),
the conditional law \(X\mid Y\) is unchanged. Write
\(F(Y)=E_\mu[f(X)\mid Y]\) for the common conditional
predictor. Then
\[
  \operatorname{Var}_{\mu'} F
     \le \frac{\sup w}{E_\mu w}\operatorname{Var}_\mu F,\qquad
  E_{\mu'}\operatorname{Var}_{\mu'}(f\mid Y)
     \ge\frac{\inf w}{E_\mu w}
           E_\mu\operatorname{Var}_\mu(f\mid Y).
\]
The upper estimate uses the variance infimum over constant
centers; the lower uses the unchanged row variance. Taking
the ratio and supremum over nonconstant \(f\) proves
\(q_{\mu'}\le(\sup w/\inf w)q_\mu\). No extra normalization
factor appears. These are actual joint odds, because total
variance identifies the explained-to-residual ratio with
\(\rho^2/(1-\rho^2)\) after the supremum.

On the genuine free triple, integrating \(z\) leaves the
factor \(Z(|b_z+\beta y|)\) on the middle spin \(y\).
The verified PAIR1b chord defect (review 54a33838e)
subtracts the affine chord in this marginal factor, leaving
a residual with oscillation at most \(21/50\). The pair
base law with modified middle linear field still satisfies
the R133 bound. The weight range ratio is at most
\(e^{21/50}<61/40\), as proved in the earlier review.
Therefore the odds of \(x,y\) are below
\((9/16)(61/40)=549/640\), and the same holds for \(y,z\)
by reversing the path. Each squared adjacent prediction
norm is then below \(549/1189\).
Since the endpoints are independent given the middle,
the actual centered endpoint prediction factors through
the middle with norm at most the product of the adjacent
norms. The unsquared endpoint norm is strictly below
\(549/1189\). In particular
\[
  549/1189<0.462,\qquad
  1-(549/1189)^2=1112320/1413721>39/50 .
\]
This is an estimate for a free triple with linear endpoint
fields in the benchmark interval. The underlying isolated
pair bound is prior, as attributed by the source; the
triple deduction uses its one-sided nonlinear reweighting.
The source does not apply this refinement to arbitrary
integrated endpoint messages or to mixed temporal
rotation kernels.

## 2. Short-window exposure under the common conditional law

By PAIR1d (review 90164ab23), after temporal integration
the active spatial rows under a fixed exterior \(B\) form
a product over columns of open Markov paths. Its interior
site fields are linear, boundary site factors can be
arbitrary positive functions, and different queried rows
in a column at distance \(n\) have actual maximal
correlation bounded by the PAIR1d estimate and hence
by \(R_n\) of PAIR1e (the omitted free-temporal factor
is at most one). The same is true in a subpath after
fixing either neighboring cut row because this changes
only its endpoint weights, separately for each column.
For a bank of selected links at one time, the centered
input Hilbert space decomposes over nonempty subsets of
centered columns. Each component is mapped to the
corresponding output component by a product of column
predictions, with squared norm multiplier at most
\(R_n^{2|S|}\le R_n^2\). Thus the row comparison holds
for arbitrary square-integrable row scores with no
volume multiplier. The monotonicity of \(R_n\) follows
from \(0\le c_\beta=(Z(2\beta)-1)/(Z(2\beta)+1)
\le\tanh^2\beta\le\tanh\beta\le1\).

For cut times \(a=i-l,\ b=i+r\) in the open interval
\(T\), condition first on \(S_b\). A function \(F\)
of \(B,S_i\) satisfies
\[
 E_B\operatorname{Var}(F\mid S_b,B)
      \ge (1-R_r^2)\operatorname{Var}_B F
\]
by the actual row prediction bound. For each value of
that cut row, the left path retains the same interior
kernels with per-column endpoint weights modified by the
cut; all intermediate variables are in the original
interior. Thus further conditioning on \(S_a\) leaves
at least \(1-R_l^2\) of the remaining variance in
expectation under that conditional law. This produces
the product lower bound in (3). Total variance gives
the upper bound.

The equivalence of the two-cut conditional variance to
that with the larger exterior \(B'\) can be checked on
the full pre-integration Wilson weights. Given \(B\)
and both cut rows, the spatial free variables strictly
between the cuts, together with the originally free
temporal variables of slabs between the cuts, form a
separate factor from all variables outside. A spatial
face belongs to one row, a temporal face uses only the
two spatial boundary rows and the temporal variables
in its own slab. Since the cut rows are pinned, the
exterior spatial links and any revealed originally free
temporal variables outside these slabs give no further
information about the interior.

In particular the temporal slabs between \(a,a+1\)
and \(b-1,b\) must be kept with their originally free
variables. Pinning those would instead change the
interior conditional law. The slabs on the other side
of the cut rows can be included among the new
exterior pins, since they are in separate factors.
If there is no valid cut on one side, the omitted
factor is one and the original free end is retained,
including the temporal boundary slab incident to
that free end. This gives a one-sided window by
the same argument with only the available cut.
Slabs without active spatial squares form independent
temporal factors under \(B\).

When both cuts are at distance eight the strictly
interior window has fifteen spatial rows and sixteen
intervening temporal slabs. In the benchmark interval
\(R_8=c_\beta^4\le(4/5)^4=256/625\). The fraction in
(3) is at least
\[
   [1-(4/5)^8]^2>(1-0.168)^2=0.692224>69/100.
\]
This is a relative variance comparison, also when the
full-arc conditional variance vanishes. For a running
coupling and a prescribed row norm upper bound
\(\eta\in(0,1)\), the all-coupling PAIR1b stride
estimate gives the corresponding product lower fraction
\((1-\eta^2)^2\) whenever the cuts fit, with only one
factor at a clipped end.

For the CL mixture, the old and probe readings are
functions of \(B\), hence of the enlarged exterior.
The actual conditional specification at \(B\) is the
same for both mixture components by disintegration.
The original score is a function of its input row
and the spatial links pinned by \(B\). It is the
same function before and after adding the cut pins.
Integrating the fixed-exterior window bound over the
actual distribution of \(B\) and the original CL
brackets gives precisely (4); integration over the
new cut pins is the conditional expectation appearing
there. The argument neither replaces the score by a
local predictor nor supplies an absolute exposure
bound relative to \(E_i\).

## 3. Parity update on the decimated rows and its full lift

Retain every \(n\)-th row starting from the first
available row, with at least two retained rows. The
marginal law on that grid is a Markov path, by
integrating the nonretained rows separately between
retained times and in the two outer tails. It has
strictly positive continuous density relative to
product Haar on the retained row space. Equivalence
to the product measure makes the common kernel of
the single-row resampling negative generators the
constants; a zero-energy function is measurable
after forgetting any one coordinate, so is constant.
This also holds after further pinnings.

Fixing all retained rows except a given pair makes
nonadjacent pairs conditionally independent, since
there is a fixed retained row separating them.
For an adjacent retained pair the conditional law
is the actual pair marginal of the original column
subinterval between its nearest surrounding fixed
retained rows, with arbitrary per-column endpoint
weights. Its distance is \(n\) and its row norm at
most \(R_n\). This verifies the local condition of
Leake and Li Theorem 3 using Lemma 13's equivalence
between two-site maximal correlation and the
two-site random-scan gap.

For \(h\) retained rows set \(M=R_n\operatorname{Adj}(P_h)\).
This symmetric nonnegative matrix has zero diagonal
and \(\lambda_{\max}(M)\le2R_n<1\) by the uniform
row-sum bound. Theorem 3 is applicable to the original
retained-row probability measure, with the two blocks
being the even and odd indices of that retained grid.
Their union is the entire grid; the precision
comparison is \(I-M\) without a further Schur
complement. Each principal diagonal block in this
partition is an identity since path adjacency is
bipartite. Thus the normalized off-block comparison
is \(M\) up to the partition ordering. The theorem
gives the two-block averaged heat-bath gap at least
\((1-\lambda_{\max}(M))/2\ge(1-2R_n)/2\), or
equivalently the actual maximal correlation of the
two retained groups is at most \(2R_n\).
At stride eight the lower gap is
\[
       (1-2\cdot256/625)/2=113/1250.
\]
The matrix is constructed after decimation using
actual normalized conditional row correlations from
the open-column law. This is a legitimate smaller
spin system; it does not assume a matrix criterion
on the original full Wilson system.

For the complete conditional law on all originally
free spatial and temporal variables, keep one of the
two retained groups and draw the complement from its
actual conditional distribution. The two conditional
expectation projections act on the full centered
joint Hilbert space but their ranges are functions of
the two retained groups, with angle controlled by
their actual joint marginal. For tests \(f,g\) from the
two ranges,
\(\|f+g\|^2\le(1+2R_n)(\|f\|^2+\|g\|^2)\).
Hence the addition map times its adjoint, the sum
of these projections, has norm at most \(1+2R_n\)
on the full centered joint space. Their average is
the lifted two-block kernel, giving the same gap for
functions including all original temporal variables.
The update keeps only the chosen parity of the
decimated grid, both spatial and temporal variables
outside that kept group being resampled conditionally.

Two consecutive kept rows have distance \(2n\),
so the intervening free spatial interval has
\(2n-1\) rows and the \(2n\) temporal slabs between
the kept rows. The left end has at most \(n\) free
rows since grid point zero is the first row, and
the first kept point is either zero or one.
The tail after the last grid point has at most
\(n-1\) free rows. If the last grid point is not kept,
the right end has at most \(n+(n-1)=2n-1\) free
rows. These bounds are valid also for \(n=1\)
and for a group with one kept row.

The pre-integration factorization assigns every
originally free temporal variable to its slab, and
each slab between kept rows belongs to precisely
one conditional interval. All slab variables
incident to a kept row and an adjacent free spatial
row belong to that side's interval. End intervals
also include their original temporal boundary
slabs with the fixed spatial exterior. If the kept
row coincides with the first or last free spatial
row, there can be an end factor with zero free
spatial rows and a still-free temporal boundary
slab. It must still be drawn under the lifted
update. Any originally free temporal slabs wholly
outside the spatial interval \(T\) have only fixed
spatial neighbors and can be drawn as separate
independent factors. This handles the single-column
case where every temporal link is free, as well as
the restricted tail-color cases. Exact conditional
independence across the intervals follows because
no plaquette uses time variables from different
slabs, and any common spatial boundary row is kept.

These statements concern exact conditional sampling;
the temporal-component sampler within one slab can
remain a large interacting problem. A full
four-dimensional nondegenerate Wilson co-plaquette
graph has 18 distinct neighbors per link (six faces
times three other edges each). The scalar matrix
with entries \(\beta/4\) on these edges is regular
with largest eigenvalue \(18\beta/4>1\) at the
benchmark; the original Leake--Li hypothesis on
that graph would fail. The decimated conditional
row comparison does not change this fact.

## Scope of the acceptance

The 15-row window comparison controls relative
exposure under an already fixed spatial exterior.
The lifted block gap is a gap of a conditional
resampling law with that same exterior held fixed.
A lower bound on the physical CL score exposure
and its required cutoff/period return budget are
absent. The proof also supplies no global Wilson
spectral gap, sampler runtime estimate, or continuum
mass gap.
