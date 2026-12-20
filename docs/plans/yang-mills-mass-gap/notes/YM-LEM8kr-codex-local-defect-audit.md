# YM-LEM8kr — Stress review of the random frozen-coordinate repair

**Verdict:** REVIEW accept, as the conditional one-step compact
Wilson estimate at 2ee9fceec917932828f03ba7d9e5309113f0e939.
The proof needs the global compact coordinate interpretation
of the oscillations, the stated support-diameter buffer, and a
fitting comparison cube or the small-torus argument below.
No hidden assumption about the conditional distribution of
the random pattern is needed. The physical-size coefficient,
a corresponding split for the coarse exterior term, and the
defective tower estimate remain open.

## 1. Vector covariance form with product Neumann boundaries

The product-cell Neumann and scalar graph-domain argument in
LEM8g has been reviewed separately (3654ef3b8). It supplies
a direct justification of the differentiated vector identity
in LEM8k. On a compact product of smooth convex log balls let
the vector form domain consist of \(H^1\) vector fields with
zero normal component on each cell face. Its norm is
\[
 \mathfrak a(v,v)=\int\bigl(|\nabla v|^2+v^TU''v\bigr)d\nu
       +\int_{\partial} \mathrm{II}(v_{\tan},v_{\tan})\,d\nu_\partial .
\]
The facewise curvature term is continuous in the trace norm
and nonnegative. This form is coercive by the uniform lower
Hessian bound \(\lambda\beta I\).

For a smooth tensor Neumann function h and a tangent vector w,
differentiate the scalar equation and integrate by parts. The
boundary term from \(\partial_\nu\nabla h\) is the negative of
the second fundamental form on the tangential components,
by differentiating \(\partial_\nu h=0\) along the face.
Consequently
\(\mathfrak a(\nabla h,w)=\int\nabla(Lh)\cdot w\,d\nu\).
This identity extends beyond smooth w by ordinary integration
by parts against \(H^1\) fields with the specified trace.
The product corners have lower dimension and add no extra
boundary integrals for these tensor functions.

To justify the weak solution precisely, let \(Lh=f-\nu f\)
be the variational scalar Neumann solution and choose the
tensor eigenfunction approximants \(h_k\) of LEM8g, with
\(Lh_k\to f-\nu f\) in \(L^2(\nu)\). The full Bochner identity
gives
\[
 \mathfrak a(\nabla(h_k-h_l),\nabla(h_k-h_l))
       =\|L(h_k-h_l)\|_2^2 .
\]
Thus the gradients converge in the closed vector-form domain.
Their \(L^2\) limit is \(\nabla h\) by scalar graph
approximation. For a fixed tangent w, integration by parts
on the right gives
\(-\int (Lh_k)\,\operatorname{div}_\nu w\,d\nu\); there is no
boundary term since \(w\cdot\nu_{\rm out}=0\).
This converges for \(w\in H^1\), and equals
\(\int\nabla f\cdot w\,d\nu\) when f is smooth. It follows
that the gradient of the weak solution satisfies the
differentiated vector equation against the whole vector-form
domain and has \(\mathfrak a(\nabla h,\nabla h)=\operatorname{Var}(f)\).
In particular the exact dual norm of df is
\(\sqrt{\operatorname{Var}(f)}\), without restricting the
dual test to gradient fields. This argument uses neither a
smooth Poisson solution at product corners nor a boundary
regularity assertion for an arbitrary conditional law beyond
the specified smooth convex product.

The weight W is constant in the configuration variables and
scalar on all components of any one cell. Multiplication by
W and its inverse preserves the tangent constraints. It
preserves the gradient and curvature parts of
\(\mathfrak a(W^{-1}v,Wv)\) exactly. Finite range and the
uniform absolute Hessian row and column bounds control
the Hessian difference by
\(C\beta(e^{aR}-1)\|v\|_2^2\), for periodic spatial distance
and the truncated exponential weight. Choosing a with
\(C(e^{aR}-1)\le\lambda/2\) absorbs this into one half of
the original form. The test against \(W^2\nabla h\) is
then legitimate in the closed vector domain. On the
support of df its weight is one, and on the support of
dg the chosen truncated weight is constant \(e^{ad}\).
The two exact dual norm bounds give (2), including the
factor two. Smooth local approximants are dense for their
finite-coordinate marginal (positive continuous density);
therefore covariance decay holds for all \(L^2\) local tests
and for all common frozen good cells. The derivative of the
boundary-change expectation is a covariance against the
local energy derivative, with support at distance at most R
from the varied cell and supremum norm \(C\beta\) times the
path speed. The line segment stays inside the convex
log product. Its bounded length and (2) prove (3), with
\(e^{aR}\) absorbed into its constant. The number of cells
in the tested distant set does not enter (3).

## 2. Hamming comparison and prescribed frozen assignments

For a block update on \(B\setminus S\), changing one prescribed
exterior cell j differs in the conditional law of the whole
distant free subset at distance greater than r by TV at most
\(C\beta e^{-ar}\). Maximal coupling of that marginal, followed
by conditional sampling of the remaining coordinates, gives
a mismatch expectation bounded by the displayed near volume
plus the distant TV charge. The conditional law on the
free subset has a strictly positive continuous density for
each prescribed good value of the exterior. Hence its
marginal maximal coupling can be constructed measurably
from densities, with a regular conditional coupling of
the other coordinates. This also works when j is a
prescribed frozen cell inside B.

The outside-column count for a free discrepant j is
\((\ell+2R)^4-\ell^4\) at most, since the \(\ell^4\)
updates containing j erase this coordinate from their
exterior data and a farther exterior cell is outside
every interaction. With the choice \(r\) of LEM8k the
unweighted column sum divided by \(\ell^4\) is
\(O_R((1+\log(\beta\ell))^4/\ell)\).
For completeness, with \(\ell=\lceil C_0(1+\log(1+\beta))^6\rceil\)
this ratio is bounded by a constant times
\((1+\log C_0)^4/C_0\) uniformly in the stated beta range.
It can therefore be made one quarter by a fixed \(C_0\).
The influence distances are at most \(\ell+2R+2\),
so the exponential weight ratio multiplies the free
column bound by at most two. The corresponding count
for a prescribed j includes the cubes containing it,
giving the stated polynomial logarithmic injection.

To see the optimal coupling step without a hidden stationarity
requirement, compare two Gibbs laws with the *same fixed set*
S and different prescribed good values. Choose any coupling
minimizing the finite expected weighted Hamming mismatch.
The cost is lower semicontinuous on the compact product,
so a minimum exists. Conditional on its outside configurations,
couple one resampling of \(B\setminus S\). Both new marginals
are the original Gibbs laws, by their conditional kernels.
Exterior changes can be ordered one cell at a time and
their block coupling costs added by the triangle inequality
for weighted Hamming transport. The individual maximal
couplings and their finite gluing can be selected measurably
from the positive densities. Equivalently use measurable
approximate optimal couplings, with error tending to zero.
Minimality of the original total cost bounds the mismatch
removed in \(B\setminus S\) by this summed injection.
Averaging the cube inequalities removes exactly \(\ell^4\)
copies per free coordinate. The free weighted column sum
absorbs at most half of that amount, leaving only the frozen
injection. Adding the direct frozen mismatches proves (4)
with the stated K (or increasing it by one). Averaging the
comparison over the second law's frozen marginal proves
the version comparing to \(\nu_c\). No measure comparison
or stationarity of the actual random bad-set distribution
is used in this step.

## 3. Exact disintegration of the actual random pattern

I reopened the projected root inverse and conditional density
in Hexagon v7 main.tex:33059–33090 and 33354–33372 and its
support proof immediately following Proposition 444. The
genuine \(c\)-fiber is a positive continuous density on the
compact product of free SU(2) links z. Every plaquette
factor depends only on coarse and chart links within a
fixed base-block range and each path Jacobian only on the
two endpoint blocks of its pair. The log coordinates on
good balls are genuine product coordinates. For the bad
set use the full compact chart variables, or a Borel
principal-log representative off its angle-pi cut locus.
The latter locus has conditional measure zero and no global
smooth logarithm is needed.

Fix c. Write \(B_0(z)\) for the union of the deterministic
deleted-term supports and the cells with any outside-good
coordinate. Let \(S(z)\) be its fixed-radius enlargement.
For a realized pair \(S=\mathcal S, z_{\mathcal S}\), every
bad coordinate is already in \(\mathcal S\). A proposed
completion of the free coordinates has
\(S(z)=\mathcal S\) if and only if all its free coordinates
are good: necessity follows from \(B_0(z)\subset S(z)\).
For sufficiency, recover \(B_0(z)\) exactly from the
realized frozen values and the deterministic deleted
supports; its enlargement is unchanged. Thus conditioning
on the pattern and its frozen values adds exactly the
product of good-ball indicators for the remaining variables.
This is a statement for the realized values of the frozen
information, which suffices for the almost sure regular
conditional law under the actual fiber. It is not a claim
that choosing a random pattern and then freezing it preserves
the unrestricted density without the good-domain constraints.

Take the enlargement radius at least the diameter of every
interaction support (uniformly fixed). Any interaction
factor containing a free variable then contains no bad
frozen variable: if it did, its free variable would lie in
the enlargement. All supports of deleted type-two terms
are entirely frozen by construction. Replacing an outside-good
frozen value by zero therefore changes only factors constant
on the free set. The ordinary conditional density in its
remaining good log coordinates equals exactly the conditional
density of \(\nu_c\) with those modified good boundary values,
up to a constant canceled by normalization. Positive
conditional densities of the comparison law provide a
valid conditional version at each such good boundary.
In the special case of an empty free set both laws are
trivial. The argument includes the log Haar and inverse-root
Jacobian factors in the support list.

This checks the equality of conditional laws required in
(1). It depends on freezing all chart variables in the
specified cells and the full support buffer, not just the
out-of-ball variables. Conditional on H and c the block
form in the free law further conditions on the original
chart exterior. The conditional expectation sigma-algebra
contains that exterior; integrated conditional variance is
therefore no larger than its original unconditional block
variance at fixed c. This gives (5) by the all-function
block inequality on the actual free conditional law.
No bound on the probability of the realized pattern was
used for this energy comparison.

## 4. Local variance charge and small tori

Use \(a_T\) on the **full compact global chart** at fixed c,
including outside-good coordinates, uniformly over c and
the other coordinates. This interpretation is required to
compare the actual frozen assignments to good ones.
Telescoping coordinate replacements over any cover by
u-cubes gives both the oscillation bound A and the
pointwise sum of \(a_T\) over cubes with a mismatch; overlaps
can only overcount. The weights
\(w_i=\sum_Ta_T e^{-\eta\operatorname{dist}(i,T)}\)
are positive if A is nonzero, dominate \(a_T\) on T,
and have the required weight ratio by the triangle inequality.
Average the good-law conditional coupling over its frozen
marginal and include the discrepancies of the actual
outside-good frozen values, which cost at most the total
frozen weight. Increasing K by one if necessary leaves
the proposed polynomial logarithmic order. The conditional
mean difference is thereby at most
\(\min(A,K\sum_{i\in S}w_i)\).
Its square is at most \(AK\sum_{i\in S}w_i\).

Each event \(i\in S\) has an actual fine-plaquette cause in
a fixed finite neighborhood. This holds both for a directly
bad chart coordinate by the LEM8j local angle estimate and
for every cell in a deleted coarse plaquette term's support
by its four-root coarse-angle estimate. The extra enlargement
preserves a fixed neighborhood size. No conditional independence
of these events is needed. Integrating over c under the actual
Wilson law gives the individual probability bound \(Cp_\beta\).
The deterministic weight sum per u-cube is
\(O((u+\eta^{-1})^4)\) by periodic shell counting. Thus (6)
follows directly by linearity of expectation, clearing the
random-pattern contribution with a local charge.

The average over all translates of the initial cover
equals its number of cubes divided by \(L^4\) times the
sum over all translated u-cubes. Since
\(\lceil L/u\rceil^4\le16(L/u)^4\) for fitting u,
this is at most \(16 I_u(f)\). The chosen translate
depends only on the deterministic uniform oscillations,
and the energy still uses all origins. The variance
decomposition consequently gives (1).

The weighted cube comparison as written requires a torus
fitting \(\ell(\beta)\) as well as u (this is stated in
section 2). If the proposed result is desired on smaller
tori, there is a direct alternative with the same order
of defect. When \(S=\emptyset\), the conditional mean
equals \(\nu_c f\) by the exact disintegration above.
Otherwise their difference is bounded by A. Hence its
variance averaged over c is at most
\(A^2\Pr(S\ne\emptyset)\le C A^2 L^4 p_\beta\).
For \(L<2\ell+4R+4\), this is bounded by the right side of
(6) since \(\ell\ge1\) and \(K\ge1\). This handles the
small fitting u tori without needing their large comparison
cube to fit.

The exact chart support to an aligned fine cube and its
conversion to all fine origins are as checked in
YM-LEM8gjr (3654ef3b8). For a fine cube of side N, choosing
\(m=\lfloor(N-1)/2\rfloor\), the normalization factor is
\((N/(2m))^4(m/(m-1))^4\); this preserves the approaching-one
large-cube fiber constant. The oscillations can be charged
to fine-link changes inside the one-predecessor-layer
enlargement of the chart cubes. This uses the global
projected inverse support, including away from the good
balls. The modified ancestry estimate for the local L1
oscillation sum in W5 follows by using \(\min(1,a)\le a\)
before summing, thus its squared growth is indeed at most
\(s_f^2 e^{2q_n\tau}\operatorname{osc}(f)^2\).

The estimate removes the global rare-event probability
from a one-step fiber comparison for localized observables.
It requires the one-face tail with a coefficient
\(K(\beta)(u+\ell(\beta))^4\). No argument in the reviewed
proof pays that coefficient at physical-size u under the
logarithmic bare tuning, controls the corresponding
coarse exterior terms, or propagates the L1 oscillation
charge through the nonlinear conditional-mean tower.
Consequently the reviewed result remains a conditional
ingredient in the mass-gap program.
