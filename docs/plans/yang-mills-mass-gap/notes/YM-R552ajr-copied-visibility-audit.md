# YM-R552ajr. Adversarial source audit of copied visibility

## Verdict and scope

**Accept with explicit hypotheses (same-family review)** of equations (2)–(5)
of R552aj, pinned at `dde25a6a5`, as conditional paper deductions from
the November source pin `c1bb5a5566b2bad9d593980d470439f815895317`.
The additional integral-of-norm bound really occurs before the use of the
unmarked partition identity. The copying step works for the complete
disjoint stochastic dependence cones in the stated layout. The last-step
posterior calculation applies in this layout even at a fixed, non-gauge-
invariant output (u). An independent model-family review is still needed.
This review reads source only. It does not verify the November producer
theorem or replay Lean.

## 1. Absolute stopped coefficient, with the actual toll

At `FullVolume/Dusk/Tackle.lean:21–38`, the theorem uses one common
degree, the labels transported with `item` at the copy centers, and a
full mode `Stock.final A` with toll (w^K). The same theorem's line 44
identifies the site-count factor in the expense. The openings apply to
both stops (l=k,k+1): `Overlay/Prior.lean:23–34` supplies precisely
the required inequality with the multiplier 1, and preserves it at
later levels by the growth condition in `Tabs`. We need (N>k+1),
(m) at least the label references, the same actual family and every
producer input to `occursT` for the repeated template.

Independently of the moment identity at the end of the proof, the full
coefficient of `MergeProof/Bungalow.lean:52` is exactly the top
unnormalized density multiplied by the marks. Indeed
`MergeProof/Accent.lean:30` defines the singleton sum and
`Extra/MULTISOURCE_TRAJECTORIES/Initial.lean:18–28` proves
`pass_fire` as the literal product of scalar insertions on the mode.
There is no extra mesh factor in those two definitions. In
`FullVolume/Dusk/Placed.lean:21–33`, the coefficient is pushed with
the representative beta at each step, and the `Served` and `Vault`
inputs are supplied for that field. The pointwise coefficient recursion,
`MergeProof/Arbol.lean:63–64`, uses `push_get`. Probability Haar
is explicit in `RG/Block.lean:69–74`. Thus the iterated coefficient
is the density (Q_l) in R552aj, assuming the selected history starts
at the stated bare Wilson density as required by the producer data.

In `MergeProof/Arbol.lean:19–26`, let (c) denote the numerator
bound named `k` there, (t) the positive toll, \(Z_l=\int A.eval\).
The proof first bounds the integrable pointwise coefficient by (c/t)
using `Poly.member` and `hove`, then integrates this *constant* under
probability Haar. Consequently \(\int |Q_l|\le c/t\), prior to
`norm_integral_le_integral_norm`. The denominator bound depends only
on the unmarked representative. Replacing the numerator in line 25
by \(\int|Q_l|\) gives the same final bill. The comparison
`Vac/Treasury.lean:38–58` uses only `represents`, the coupling band,
and the positive local budget terms. In line 66 of `Arbol.vista`
one needs just `History.partition_eq`, not the marked identity
established by the preceding induction. The value of (t) is (w^K)
and the bill is the one bounded in `Placed`, hence equation (2).
This sequence proves the claimed stronger form from the written proof
intermediates. It does not assume that a bound on the integral of a
complex density controls its variation. In fact the normalized two-
point signed density (Q(+)=R, Q(-)=-R), with probability Haar
replaced by the fair measure on two atoms and (R>0), has zero
integral but variation (R). This is an independent control on the
logical importance of the intermediate estimate.

## 2. Local pullbacks, gauge averages and chessboard copies

The local history representation follows directly from
`RG/Block.lean:31–48,63–74,118–131,141–150`.
Conditional on a previous field, the normalized site-frame masses
are independent over sites, the predictor masses are independent
over bonds given the frames, and the independent bond-noise laws
are Haar probability densities shifted by their predictions.
Fresh independent random variables can sample these finite choices
and Haar noises at each step. A previous field is itself generated
from earlier variables and the original field. This construction
proves independence of outputs **conditional on the original field**
only when their entire backwards read sets and seed sets are
disjoint. It allows arbitrary dependence of bonds within a patch.
The frame sets include *both* endpoints of every read bond. If two
test regions retain a common frame seed (Z), e.g. a fair sign
with each test equal to (Z), their individual pullbacks can both
vanish while the pullback of their product is 1. Merely disjoint
bond sets would not suffice.

The geometric condition in R552aj is strong enough. The patch
radius in `RG/Patch.lean:44–49` is ((J+3)L) finer lattice units.
The axial and pair routes between patch points remain in the
bounding box. The connector in `RG/Block.lean:34–37` runs from
one endpoint-centered patch to the other along the bond direction,
with the fixed transverse displacement. All frame, score, predictor
and connector reads are therefore inside the conservative per-step
physical expansion ((J(j+1)+6)a_j) used in R552ac and R552aj.
With output endpoints at distance at most (a_m/4) and (1), the
cone lies within distance (3a_m/8) of its center. On the fitting
periodic layouts (distinct centers modulo the issued period,
positive margins including rounding, and no stencil crossing a
cell seam), these closed regions do not intersect. This also
applies to reflected layouts and to the end field of the extra
last-step likelihood calculation. The complete native source
stencils must separately fit by the stipulated `clear_interior`
limit. No finite-regulator stencil should be cut at the seam.

For a collection of arbitrary tests, fix the gauge group at level
(l) on the complete endpoint sets of their reads. The sets are
disjoint, and `History.BlockControl.gauge` at
`RG/History.lean:117–119` passes gauge transformations through
each embedding. Each embedding is injective, so those prescribed
level-(l) values have a fine extension. The joint density is
unchanged under it, and the native marks are invariant by
`Source/Construction.lean:103`. Integrating Haar independently
over the endpoint sets proves equality of the entire reading
with its gauge-averaged version. These averages preserve the
test bounds and dependence sets. Conditional integration in the
local kernels now gives pointwise measurable, local, gauge-invariant
versions (b_x) of the pullbacks. This pointwise choice matters
for `Cells/Cut.lean:109–113`, which requires `LocalOn` and
pointwise bounds. Integrating the actual local kernels rather than
choosing arbitrary conditional-expectation representatives supplies
these versions.

The copy maps have exactly the origin required at every level.
For an odd integer side (r=2q+1) the base of the centered link cell
is (-q) on each axis (`Cells/Packing.lean:27–38`). On a
flipped axis the additional displacement in `Cells/Tiling.lean:61–63`
is (r-1=2q), since `Cells/Cut.lean:26–28` gives
`Kind.shift .link=1`. The translation is therefore
(-q+c-q+2q=c) on that axis and (c) on an unflipped axis.
All intermediate translations are embedded from the same level-(m)
grid. The conjugation in the copying rule is applied to the entire
product, which equals the product of the individually conjugated
factors. Inverse transport of the template mark is available by
the label action and star in `Source/Construction.lean:73–97`,
with the coefficient bound chosen over these finitely many labels.
The kernel symmetry `RG/History.lean:113–116` transports the
bounded pullback exactly, using the matched signed affine maps.
The ordinary Wilson seam inequality requires precisely interior
templates, as in `Cells/Certificate.lean:14–24`.

For one root, conditional independence given the original field
turns the product of repeated pullbacks into the conditional
expectation of the product of repeats of the bounded test on the
same stop field. Pair this product with (Q_l), take its absolute
value bounded by one, and apply section 1. The (K)-th root gives
(3). Repeat for each occupied root template, filling the
remaining cells by 1. This gives (4); no assertion of independent
Wilson cell fields is involved.

## 3. Posterior with arbitrary joint output tests

For any fixed output (u), condition first on the previous field
(Y_{k+1}) and integrate all tags not needed by the union of patches.
The likelihood factorization in `RG/Block.lean:44–46,63–67`
and its normalized conditional sums give exactly the product of
patch likelihoods, because the endpoint-frame sets of distinct
patches are disjoint. The last step shares no tags between them;
within a patch the tags are still integrated jointly. The correct
precision is \(\rho=\beta(N,p,k+1)\,\mathrm{kernel.penalty}>0\),
using `RG/History.lean:209` and `RG/Patch.lean:31–38`.
The source price in `Gauge/MatrixGroup.lean:115–116` is
\(1-\operatorname{ReTr}/\mathrm{repDim}\), whose range is
([0,2]) in the fundamental SU(2) realization, with the range
bound given in line 145. Thus
\(b_+=1/Z_\rho,\ b_-=e^{-2\rho}/Z_\rho\) for the source's
penalty convention. The ratio is \(e^{2\rho}\). The normalized
tag mixtures preserve \(b_-^{s_x}\le L_x\le b_+^{s_x}\).

At fixed (u), \(L_x(\cdot,u_x)/b_+^{s_x}\) is a bounded measurable
test on its preceding-field read set, with its remaining history
cone strictly inside the same cell. It need not be invariant in
the preceding field with (u) fixed. Section 2 establishes the
averaging identity exactly for this non-invariant function; it
does not require a transformation of the held-fixed (u).
Use (4) with this product to bound the numerator of the
conditional mean by \(b_+^s\prod_x D_x(k+1)\). The denominator is
at least (b_-^s>0) after ordinary averaging, including for every
fixed (u). The resulting (5) is a bound for the signed joint
numerator divided by the *ordinary* joint likelihood. This
derivation proves the asserted pointwise density version and its
duality with arbitrary joint tests. It assumes the fundamental
representation for the stated equality of the single-noise
ratio; the range bound alone would give the same upper bound in
the more general matrix-group setting.

## 4. Required limits and outstanding work

The conclusions require the same November producer family, the
ordinary unselected Wilson realization, the synchronized issuances
and the fitting order of limits assumed in R552aj and R552ac.
The hypotheses about a separated native word exclude multiple
marks at one site in a single summand. Shifted and reflected
centers must be included in the layout when those summands are used.
At fixed (k), (D_x(l)) and \(\rho_k^*\) are finite with all
parameters from the same selected history; no uniformity in (k)
is proved. The bound supplies the first finite cost of R552ai
and not the decay of its reflected error. The finite conditional
mean inequality alone does not yield even a nonzero continuum
gap, and it does not establish the producer family for a
different extraction.

An independent review should concentrate on the use of
`Arbol.sail` before the marked identity in `vista`, the pointwise
local pullback versions required by the seam inequality, and
the held-fixed-output average above. All three are genuine
conditions of this argument. Source coordinates checked include
more than the cited locations in the author note. No numerical
measurements, Lean or model calls were made.
