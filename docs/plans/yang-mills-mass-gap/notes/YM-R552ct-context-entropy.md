# YM-R552ct. Regional chart removal with an explicit past-boundary information charge

## Result

A conditional chart entropy inequality can be lifted to a defective
entropy inequality for the actual current-slice prior in the output
frame. The extra term is exactly the information that the localized
probe likelihood can reveal about the chart context, together with a
score-weighted bad-chart charge. This term is necessary even if every
individual chart is a product law. For the Wilson regional chart the
context may be reduced to the transported spatial boundary and the
earlier lid, without charging every temporal connector as a separate
observation. The unconditional bad-chart cost is explicit in the
slab depth, radius, coupling and regional volume. A Gaussian bridge
calibration gives a small earlier-lid charge from the fixed adjacent
output. No comparable Wilson bound at physical scaling is proved.

## Labels

**Conjectured** pending independent paper review. **Source-claims**
for CL, CH, R552cr and CS at 70f3a6ad9, including the corrected
one-step output frame and the restricted-chart comparison in its
Sections 6–8. The entropy chain rule and Gaussian semigroup
inequalities are standard.

## Evidence

### 1. Disintegrate the original score, not the original probe

Use CS with adjacent current and output slices, fixing the original
history R_j and the original outgoing T along with Y. For each
deterministic current spatial block S, let B=(Y,T,X_{S^c}), and use
CL's a(X), mixture factor d_X, and g=(a-1)/d_X. With any added
context Z, a possibly past-dependent field observation, one cannot
use the original pinned-probe mixture on (X,B,Z): the likelihood
ratio there need not be a(X).

Instead, under the original conditional law mu given R_j, sample a
synthetic probe U* using exactly the true conditional density
p(u|R_j,X), independently given X of all other variables. The
law of (U*,X,B) agrees with that of the original probe and (X,B).
Use the joint conditional experiment with density d_X against mu
on the entire field, denoting this synthetic mixture by M*. Its
marginal on (X,B) is the original mixture. The reference measure
for u remains the original q_j(u)du. At fixed R_j and all pins,
the conditional prior to which entropy inequalities are applied
is the actual Wilson measure mu; it has not been multiplied by a
synthetic probe density.

For arbitrary field context Z, including an event taking two
values, the ratio on (X,B,Z) is now precisely a(X). The conditional
expectation of g in this mixture is the CL score of the marginal
ratio E_mu[a|B,Z]. Define
\[
 R_i(S;Z)=\left\langle E_{{\cal M}^*}
             {\rm Var}(E_{{\cal M}^*}[g|B,Z]\mid B)\right\rangle .
\]
The CL bracket sums retained coordinates and integrates original
histories, q_j(u) du and (1-theta)dtheta. Its entropy identity, or
total variance, gives
\[
 \begin{split}
 W_i^T(S)&= R_i(S;Z)+
             \langle E_{{\cal M}^*}{\rm Var}(g|B,Z)\rangle,\\
 R_i(S;Z)&=\sum_j I(U_j^*;Z\mid R_j,B).                 \tag{1}
 \end{split}
\]
In the second line the mutual informations are in the synthetic
experiments just defined, including the original distribution of
R_j. They do not assume a common joint distribution of synthetic
history coordinates. If the entire reveal list is used, an
alternative is to sample one full synthetic probe U* from the
actual p(U|C,X), independently given (C,X) of all other variables.
In this alternative (1) holds with one mutual information using
C instead of R_j. Indeed both the full W^T(S) and its local forms
are determined by the actual joint law of (U,X,Y,T), preserved by
this synthetic construction. Entropy inequalities may then use the
prior given only (C,B). Subsequent arguments work for either
construction. We use the coordinatewise construction for bounds
retaining an arbitrary chosen set of the CL chain-rule terms.

There is a local monotonicity in the correct direction. For any
partition of S into subblocks A, or its individual links,
\[
 I(U_j^*;X_A\mid R_j,B,Z,X_{S\setminus A})
        \le I(U_j^*;X_A\mid R_j,B,X_{S\setminus A}).     \tag{2}
\]
In fact the difference of the right side and left side is
I(U_j^*;Z|R_j,B,X_{S\setminus A}), by the synthetic conditional
independence given X. This uses the complete score on X, not a
score recomputed on a smaller time arc. It also permits a context
that depends on X, such as a chart indicator.

### 2. Conditional entropy with bad contexts

Let Z_0 be a field context, G an indicator of chart success, and
Z=(Z_0,G). Suppose that for every good context (or almost every
under its actual conditional law), the actual conditional prior
of X_S given (R_j,B,Z) satisfies the entropy tensorization (5) of
CS, with constant K and decomposition into subblocks A.
Apply it to the synthetic probe posterior relative to this
conditional prior and integrate over the synthetic probe. By
(1), (2), and nonnegativity of all conditional informations,
\[
 \begin{split}
 W_i^T(S) &\le K\sum_{A\subset S}^{\rm partition} W_i^T(A)
          +R_i(S;Z_0)+Q_i(S)+B_i(S),\\
 Q_i(S)&=\sum_j I(U_j^*;G\mid R_j,B,Z_0),\\
 B_i(S)&=\sum_j E[1_{G=0}\,
            I(U_j^*;X_S\mid R_j,B,Z_0,G)] .              \tag{3}
 \end{split}
\]
Here the last line means the conditional information at the
realized conditioning values, then averaged over their original
distribution. Q_i is at most the conditional entropy of G,
summed over the same histories. For p=Pr(G=0) in the unpinned
law, this is at most M h_2(p), where M is the retained coordinate
count and h_2 is binary entropy in nats. The full synthetic list
construction reduces this flag charge to h_2(p).

The bad-context cost admits both an exact score diagnostic and
a coarse unconditional bound. Namely
\[
 B_i(S)=\left\langle E_{{\cal M}^*}
                    [1_{G=0}{\rm Var}(g\mid B,Z)]\right\rangle
     \le \left\langle E_{{\cal M}^*}[1_{G=0}g^2]\right\rangle .
\]
The last expression is bounded by M(1+48 beta)p. To see this,
at fixed R_j,u integrate (1-theta)dtheta with density d_X against
mu. The scalar integral is a log a - a + 1, which is at most
1+48 beta a because CL gives |log a|<=48 beta. Averaging
q_j(u)du gives 1 for a(X), and averaging the retained histories
recovers the actual unpinned probability of the bad event. This
avoids a factor exponential in beta from conditioning on u.
The argument is valid even when G depends on earlier fields
correlated with the original raw probe, since M* was used.

A slightly sharper bound on B uses entropy directly. At fixed
R_j,B,Z, the predictive law of U* minimizes the average relative
entropy from p(u|R_j,X). Use instead the original q_j(u) as a
trial predictive law. The integrand KL(p(.|R_j,X)||q_j) is
nonnegative and at most 48 beta pointwise. Hence
\[
                B_i(S)\le 48\beta M p .                  \tag{4}
\]
For the full synthetic list use the analogous original q(U|C);
its log density ratio is at most 48 beta M by the chain identity
and CL (1). The bound (4) still holds. In either construction it
is possible to keep the exact score-weighted B_i instead of this
unconditional upper bound.

There is also a one-term bound combining Q and B. Both can be
charged to the original prior disintegration before incorporating
G via the same conditional entropy chain rule. We keep Q explicit
because a bit costs at most h_2(p), independently of the
conditional density-ratio bound. With any positive relative
budget
\[
 R_i(S;Z_0)+Q_i(S)+B_i(S)\le \eta W_i^T(S)+\delta_i(S),
                        \qquad 0\le\eta<1,               \tag{5}
\]
equation (3) gives
\[
 W_i^T(S)\le \frac{K\sum_A W_i^T(A)+\delta_i(S)}{1-\eta}.
                                                               \tag{6}
\]
This is an actual-prior statement at finite lattice cutoff,
for the score-weighted entropy class of CL. It does not condition
away an unknown part of the original loss. It suffices, for
example, to bound the predictive channel X_S -> Z_0 given
(R_j,B) by a relative entropy contraction eta<1; all actual
conditional probe laws are then admissible inputs by disintegration
and (1). A common minorizing distribution of mass c>0 for this
conditional channel would imply such a bound with eta=1-c by
relative entropy convexity, but uniform minorization is not assumed.

A whole-slice version has W_i^T(all)=L_i by CS. A regional version
does not furnish a localization of L_i into the regional W_i^T(S)
without a further entropy or overlap comparison at the regional
scale. That comparison is a distinct condition in CS (2)–(5).
One must not sum (6) over a partition and treat the resulting
regional sum as already comparable from below to L_i.

### 3. Regional Wilson chart context and its information charge

Use ordinary Wilson plaquettes on a rectangular spatial patch S
and h free past spatial layers, indexed by t=-h,...,-1; t=0
is the known adjacent output, and t=-h-1 is a fixed earlier lid.
Assume this region fits strictly between the probe and the output,
with at least the lid after the probe. The spatial set of free
links is S at every such layer. It is enough to condition on the
spatial lateral halo, the lid on S, and the temporal connectors
at the involved vertices along this slab. Additional connectors
along the lateral halo are included to compute its transported
spatial links. Every plaquette touching a free spatial link
is then either wholly in the region or has its remaining boundary
variables fixed. Integrating all other fields gives the exact
ordinary Wilson conditional specification on the free spatial links.

The raw context can be reduced. Transport each spatial edge
from its time layer to t=0 using the product of these fixed
forward temporal connectors at its two endpoints. This gauge
change is a product of single-link Haar-preserving rotations
conditional on the raw context. The transported temporal staples
are consecutive transported spatial edges. Every spatial face
term in the conditional action only involves the transported
free variables or transported spatial boundary values. The
conditional law of the transported spatial variables therefore
depends on the raw context only through the transported lateral
halo and lid, and the given B, including the output. Denote this
reduced context Z_0. Conditional on B, the transported current
variables are transformed using the already-known outgoing T
alone. Averaging over the raw context with this same reduced
Z_0 thus gives exactly the same conditional kernel, by
disintegration and uniqueness of this explicit positive density.
The free earlier transported variables are auxiliary variables
for integration, not observations in the predictive discrepancy
R_i(S;Z_0).

The context is not independent of the earlier probe likelihood.
In particular, transport of an earlier lid to a known output
uses a connector product between fixed ends. CS's one-step
independence does not apply to this product or the transported
lid. The reduction just proved charges the smaller context
I(U*;Z_0|...) in (3), and does not assert that it vanishes.
For a cubic region of s^3 vertices and side integer s>=2, the lid
has O(s^3) links and the lateral halo O(h s^2) spatial links.
The context size after the reduction is consequently
O(s^3+h s^2), apart from the fixed output already in B and
conditioning variables. Raw freezing of all temporal connectors
would instead add O(h s^3) group coordinates. The information
cost of the reduced context can still be substantial.

Use the actual output edge Y_e as the quaternion reference for
every transported variable at that spatial edge. Fix b<=1/2,
and use the chart with three real vector coordinates in the
product cube [-b/sqrt(3),b/sqrt(3)]^3, restricting to the positive
scalar hemisphere. Good context requires:
* every reference output spatial plaquette touching S has chord
  at most d;
* all transported spatial boundary links involved in the region
  lie within their corresponding reference cube;
* all free transported spatial variables lie in that cube.

The first two tests depend only on the fixed reference and
reduced context; the last is exactly a product restriction on
the free variables. Recall the exact convex temporal chord
Hessian CS (12), bounded spatial Hessian error and Haar chart
error. If
\[
                       b+d+\beta^{-1}\le c(h+1)^{-2},    \tag{7}
\]
for a sufficiently small universal c, the restricted joint
negative log minus beta ||z_current||^2/4 is convex. This
also covers fixed lateral spatial links: the reference plaquette
and all their deviations are bounded, so the same local
lower Hessian estimate applies. The fixed earlier lid causes
no negative Hessian contribution to the temporal chain.
Prékopa and the CS product-cube entropy proof give K<=K_0
for an absolute K_0 independent of the patch size and fixed
good context, as long as (7) holds and beta>=1. This is an
existence-of-constant statement using the universal Hessian
bounds in CS. No optimal constant or large slab extension is
claimed.

The sign of G=1 depends on free earlier variables as well as
the prior X. Its projection into the synthetic probe experiment
is still legitimate: U* was defined conditionally on X alone.
The earlier free variables are integrated with the exact product
cube restriction in both the pivot law and its entropy
comparison; no transfer to the unrestricted Wilson law was
used to prove that conditional comparison.

### 4. Probability and physical scale of the chart charge

Let S^+ be S enlarged by every spatial edge in a plaquette
touching S and the relevant boundary for the gauge transform.
For a cubic region this has O(s^3) edges. Let N_t count the
temporal plaquettes of these edges from the earlier lid to the
output, N_s the reference spatial plaquettes touching S. Thus
N_t <= (h+1)|S^+| and N_s=O(|S^+|). In the transported frame the
chord distance between spatial links of the same edge in
consecutive layers is the actual temporal plaquette chord.
This is an equality after a unit quaternion left/right
rotation. If each of the N_t temporal chord costs has
chord <= b/[sqrt(3)(h+1)], then cumulative deviations from
the output reference are at most b/sqrt(3), guaranteeing
membership in every specified cube, including fixed boundary
links and free variables. If each reference spatial chord
is at most d, the remaining good test also holds.

By CH's ordinary normalized deletion bound as used in CS,
without any conditioning-price factor the unpinned probability
p of a bad context or bad chart is at most
\[
 p\le \min\left\{1,L_\beta\left[
 N_t\exp\!\left(-\frac{\beta b^2}{6(h+1)^2}\right)
            +N_s\exp\!\left(-\frac{\beta d^2}{2}\right)\right]\right\}.
                                                               \tag{8}
\]
This union bound is over actual field plaquettes; it does not
apply a Wilson tail estimate under arbitrary conditioned pins.
Write the right side as p_*. When p_*<=1/2, a sufficient
absolute cost for Q_i+B_i is
\[
              M h_2(p_*)+48\beta M p_* ,                 \tag{9}
\]
with one rather than M in front of h_2 for the full synthetic
probe. For larger p_* use entropy at most log 2 per indicator.
Neither bound is multiplied by the number of contexts of a
single block, but (9) must be summed if separate regional
errors are combined. The expected score diagnostic in (3)
can be much smaller than (9). No small bad-context entropy
is inferred solely from a high unweighted probability.

For b,d proportional to (h+1)^{-2}, equation (8) has an
exponential temporal factor exp(-c' beta/(h+1)^6) and
spatial factor exp(-c'' beta/(h+1)^4). At fixed coupling it
requires a short slab. When beta increases, slowly growing
h of order (beta/log beta)^{1/6} with sufficiently small
coefficient may pay polynomial powers of beta for a region
of polynomial beta volume. That is a microscopic size, not a
fixed physical size in the usual logarithmic bare scaling.
If beta=O(log(1/a)) for fine spacing a, h -> infinity yields
beta/(h+1)^6=o(log(1/a)); (8) then does not guarantee even
one prescribed power of a in absolute error. At a fixed
physical spatial side, n=O(a^{-1}) mesh units, a full slice
uses region volume O(n^3), while the total probe count is
also O(n^3). The coarse cost (9) therefore has up to two
volume factors (plus h). With many local patches the sum
p_* instead has the same total spatial-volume price.
This identifies the scale defect of the present unconditional
bound. It is not a lower bound on the probability of chart
failure or an obstruction to a sharper score-weighted argument.

The missing boundary charge R_i(S;Z_0) is separate from this
failure probability. Even exact probability one of the good
chart would leave it in (3). For a whole-slice patch, the
criterion needed is R_i(all;Z_0) <= eta L_i plus controlled
absolute defects, uniformly in the inner cutoff return at
each fixed period before the large-period return. For a
regional patch the corresponding criterion is (5), together
with an actual global-to-regional entropy comparison. It may
be enough to prove these under the CL score class rather
than for an arbitrary posterior density. The eventual
comparison to the input energy E_i itself is still needed.
Any lower bound on L_i/E_i must pay the cumulative loss
condition of CL (6)–(7) in those same ordered limits.
Equations (3)–(9) compare different localizations of L_i;
they do not create this absolute temporal dissipation.

### 5. Gaussian earlier-lid calibration and an exact failure mode

For a scalar (or mode-diagonal) Gaussian temporal bridge with
positive spatial stiffness, condition on both fixed endpoint
slices at times 0 and N, with current X at time 1 and earlier
lid Z at time h+1 from the known output, 1<h+1<N. The scalar
mode of spatial eigenvalue lambda>=0 has tridiagonal precision
with diagonal 2+lambda and adjacent entries -1, apart from
the common inverse covariance factor beta. Define
gamma>=0 by cosh gamma=1+lambda/2. Its Green function for i<=j
is
\[
 G(i,j)=\frac{\sinh(i\gamma)\sinh((N-j)\gamma)}
                 {\sinh\gamma\,\sinh(N\gamma)}
\]
up to the common beta factor, with the continuous limit at
gamma=0. This follows by solving the homogeneous difference
equation with zeros at 0,N, matching continuity and the unit
jump at j. Thus
\[
 {\rm Corr}(X,Z)^2
 =\frac{\sinh(\gamma)}{\sinh((h+1)\gamma)}
       \frac{\sinh((N-h-1)\gamma)}{\sinh((N-1)\gamma)}
 \le\frac1{h+1}.                                         \tag{10}
\]
For gamma=0 use the ratios of arguments; otherwise apply
convexity of sinh on the nonnegative axis to the first
ratio. The second is at most one. This gives a contraction
for the full multivariate Gaussian channel from the current
to the earlier lid, conditioned on the endpoints. Whiten
both centered marginals and decompose the singular directions
into independent standard Gaussian channels of correlations
r_l with |r_l|<=r_*=(h+1)^(-1/2). This channel factors into
a common Ornstein-Uhlenbeck step with correlation r_* and
another Gaussian channel of correlations r_l/r_* (which
may have deterministic components). Relative entropy for
the standard Gaussian contracts by r_*^2 under the first
step: use the Fisher representation of entropy along the
Ornstein-Uhlenbeck flow and the gradient commutation plus
conditional Cauchy-Schwarz inequality I(P_t f)<=exp(-2t)I(f),
then integrate starting at the step time. The second step
contracts by at most one by data processing. This proof
holds for arbitrary density inputs after approximation.
Applying to synthetic probe posteriors and averaging yields
\[
     I(U^*;Z\mid\hbox{endpoints})
      \le \frac1{h+1}I(U^*;X\mid\hbox{endpoints}).          \tag{11}
\]
This indeed controls the earlier-lid charge for the Gaussian
whole-slice comparison, with no bad chart. It uses the fixed
adjacent output and involves no lateral boundary. It does
not prove a bound for lateral pins or for the Wilson channel.

A counterexample shows why one cannot discard the context
charge from the general entropy argument. Let a fair latent
sign Z select a product Gaussian law for m coordinates X,
each independent of variance one and common mean Z d,
with fixed d>0. Every conditional product law has entropy
constant one and there is no bad-chart cost. Let U* be a
second draw of the sign from its posterior conditional on
X, independently of Z given X. Then U* is fair and the
optimal estimator sign(sum X_e) has error tending to zero
as m -> infinity (Gaussian tail, mean md and variance m).
Since (X,U*) has the same law as (X,Z), the same estimator
predicts U* accurately. Hence Pr(U* != Z) tends to zero by
a union bound. The binary entropy bounds give both
I(U*;X) -> log 2 and I(U*;Z) -> log 2. The conditional
entropy available within these uniformly good product
laws tends to zero. Thus a prior mixture can saturate R
even when its conditional entropy constants are ideal.
The synthetic probe satisfies the precise conditional
independence required in (1). This is a general probabilistic
obstruction to free context removal, not a Wilson example.

## Not done / not checked

No measurement or hardware use. Equations (7)–(9) leave
an unacceptable cutoff scale at increasing slab depth and
a potential volume penalty. Neither the Wilson analogue of
(11) for the transported lid, nor a relative comparison for
the lateral halo, is proved. A direct score-weighted bound
for the bad-context term in (3) is open. No physical
lower bound on L_i/E_i or mass-gap conclusion follows.

The earlier-boundary and spatial-entropy gate (5), together
with a geometry-aware global-to-regional comparison and the
score-weighted local return of CS, is the precise conditional
target. The exact disintegration and reduced transported-context
specification permit independent checks of those inputs
without an earlier-boundary reset or hidden conditioning on
the actual probe.

Paper checks: CL Sections 1–3 and CN's final scope paragraph
were displayed with git show at the CS ancestor, and CS
(1)–(12) read at amended pin 70f3a6ad9. No new data or model
calls were made.
