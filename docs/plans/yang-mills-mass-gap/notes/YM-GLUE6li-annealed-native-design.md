# GLUE6li. Prospective native diagnostic for the annealed shell-odds input

Design only, following GLUE6j 49c0cffc9, GLUE6l be7fc7425 and
the exact sign/incidence audit ca7d0e9aa. The analytic corner
example already excludes a uniform per-mask q bound at s=2.
It does not decide the conditional moment input (8) of GLUE6j
or its direct path criterion. A small native experiment would
be useful only to distinguish a likely typical-pin obstruction
from a case where this particular shell-pattern pair is weak.

No sampler source has been changed, no output has been
generated and no acquisition is authorized by this design.
If the PI selects the experiment, the actual source, input
geometry, seeds, exact run table, decisions and separately
authored independent reader must be frozen prospectively.

## 1. Exact population quantity for a two-pattern screen

For fixed common pins z let p_0,p_1 be the two normalized
conditional free-source laws (GLUE6j (2)) under two fixed
separator configurations. They include the full source
action H_z. Give these two rows equal prior weights. For
any real observable f of the source with conditional means
m_0,m_1 and variances v_0,v_1, the odds relation of
GLUE6j yields

    q(z) >= (m_0-m_1)^2/[2(v_0+v_1)].

This is the variance of the two conditional means divided
by their average within-row variance. More generally for
a vector f with covariance traces v_i=E|f-m_i|^2, sum the
coordinate inequalities. The exact population bound is

    q(z) >= |m_0-m_1|^2/[2(v_0+v_1)].                      (1)

When f is a unit quaternion, v_i=1-|m_i|^2<=1. Thus the
especially conservative population lower bound is

    q(z) >= |m_0-m_1|^2/4.                                (2)

No direction is fitted from the observed samples. A signal
of length greater than 2/sqrt(79) suffices for (2) to exceed
the threshold of the GLUE6j moment criterion.

For any stationary configuration U, choose the two patterns
deterministically from it and write L(U) for the right side
of (2) (exact row expectations for its chosen pins/patterns).
The fact that y_0 is correlated with the pins does not
invalidate the deterministic bound L(U)<=q(z(U)), since
q is a supremum over all separator pairs for that z.
Under the ordinary Wilson law on a fitting finite torus,

    (E L^81)^(1/81) <= (E q^81)^(1/81)
                   <= sup_omega (E[q^81|B^c=omega])^(1/81).

Thus an exact stationary lower moment above 1/79 would
contradict the sufficient conditional moment bound of
GLUE6j for this mask and volume. A finite numerical study
of approximate stationary samples and finite-time row
histories is a diagnostic of this chain of inequalities,
with no rigorous bound on its true expectation.

## 2. Fixed geometry, pin data and separator patterns

Select only the s=2 isolated free-cell mask verified in
GLUE6l/GLUE6li. In cell coordinates C=0, Y=t-x and all
other 79 cells of the three-cell buffer are pinned.
The C source has all its 64 owned links free. The free
neighbor Y has 48 separator and 16 hidden links, so the
masked conditional update set has 80 links. The full
active action touches exactly 248 plaquettes (192
source-touch and 60 hidden-touch, minus four shared).
All 18 staple references for every updated link must be
built from actual plaquette geometry. No hidden block
is sampled with its source artificially frozen.

For each outer configuration, extract all 5056 common
pin links (79 cells x 64) plus all 48 separator links
using a fixed, translated origin. These values, without
center-sign shaping or selecting favorable configurations,
are the common z and first pattern y_0. The second pattern
y_1 is y_0 with just

    V = U_x(h+t), h=(2,-1,0,0)

replaced by its negative. This is an actual choice of
two group-valued separator arguments. All other
separator data and all common z remain identical.
The swap is frozen before seeing the outer configurations.
There is no search over shell signs, site locations or
response observables.

Let b=(1,0,0,0) and D=U_t(b), the marked free-source link.
The opposite path

    P_z = U_u(b-u)^(-1) U_t(b-u) U_u(b-u+t)

contains three common pinned links (the negative-u
staple path through D's tail/head). Use the fixed source
observable

    F_z(C) = D P_z^(-1), a unit quaternion.

The real coordinate is a gauge-invariant closed
plaquette trace. The other three coordinates give an
open-frame vector test with a common pinned frame.
Under simultaneous gauge changes of the data, F_z
conjugates at b; the four-coordinate mean-difference
norm and covariance trace in (1) are invariant.
The observable is the same for both separator patterns.
It is the sole primary test for (2). One fixed internal
source tx plaquette trace based at (0,0,0,0) may be emitted
as a secondary diagnostic of the free-source dynamics.
Do not choose the test with a larger observed response.

## 3. Reusable native Wilson machinery and masked sampler

The ordinary Wilson CUDA path at immutable GLUE3 pin
5ef182ef8f1d698c0c97d3d4e8203e9f9b183dd2 is suitable
background for outer configurations:

- Rust/lattice-gauge/cuda/su2_update.cu provides
  lg_cuda_init/upload/download/sweep/plaquette using a
  periodic neighbor table and direction x parity classes.
- The same pin's su2_device.cuh contains the native
  quaternion convention and Philox4x32-10 counter streams.
- block_influence.cu's update_links and bi_sweep already
  use compact free-link class ranges and 18 staple IDs per
  updated link, excluding pinned links from every update.
  The tangent machinery is unnecessary for this task.

For a new isolated evidence-only masked driver, reuse the
exact quaternion/Philox primitives and the compact class
geometry. Use the bounded vMF implementation and
Haar-envelope small-concentration branch already frozen
and locally validated in GLUE6r 4b56583dc87aa09eed7edb56a6f97a54ee3cf731
(coupling.cu), with the same no-FMA double convention.
The GLUE3 engine uses a tiny-tilt numerical Haar shortcut;
the GLUE6r target sampler avoids that and reports failure
rather than silently substituting a draw when a rejection
cap is exceeded. The masked driver requires only one
conditional per link (no paired coupling). The existing
NA1rv CUDA fork source 248f1046601c1cfed0add0d27007c8731ba4a2ed
provides a separate precedent for independent batched
conditional replicas; its geometric cube restriction
must be replaced by this exact C union I mask.

One sweep updates all 80 free links in the fixed
direction-major parity order and all 18 staples for
each link are included. The Wilson conditional is
unchanged by the geometry truncation, because no
plaquette touching a free link is excluded. Every
other link read by a staple is a constant from z
or its assigned y. Same-class links never share a
plaquette. Counter streams must be distinct for every
outer seed, configuration, row, replica, sweep and
updated link. Pinned values must be verified unchanged
and norm/failure flags checked before publication.

The compact state union has at most
80+18*80=1520 link records, even with no sharing of
references. With 512 replicas for each of the two
rows, a whole stationary-pin case fits in less than
50 MB of double-quaternion fields if the conservative
full compact state is copied into every replica. The
actual union is smaller. Use per-pin-case batching,
bound all auxiliary allocations before launch, and
never hold full outer fields for multiple cases.
The explicitly registered device cap can be 512 MiB.
For the outer 16^4 lattice the basic double-quaternion
field is 8,388,608 bytes and the geometry tables small.

## 4. One proposed prospective run table

This is a candidate design, subject to PI selection and
independent source freeze. No automatic data acquisition
follows from it. The following sizes preserve feasible
wall-time and a meaningful endpoint uncertainty:

- beta=2.3898, one periodic 16^4 site lattice for outer
  sampling (eight coarse cells per direction), same
  fixed geometry origin for all configurations. Two
  independent stationary-target Markov chains initialized
  cold and Haar. Each chain runs 500 thermalization rounds
  (one heatbath sweep plus three over-relaxation sweeps per
  round, as in GLUE3), and saves the pins/shell at rounds
  500,540,580,620,660,700. Total 12 exterior cases.
  Record every saved plaquette and summary of the outer
  trajectory. The samples target stationarity but finite
  warm-up does not establish exact equilibrium.
- For each of the 12 z and each of the two fixed shell
  patterns, simulate 512 independent conditional replicas
  (256 identity-initialized free fields, 256 Haar-initialized
  free fields). Common pins are identical for both rows.
  Update C union I for 400 pure heatbath sweeps, record
  each replica at sweeps 200 and 400. No over-relaxation
  is necessary for this smaller masked kernel.
- A distinct manufactured beta=0 case with identity pins
  and the same separator flip, same two row starts and
  counts, checks both output rows and basic source
  observables against their Haar expectations. Existing
  GLUE6r local manufactured vMF controls remain prior
  independent controls of the same sampler. Geometry,
  full active plaquette coverage, fixed-pin and norm
  checks must pass before any physical acquisition.

The proposed outer seed pair is 7326060800/1. Inner
physical case-row seeds are 7326060900+2i+j for the
outer index i=0..11 in chain-major/round order and
row j=0,1. Use replica indices 0..511, first half
cold, second half Haar, distinct stages/sweeps. The
proposed manufactured row seeds are 7326060924/5.
These must be checked against the live registry when
a concrete registration is selected. No post-data
sample count, shell substitution or seed extension.

The conditional workload is 12*2*512*80*400 =
393,216,000 single-link updates, plus 32,768,000
for the manufactured zero-coupling case. The outer
work is 2*700 rounds on 262,144 links, including
367,001,600 heatbath updates and three times as many
over-relaxation updates. The prior small GLUE6r kernels
processed millions of link updates in subsecond cells,
but this multi-replica driver and full outer sweeps
have not been timed. A prospective hard cap can be
300 s for the outer group and 300 s for the conditional
group (stop on cap, preserve partial data; no retry or
sample-size change in the same packet). One desktop
RTX3060, fresh ym-mon and STATUS claims/releases,
nice19, bounded per-case device allocation. No laptop
GPU, no run until independent geometry/source checks
and the PI's registered concrete decision.

## 5. Independent endpoint reduction and limitations

Raw outer receipt contains configuration id, chain id,
seed, round, plaquette diagnostics, full requested z and
y_0 indexed links and quaternions (both shell patterns
derived deterministically from those), geometry hash,
source/library hashes and all failed-attempt logs.
Store the common pins only once per configuration.
Raw conditional endpoint rows contain

    config, row, start, replica, sweep, D0,D1,D2,D3

and the four quaternion links of the secondary fixed
source plaquette, along with cell/run metadata and
norm/status checks. Separate manifest binds all input
and output hashes, exact cell table, coverage, batch
sizes and seed streams. The independently authored
reducer reconstructs P_z and F_z from quaternion data
using the frozen native group convention, verifies
all geometry/label/order/canonicality and row coverage,
and computes both scalar and four-vector summaries.

For each row and each start group separately, use
sample means and independent-replica coordinate SEs.
The checkpoints for a given replica are correlated;
for the change from 200 to 400 use paired per-replica
vector differences to estimate its coordinate SE.
Flag a conditional row unresolved if either start
group has a checkpoint mean shift exceeding four
aggregate coordinate SEs, or the two final start-group
means differ by more than four combined coordinate SEs.
An aggregate SE is the square root of the sum of the
four coordinate variance-of-mean estimates. This
describes a warm-up consistency screen, not an
equilibrium mixing theorem. The exact beta0 mean
and row-equality checks must pass using the analogous
four-aggregate-SE criterion.

For a case where both rows pass, average the two
equal-size final start-group means and use the exact
independent-group SE combination. Write the measured
mean difference as delta_hat. The conservative
descriptive population-lower-bound proxy is

    ell_i = (max(0, |delta_hat|-3*S_delta))^2/4,

where S_delta is the aggregate combined independent
row SE. It uses the deterministic denominator bound
in (2), avoiding a small empirical variance
denominator. Also report the ordinary sample plug-in
version of (1), the full component means, the
start/checkpoint diagnostics and all secondary
observable summaries. None may tune the test or
replace the primary result.

For unresolved conditional cases set ell_i=0 in the
full twelve-case summary, retain all raw data and
report the reason. Do not drop a difficult
configuration. The prospective empirical screen is

    L_hat = [(sum_i ell_i^81)/12]^(1/81).

Call the diagnostic positive only if this exceeds
1/79 and each of the two outer chains contributes
at least one case with ell_i>1/79. Otherwise report
the screen as unresolved, including every observed
individual exceedance. If the two outer traces show
material disagreement, explicitly flag the outer
stationary-target sampling limitation. No formal
confidence level is attached to the endpoint SE
convention: the histories may be incompletely mixed,
and the outer masks along each chain are correlated.
Finite sample estimates of high moments are especially
sensitive to rare cases. There is no exact stationary
or conditional-exterior expectation obtained by this
pilot.

A positive result would justify designing a stronger
bound or a larger separately registered probability
study for this one finite geometry. It would not by
itself refute the annealed sufficient condition or
a joint path bound. A negative result supplies no
upper bound on q, since only one fixed shell pair
and one fixed source test were tried. The exact
analytic uniform-mask obstruction remains the prior
result. This design is worthwhile only if the PI
wants empirical discrimination for the annealed input
rather than another uniform worst-case obstruction.
