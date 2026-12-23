# YM-GLUE6r prospective finite-history single-link coupling diagnostic

## Target and scope

Source-only research lane from GLUE6 236776ce2, implementing a
specific coupling of repeated Wilson single-link heatbath histories.
For a fixed initial pair differing at one link, each terminal raw
Hamming cost dominates the cost after optimally gauge-aligning that
output pair. The expected raw cost of this construction is therefore
an upper bound on the quotient Wasserstein distance for THAT start
pair, at the exact-target mathematical level. The measured sample mean
and its sampling uncertainty are diagnostics of that expected cost.
They give neither the supremum over starts nor the infimum over
couplings defining GLUE6's global rho_T. In particular, a larger
sampled cost does not disprove rho_T < 1. No transfer, scaling or
continuum conclusion is inferred from these experiments.

The initial fields are either all identity (cold) or independently
Haar at each retained link (haar). The two copies share the same base
field, with exactly one link of the second replaced by its negative.
Use origin anchor (par,0,0,0), direction mu, par=0 or1. The initial
raw Hamming cost is exactly one; the Haar starts are fresh IID
configurations, not equilibrium Wilson samples. The sampled pairs
are not an optimization over replacement angles, initial stages,
or configurations.

## Exact-target local coupling

Use forward oriented SU(2) quaternion links. The Wilson conditional
has density p_h(u)=exp(h dot u)/Z(|h|) relative to normalized Haar,
where h=beta times the sum of six opposite three-link paths.
The GLUE3 quaternion orientation is retained: for each transverse
nu, the forward path is U_nu(x) U_mu(x+nu) U_nu(x+mu)^dagger,
and the backward path is U_nu(x-nu)^dagger U_mu(x-nu)
U_nu(x-nu+mu). The ordinary four-vector dot product gives
the exponent because scalar trace of U times the path inverse is
their Euclidean dot product.

For concentration a=|h| the Haar normalizer is exactly

    Z(a) = 2 I_1(a)/a = sum_{k>=0}(a*a/4)^k/(k!(k+1)!).

For all registered beta <= 2.5115, a <= 15.069, the code sums terms
k=0..64 in positive double arithmetic. This evaluates the exact
normalizer formula up to finite floating-point roundoff and tiny
series truncation. No beta-linear or approximate Wilson action is
used. The vMF target sampler uses direct Haar when a=0, exact
Haar-envelope acceptance exp(h dot u-a) for 0<a<1, and the
Kennedy–Pendleton construction already used by the Wilson sampler
when a>=1, rotating the aligned draw to h/a. Use double precision,
no FMA, and ordinary finite PRNG/rounding limitations of the numerical
realization. Explicitly normalize the concentrated sampler result.
Every successful updated value has squared norm within 1e-12 of one.

Let p and q be the two normalized conditional densities. The equality
branch is exact when their field vectors are equal, including beta=0.

- maximal: sample X from p, set Y=X with probability min(1,q(X)/p(X)).
  Otherwise independently propose Y from q until accepted with
  probability max(0,1-p(Y)/q(Y)) divided by the valid envelope
  E=1-exp(-2d), d=|h_q-h_p|. The log normalizer's Lipschitz
  constant is at most one, because its gradient is the mean unit
  quaternion, so log(q/p)<=2d. Consequently the acceptance is
  in [0,1] and its scaling by E leaves the residual law unchanged.
  This pre-data improvement from the independent reader avoids
  the unscaled near-equal residual rejection backlog. The common
  subdensity is min(p,q) and the residual has exactly the missing
  q marginal, so the equality probability is 1-TV(p,q) and this
  is a maximal coupling. Equal fields bypass this E=0 branch.
  A numerically violated envelope fails the cell rather than clipping.
- mixture: repeat draws Z from (p+q)/2 (a fair coin between target
  samplers) with shared uniform acceptance thresholds p/(p+q) and
  q/(p+q) until at least one accepts. For the side that accepts,
  retain Z. Independently redraw any losing side from its own
  conditional. Each side then has its original normalized marginal:
  this is the same as allowing its rejection sampler to continue
  from fresh proposal uniforms. Equality probability is the
  integrated common subdensity divided by the integrated union
  subdensity, (1-TV)/(1+TV). The expected proposal count is
  2/(1+TV) <= 2. This practical alternative avoids the rare long
  residual loop of maximal coupling. The improved maximal envelope
  reduces that particular near-equal overhead as well.

Use a normalized log ratio, computed from the field difference and
the difference of the two log normalizers. The maximal residual
uses -expm1(-log(q/p)) and -expm1(-2d); the mixture uses stable
logistic thresholds.
Each local sampling loop has cap4096 (including Haar envelope,
Kennedy–Pendleton and outer coupling). A cap/norm/device failure
invalidates that cell, with nonzero exit and preserved partial output.
There is no substitute draw on a successful path when a cap is hit.
Capped failures are not conditioned away from the sampling report.

Philox4x32-10 dependency from immutable GLUE3 source
5ef182ef8f1d698c0c97d3d4e8203e9f9b183dd2,
Rust/lattice-gauge/cuda/su2_device.cuh, SHA-256
fc7156d45ae59b13b176b74103b41563ed0d63fbce58b58cc69e02d1b85e8862.
Stream key = seed, counter fields = (draw block, stage, stable
geometry link id, independent trial index). Initial draws use
stage0 and update stages use 1..8T. Each node uses a fresh stream.
Local manufactured trials use stage0, link0 and separate seeds.
Batch boundaries do not change stream assignments.

## Geometry and embedding

Stage order in each round is (direction 0 parity 0), (direction 0
parity 1), ..., (direction 3 parity 1), where parity is sum of
anchor coordinates mod2. No plaquette contains two links in a
stage. The stage update order across independent targets is immaterial.

Start with potential mismatch set F_0 consisting of the changed link.
For stage s with active class A_s and symmetric plaquette-neighbor
relation N, define

    F_s = (F_(s-1) outside A_s)
          union {e in A_s : N(e) intersects F_(s-1)}.

This holds because all links outside an update have unchanged values,
and identical local fields produce a common outcome. If an active
old disagreement has identical input staple fields, its old mismatch
is erased. All actual paired history disagreements lie in F_s.

To compute every F_s Hamming count without updating an entire torus,
start at final stage and recursively include the needed F_s links.
For each needed active link include its update and all 18 staple
neighbors as needed pre-stage values; carry inactive links to the
previous stage. Add F_(s-1) at the next recursion. Thus every read
and every measured terminal link has its full backward ancestry
in the deterministic event DAG. The common random initial base
field is generated on the union of links; unneeded events can be
extended with independent common streams on the infinite lattice.
Only retained events and F_s positions determine the sampled
Hamming values. Stale inactive array cells outside the relevant
time-slice closure are never interpreted as full-volume differences.

All geometry coordinates are on Z^4, with no periodic wrapping.
The geometry receipt computes min/max endpoint coordinates and the
least even per-axis period strictly exceeding endpoint span, so that
the entire retained graph is injectively embedded in any compatible
torus meeting or exceeding that extent (coordinate translations
must preserve the selected stage parity). No claim is made about
smaller or wrapping tori. Independent geometry enumeration verifies
the forward and backward sets and every staple path before use.

Exact geometry CLI for T=1 or2 and all eight (mu,par) choices:

    python3 -B geometry.py T MU PAR NEW_GEOMETRY_DIR

geometry.txt uses whitespace tokens:
    GLUE6R1 T mu par n_links root_id
    id x0 x1 x2 x3 dir (ordered link records)
    STAGE t mu par n_events n_forward
    target staple_id[0] ... staple_id[17] (ordered events)
    FORWARD id[0] ... id[n_forward-1]
    ... repeated 8T stages ...
    END

Links/events/forward sets are in lexicographic link order, ids
zero-based. The six staple paths use nu ascending except mu,
forward then backward. geometry.json records counts and exact
embedding extent. Preflight publishes source/geometry hashes and
memory estimate before GPU launch. No geometry generated yet.
Limit 500000 links and 512MiB explicit device memory; if an
intended geometry exceeds either abort that registered cell
before launch for review. The device stores two double-quaternion
fields per trial, event descriptors, per-event counters and
per-trial summaries. Different trials run in bounded batches,
one thread per (trial, update event). Stage synchronization and
same-stage disjoint staple references preserve both conditional
histories. The raw data are small stage summaries, not fields.

## Source and local controls

The research source lives in the evidence directory outside the
prompt-owned product code. Build without changing the existing
Rust/CUDA library or invoking any product generators:

    nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false \
        -I PINNED_GLUE3_CUDA_DIR coupling.cu -o BUILD/glue6r

The following prospective local cells use N=8192 independent draws
per mode and case, in the order listed. Seed 7326060100+i where
i=0..7. Modes maximal then mixture; cases zero, identical, opposite,
unequal within each mode.

    BUILD/glue6r local MODE CASE SEED 8192 NEW_CSV

Fields p,q (including concentration) are zero, both zero;
identical, both (1,0,0,0); opposite, (1,0,0,0) and (-1,0,0,0);
unequal, (0.5,0,0,0) and (0,2,0,0). Exact target first moments
use I_2(a)/I_1(a) along h, zero when a=0. The independently frozen
reader obtains the equality probabilities from normalized-density
overlap integrals and checks both output marginals and equality
against its prospective uncertainty criteria. Identical and zero
must agree on every draw, no residual. All norms and cap checks
must pass. Any failure stops physical dispatch. Local raw CSV:
    mode,case,seed,trial,x0,x1,x2,x3,y0,y1,y2,y3,
    equal,equal_fields,residual_draws,max_attempts,norm_error

The equality flag is actual identical double components. Norm
error is max squared-norm deviation among both sampled outputs.
residual_draws counts q residual proposals in maximal mode,
and one redraw (0 or1) of a losing side in mixture mode.
max_attempts is the maximum single loop attempt count across
heatbath or coupling (not an aggregate number of RNG calls).

## Prospective lattice controls and bounded pilot

Before any physical launch, independent controls, exact geometry
preflight, fixed run table and resource review. The following
ordered cells form the proposed prospective table; no hidden
adaptive choice of starts or T:

- beta0: T1, modes maximal and mixture, starts cold and haar,
  root classes (0,0) and (3,1), N64 per cell. Loop in the order
  just given (mode outermost). Seeds 7326060200+i, i=0..7.
  All updated conditional fields are identical, every update
  common, no residual, all terminal Hamming zero. Stage-zero
  Hamming is one. At each stage before the initial link is
  updated it is the only possible actual mismatch; thereafter
  none. Every retained stage count must match geometry.
- strong-coupling: beta=.02, T1, both modes, both starts and
  both root classes as above, N256 per cell. Seeds 7326060300+i
  i=0..7. Prediction terminal sampled means below one; report
  each mean, independent-trial standard error and count of
  H=0. The independently registered comparison may also use
  the deterministic influence recursion below. No threshold
  retuning.
- strong repeated: beta=.02, T2, mixture, both starts and
  both root classes as above, N128. Seeds 7326060400+i i=0..3.
  Prediction raw terminal cost no greater than T1 in expectation
  for these starts; report the separate sample estimates and
  uncertainty. No pooling.
- physical pilot: beta=2.3898, T1, mixture, starts cold and
  haar, root classes (0,0) and (3,1), N128 each, seeds
  7326060500+i i=0..3. Plus one T2 mixture haar class (3,1),
  N64 seed7326060504, if that geometry and the complete
  predeclared group fit the resource cap (otherwise register
  a separate dispatch before acquisition). Predict no consistent
  empirical contraction across starts for this deliberately
  simple common-history coupling; neither sign is a uniform
  rho_T statement. A maximal physical pilot is not part of
  this initial run; its rare residual loop can cause invalidation.

The deterministic weak-coupling check is M_s(e) <= sum over its
18 prior neighboring mismatch bounds times c when e updates,
and carry the prior value when it does not. A single differing
neighbor changes one path by vector norm at most 2, so the
conditional log-likelihood-ratio range is at most 4 beta,
and its total variation at most tanh(beta). Use c=tanh(beta)
for maximal and c=2*tanh(beta) for mixture (from its equality
formula), with M_0 a delta at the changed link. Sum over F_s
for the resulting expected Hamming upper. This is an analytic
control, independent of finite draws. Compare using an
independently frozen recursion/decision rule, not post-data
adjustment.

Exact lattice CLI after dispatch:

    BUILD/glue6r lattice GEOMETRY MODE START BETA SEED TRIALS BATCH NEW_CSV

Fixed batch 8 unless geometry exceeds the device cap (then that
cell stops before further acquisition; separately registered
smaller batch may be considered). Raw CSV columns:

    beta,mode,start,T,mu,par,seed,trial,stage,hamming,possible,
    updates,equal_fields,common,residual_draws,max_attempts,norm_error

Trial index zero-based, stage 0..8T, trial-major/stage order.
Stage0 has possible=1,hamming=1 and zero update counters.
possible is |F_s|; updates is DAG event count of that stage.
equal_fields,common count actual equality fields and emitted
outcomes; residual_draws sum and max_attempts maximum over
the stage's local coupling calls. Equality count is never
smaller than equal-field count. Trial-level terminal Hamming
is primary; report intermediate stages and all failures.

Each local test invocation cap60s, geometry-only invocation
cap60s, each lattice cell cap120s, combined physical pilot
cap600s. A complete locally registered group must stop on
any failure and preserve all logs/partial raw. The actual
all-group scheduling and tighter limits can be separately
registered prospectively after geometry and control gates.
Desktop RTX3060 only, fresh ym-mon and STATUS claim/release
for each job, nice19, mounted Expansion data/build paths.
No laptop GPU. No master push. No source execution or field
acquisition in this freeze.
