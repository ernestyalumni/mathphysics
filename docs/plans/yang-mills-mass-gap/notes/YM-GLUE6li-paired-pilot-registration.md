# GLUE6li. Prospective paired-shell throughput and variance pilot

This is a separate, substantially smaller staged design than
the 12-pin study described in 374c3bf3c. Its purpose is to
decide whether a useful native annealed-odds diagnostic is
feasible, given the exact uniform-mask obstruction already
available. It is not itself a measurement of the GLUE6j
moment criterion. No acquisition is dispatched by this
registration. The source producer and independent reader
must be frozen and reviewed before a physical run.

## 1. Exact paired marginal construction

Keep the same isolated s=2 mask, all 80 free links C+I,
same stationary-target common pins z, and the same fixed
shell pair: observed y0 and y1 differing only by the
central negative of V=U_x(h+t). Retain the full source
action. Do not replace the source by the fixed-source
GLUE6h row. Use the predeclared quaternion observable
F_z=D P_z^(-1) from 374c3bf3c with the common pinned
negative-u path P_z; its scalar component is also reported.

For each independent replica pair, start the two masked
free fields identically (both identity or both the same
fresh pointwise IID Haar field), and use the previously
validated GLUE6r maximal single-link coupling
388c9debb, with its normalized log density ratio and
scaled residual envelope. If the two conditional fields
coincide, share their draw. Each conditional marginal
remains exactly the ordinary finite-temperature vMF
target at the mathematical level. Different pairs use
independent Philox streams. Their values at finite
sweep count are not guaranteed equilibrium samples.
A cap-hit or norm/envelope failure invalidates the
cell and stops the group, without discarding a pair
or silently changing its marginal rule.

For the two population row means m0,m1, define
delta=m0-m1. The same exact unit-vector lower bound holds,

    q(z) >= |delta|^2 / 4.

The paired endpoint difference G=F_z(C0)-F_z(C1)
is a bounded real four-vector with E[G]=delta when
both marginal endpoints have their true row laws.
Use its within-pair covariance for the mean SE; common
draws may reduce variance, but that is a prediction,
not a guaranteed benefit. Report the covariance-trace
ratio of the paired SE squared to the sum of the two
row SE squared as an explicit throughput/variance
planning diagnostic.

## 2. Stage A: no stationary-pin acquisition

First, independently freeze and validate the producer
geometry (80 free, 48 shell, 5056 common pins, 248 active
plaquettes) and the primary/independent reducers. Run
only the following prospective manufactured controls
and timing probes under a fresh CPU/GPU claim.

- Synthetic beta0 case: identity common pins, identity
  y0 and negative V in y1. 64 pairs (32 cold and 32
  shared-Haar starts), 200 sweeps. All paired row
  differences must be exactly zero at every saved
  endpoint because the conditional fields always
  coincide. Both population reference rows are Haar;
  report empirical quaternion marginals as a control.
- Benchmark synthetic timing case: use the explicitly
  feasible four negative common pins of GLUE6l and all
  others identity. Same shell pair, beta=2.3898,
  64 pairs (32+32), 200 sweeps. This is intended for
  timing and preliminary variance behavior only.
  The analytic GLUE6l lower bound uses a different
  shell prior, so no numerical equality to that bound
  is predicted for this two-pattern case.
- A distinct outer throughput probe on the 16^4
  lattice, identity start, exactly ten rounds at beta
  2.3898 (one HB + three OR per round). Retain only
  timing/plaquette/resource receipt; do not use its
  fields as stationary pins.

Fresh proposed streams: beta0 local seed7326061000,
synthetic timing seed7326061001, outer timing seed
7326061002. Confirm registry uniqueness at producer
freeze. Cap60s for each timing probe/control, one
desk RTX3060, nice19, no laptop. Independent reader
must verify the exact beta0 coupling and schema
before any later physical stage. All timing logs
and partial failures preserved.

If t_outer is the measured time of the ten full
outer rounds and t_inner the measured benchmark
time of the 64-pair/200-sweep probe, the prospective
four-pin Stage B projects

    T_plan = 2*(108*t_outer + 8*t_inner).

The factors 108 and 8 reflect the exact Stage B
work counts; factor two is a conservative overhead
reserve. Require T_plan <=240 s under the separately
registered 300 s hard group cap. Both probes must
exit0, all geometry/sampler controls pass, and
device/host footprint fit. Otherwise stop without
stationary-pin acquisition. Do not change count,
cap or hardware in the same packet.

## 3. Stage B: four-pin paired variance pilot, only if dispatched

Use the ordinary 16^4 stationary-target outer simulation
of the design, with independent cold and Haar chains.
Each runs 500 rounds of one HB and three OR, then
save at rounds 500 and 540 (after forty additional
rounds). Select only the fixed geometric origin of
each sample. Two pins per chain, four z total,
without any data-dependent selection.

Use separate fresh outer seeds7326061100 and 7326061101.
For case i=0..3 in chain-major/round order use paired
inner seed7326061200+i. 128 independent pairs per z
(64 cold, numbered 0..63, and 64 shared-Haar,
numbered 64..127), 200 pure heatbath sweeps. Record
each pair at sweeps 100 and 200. The full local work
is 4*128*80*200 = 8,192,000 paired link events,
equivalent to 16,384,000 individual conditional
marginal updates before rejection overhead. The two
outer chains total 1080 rounds on 262144 links.
These four exterior configurations are exploratory
finite-warm-up samples, not certified independent
draws from the Wilson stationary law.

A concrete dispatch requires exact producer/source
and independent reducer pins, Stage A gate and timing
receipt, fresh ym-mon and STATUS claim/release, a
single desktop RTX3060 and 300s total wall cap for
Stage B. Stop on failure or cap, preserve partial
data, no retry or additional pin selection in this
packet. Bound host RSS prospectively below 256 MiB
and all explicit device allocations below 512 MiB
with compact one-case batching. These requirements
are feasible at the stated geometry but unmeasured.

No Stage B is run simply because this table is written.

## 4. Frozen raw and endpoint-reduction schema

For whichever producer is implemented, the Stage B
directory must contain the following complete files,
with an atomic manifest only after success.

- pins.csv header
  case,kind,t,x,u,v,dir,q0,q1,q2,q3.
  Kinds z (all 5056 fixed common pin links) and shell0
  (all 48 observed separator links). Case 0..3, each
  kind in lex site/direction order, all four unit
  quaternion components. The second shell pattern is
  exactly shell0 except the V link sign; its value is
  derived, not chosen by the reducer.
- endpoints.csv header
  case,start,pair,sweep,d000,d001,d002,d003,d100,d101,d102,d103.
  Here d0 and d1 are the two D quaternions before
  multiplication by the inverse common pinned frame.
  Use case-major, pair-major, sweep order; start
  cold or haar as fixed above. Every pair has both
  sweep100 and sweep200 endpoints. No row-only
  unpaired output or omission.
- manifest.json schema GLUE6LI-paired-pilot-v1:
  beta string "2.3898", cases=4, pairs=128,
  checkpoints=[100,200], mode="scaled-maximal",
  outer array [{"chain":0,"round":500,"seed":7326061100},
  {"chain":0,"round":540,"seed":7326061100},
  {"chain":1,"round":500,"seed":7326061101},
  {"chain":1,"round":540,"seed":7326061101}],
  inner_seeds=[7326061200,...,7326061203],
  exact geometry/source/library SHA-256, sha256 object
  containing the two raw CSV seals, status="complete",
  and producer_checks exactly
  {fixed_pins_unchanged:true,norms_passed:true,
  rejection_cap_hits:0,envelope_failures:0}.
  All execution logs and outer plaquette trajectories
  are retained separately with their own seals.

The primary Stage B endpoint reader reduce_paired_pilot.py checks the exact input
manifest, pin keys and cardinalities, endpoint coverage,
seeds, quaternion norms and native group convention.
It reconstructs F_z from the common pins and both D
quaternions. The independently authored reader must
verify the same raw schema and geometry before Stage B
and reduce all rows after they seal. Cross-family local
reduction is particularly useful for the paired endpoint
statistics. The primary reader is not a producer or an
independent equilibrium certificate.

## 5. Prospective reduction and continuation decision

For each start group (64 independent pairs), record both
row mean vectors and their paired differences at sweeps
100 and 200. Use paired per-replica checkpoint differences
for the change from 100 to 200, and compare cold and
shared-Haar groups using independent-group standard
errors. Flag a case unresolved if any row vector or the
paired difference vector changes by more than four
aggregate coordinate SEs across checkpoints or across
final start groups. This is a finite-time mixing screen,
not a rigorous mixing bound.

For cases passing the screen, average the two
equal-size final start-group paired difference means.
For each coordinate the variance of this mean is
one quarter of the sum of the two within-start
variance-of-mean estimates (independent pairs).
Let S_delta be the square root of the sum over four
components. The descriptive primary lower proxy is

    ell_i = (max(0, |delta_hat|-3*S_delta))^2/4.

Use the exact population denominator bound from (2).
For unresolved mixing cases assign ell_i=0 in the
full case summary, preserve all raw data and explain
the failure. Report the ordinary sample plug-in
variance ratio and independent-row SE comparison.
The exploratory four-case summary
((sum ell_i^81)/4)^(1/81) is NOT a proved moment
bound. Mark a positive screen only if this exceeds
1/79 and both outer chains contribute at least one
individual ell_i>1/79. Otherwise unresolved. Finite
outer warm-up, sequential correlation, finite-time
inner bias, and the absence of statistical coverage for
the SE convention all remain relevant.

For planning only, put d0=2/sqrt(79). A passed case
with |delta_hat|>d0 has projected pair requirement

    N_req = 128 * [3*S_delta/(0.8*(|delta_hat|-d0))]^2,

round upward to the next multiple of 64, with minimum
128. The factor 0.8 leaves slack in the estimated
mean-difference margin. If the point mean difference
does not clear d0 or the mixing screen fails, mark
the requirement unavailable. The usual sample-size
scaling is a prediction, not a guarantee of a new
result. A larger independent 12-pin study is worth
considering only if Stage A timing passed and there
is at least one passed case in EACH outer chain with
N_req<=512 and a projected feasible cost under a
fresh prospective cap. The decision uses no raw
results beyond the fixed pilot. If such a study is
selected it needs fresh pin samples, separate seeds,
new registration, independent reader and PI
dispatch. Do not pool the four pilot z with it.
A negative or unresolved pilot cannot establish an
upper bound on q or the annealed criterion.

No execution has occurred for this packet. The prior
uniform two-site obstruction is already analytic; this
staged pilot concerns only the distinct typical-pin
discrimination and may be declined without affecting
that result.
