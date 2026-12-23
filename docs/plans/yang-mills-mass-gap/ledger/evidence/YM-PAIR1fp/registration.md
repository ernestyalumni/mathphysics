# PAIR1fp prospective auxiliary fork implementation and staged gates

Paper c27758dd6, review 51268363b, improved sampler design 530ad6d59.
Source-only registration; no physical run is authorized by this pin.
The early normalized real plaquette is an auxiliary test, distinct
from the CL density-ratio score.

## Geometry, fixed paths and implementation

Periodic (8,4,4,4) time-first torus, 512 sites, 2048 positive
links. Site ID lexicographic (t,x1,x2,x3), link ID=4*site+direction.
Pin spatial links at t=0 (C) and additionally t=3 (Z) for S.
S free mask: temporal t=0,1,2 and spatial t=1,2 (576 links).
C free mask: all temporal and spatial except t=0 (1856).
The early test is the real (1,2) plaquette at (2,0,0,0), native
GLUE3 negative-cross convention. H frees direction-1 links
with even spatial tails at t=3,4,5, 32 independent columns,
all temporal links pinned. Build each mask in direction then
four-dimensional parity stages, full wrapped ordered staples;
validate no same-stage interactions and S's dependency only
on its free links and endpoint spatial slices.

Per root, ten roles in order:
S_eq0,S_eq1,S_reset00,S_reset01,S_reset10,S_reset11,
C_eq0,C_eq1,C_reset0,C_reset1. S_eq copies observed bridge
and C/Z0 pins, S_reset00,01 pins only C/Z0, S_reset10,11
pins only C/Z1, with identity on every free link. Z1 uses
independent H redraw for selected time-three links.
Irrelevant links outside the bridge and its endpoint slices
are identity. C_eq starts observed whole ring, C_reset
pins only C, all other links identity. Verify every frozen
link after each sweep. No over-relaxation, flow or coupled
common seed between replicas.

Reuse original GLUE6r coupling.cu (4b56583dc) single-tilt,
native path_sum and device/error helpers, and GLUE3
su2_device.cuh at 5ef182ef8, unchanged. SHA-256 respectively
ddfd0492994836dbbce1676e81ea96e3662904581db131564bca6f33728db29c
and fc7156d45ae59b13b176b74103b41563ed0d63fbce58b58cc69e02d1b85e8862.
Build nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false, no fastmath.

H kernel uses normalized binary pin directions with outward
binary64 CUDA arithmetic, positive Z series through K=64
plus directed geometric tail, and range-reduced atanh log
series through degree65 plus directed remainder. Certify
represented middle/endpoint fields within 2^-30 L1 of
actual fields; corrected acceptance (10c),(10d) of 530ad6d59.
Exact H beta parameter enclosed as 11949/5000 or zero.
The represented GLUE6r vmf tilt sampler uses double PRNG
and numerical arithmetic, approximate realization of the
ideal tilt oracle. For outer rejection, compare an independently
generated represented open uniform log against directed log
acceptance intervals, require disjointness. Any overlap,
certificate/norm error or cap failure aborts the whole cell.
No silent clipping or midpoint decisions. At beta0 use
independent Haar for all three draws, acceptance immediate.
Middle cap128, endpoint correction cap8, vmf internal cap4096.
The corrected arithmetic identity applies to normalized
serialized pin/proposal directions, no exact continuum PRNG
or outer-stationarity claim.

## Cells, seeds, staging

Master namespace 7326123400. Add 1000,2000,3000 for haar,
timing,benchmark; synthetic namespace +4000. Cell offsets
+1 outer init,+2 outer sweeps,+10/+11 middle proposal/
acceptance,+12/+13 left proposal/acceptance,+14/+15 right
proposal/acceptance,+100+role inner paths. H counters:
attempt, middle or endpoint link, global root index.
Outer counters: sweep, link, chain or Haar root.
Inner: sweep, link, global root; role-distinct seed.
Synthetic method offsets +100,+200,+300 from +4000.
All namespaces and counters prospective and disjoint.

Haar: beta0, 64 independent Haar roots, bookkeeping
chains0..3 and root0..15, one checkpoint1. Timing:
beta benchmark, four independent outer streams, chains0,1
identity and chains2,3 Haar, 256 thermalization and32
separation sweeps, one root0 per chain, checkpoints16,64.
Benchmark: same configured starts and thermalization/
separation, 16 roots per chain, checkpoints16,64, fixed
same paths across checkpoints. Timing is separate, no
pooling or exposure decision.

After primary and independent reader freezes:
1. CPU compile+geometry and exact algebra gate, 180s/512MiB
   host; independently verify all event and column rows.
2. GPU deterministic arithmetic and exact-target 3-spin
   synthetic tests, each 120s/512MiB.
3. GPU Haar calibration 180s/512MiB.
4. Separate GPU timing 120s/512MiB. Require all gates and
   3*outer_seconds+16*(H_seconds+inner_seconds)+30 <=600.
5. Benchmark only after PI dispatch and independent gates,
   600s/512MiB explicit device cap. Desktop selected GPU only.
Fresh ym-mon, recorded claim/release, no simultaneous unapproved
hardware. No retries, dropped roots or parameter changes after
data without prospective amendment.

## Primary raw contract and independent reduction

Header (checkpoint-major order, then chain, then root):

    cell,chain,root,checkpoint,u,S_eq0,S_eq1,S_reset00,S_reset01,S_reset10,S_reset11,C_eq0,C_eq1,C_reset0,C_reset1,H_middle_attempts,H_middle_max,H_endpoint_attempts,H_endpoint_max,H_vmf_max,H_ambiguous,H_cap_fail,outer_plaquette,H_field_error_max,H_logZ_width_max

All u/fork values normalized real plaquettes [-1,1].
outer_plaquette: mean real plaquette over full torus.
Outer and H counters repeat exactly between checkpoints.
Per root 32 accepted columns, H_middle_attempts 32..4096,
H_middle_max 1..128, H_endpoint_attempts 64..512,
H_endpoint_max 1..8, H_vmf_max 1..4096,
H_ambiguous=H_cap_fail=0 on success, H_field_error_max
finite in [0,2^-30], H_logZ_width_max finite nonnegative.
Haar attempts are exactly 32,1,64,1. Complete CSV ends
with "# END,<data row count>" (without quotes).
Incomplete cell lacks success end. Preserve raw hash,
source/device/timing stderr and geometry hashes.

For each root/checkpoint form in order:
    L_C=(C_eq0-C_eq1)^2/2
    U_C=(u-C_reset0)*(u-C_reset1)
    L_S=(S_eq0-S_eq1)^2/2
    U_S=(u-S_reset00)*(u-S_reset01)
    V_a=(S_reset00-S_reset10)*(S_reset01-S_reset11)/2

Equal root means, unbiased root covariance (N-1 divisor),
four chain means and 16-block delete-one-block SE with
each block four contiguous roots from one chain. Preserve
signed products. Recompute all means and derived values
per delete block. Point estimates:
E_L=max(0,L_C-U_S), E_U=min(1,U_C-L_S),
delta=U_S-L_S, V_L=max(0,sqrt(V_a)-sqrt(delta))^2,
V_U=min(E_U,(sqrt(V_a)+sqrt(delta))^2).
Invalid sqrt/inconsistent interval gives null affected
derived fields. Ratio lower V_L/E_U if E_U>0 and E_L>0
or V_L>0; ratio upper min(1,V_U/E_L) if E_L>0.
Three-SE display: intersect each mean interval with true
expectation ranges L in [0,1], U in [0,4], Va in [0,1];
use opposite endpoints for E, largest delta=U_S_hi-L_S_lo,
lower/upper Va for V. Inconsistent interval null. SE null
for a derived field if any delete-block value undefined.
Timing verifies schema only, no exposure estimate. Benchmark
checkpoint64 PROMISING_AUXILIARY if display E_L>0 and V_L>0,
otherwise UNRESOLVED; no claims of coverage or CL exposure.
Primary and independent reader agreement tolerance
1e-10*max(1,|a|,|b|), exact keys/nulls/flags.

Independent exact mathematical fixture enumeration from paper:
A=1/2,B=1/3,D=1/4,E=1/4,V=1/6; observed-u leak and
same slice mutations, lazy/complete refresh bracket. Haar
component means exact ideal expectations
(1/4,1/4,1/4,1/4,0); fixed coarse simultaneous Hoeffding
calibration radius width*sqrt(log(10000)/128), widths
2,8,2,8,4, under ideal IID assumptions. Retain signed
noise and undefined bounds, no positive Haar ratio expected.

## Geometry and arithmetic fixtures

geometry.csv header mask,stage,target,s0,...,s17. Mask
outer,S,C, stage0..7 and target increasing within stage.
Complete target counts 2048,576,1856. columns.csv header
column,t3,t4,t5,L3,R3,L4,R4; 32 direction1 parity-even
spatial columns ordered by spatial ID; L/R temporal links
at respective t3/t4 edge endpoints.

normalizer.csv header
case,w_num,w_den,Z_lo,Z_hi,logZ_lo,logZ_hi
five rows zero (0/1), small (1/10^12), beta2over4
(142778601/100000000), beta2 (142778601/25000000),
maxw (1296/25), where w=r^2/4. Each interval encloses
the independent positive-series reference.

field.csv header
fixture,B0,B1,B2,B3,field_error,logp_lo,logp_hi,logZ_width,valid,bad_field_rejected,ambiguity_rejected
four ordered fixtures zero,small,cancel,max. Native
I=(1,0,0,0), i=(0,1,0,0), j=(0,0,1,0), k=(0,0,0,1);
y=(1/2,1/2,1/2,1/2) unless specified. Exact benchmark beta.
O3(y)=L3*y*conj(R3), O4(y)=L4*y*conj(R4).
- zero: b3=b5=0,b4=(1/2,-1/4,1/8,0), L3=i,R3=j,
  L4=k,R4=I,y=I.
- small: b3=(2^-40,0,0,0), b5=(0,2^-40,0,0),
  b4=(1/2,1/4,0,0), L3=i,R3=j,L4=k,R4=i.
- cancel: b3=(beta,0,0,0), b5=(0,-beta,0,0), b4=0,
  all rotations I,y=-I.
- max: b3=(5beta,0,0,0), b5=(0,-5beta,0,0),
  b4=(0,0,4beta,0), L3=i,R3=j,L4=k,R4=i.
Independent exact field/acceptance enclosures and field_err
<=2^-30, all flags1. Bad-field mutation increases first
represented proposal component by1/10000. Ambiguity control
uses intentionally overlapping acceptance log intervals.

Three-spin synthetic CSV header
fixture,method,trial,y0,y0sq,dot3,dot5,enddot,mid_attempts,endpoint_attempts,vmf_max,field_error,logZ_width,ambiguous,cap_fail
N=4096 each, order zero/chord,tilted/chord,tilted/direct.
Benchmark beta; rotations L3=i,R3=j,L4=k,R4=i.
Zero fields all zero; tilted b3=(2,1,0,-1/2),
b4=(-1/2,0,1,1/4), b5=(1/4,-3/2,1/2,1).
Observables y0,y0^2,x3 dot O3(y),x5 dot O4^T(y),
(O3^T x3) dot (O4 x5). Zero ideal means
0,1/4,A(beta),A(beta),A(beta)^2, A=(log Z)'.
Compare within width*sqrt(log(10000)/(2N)) widths2,1,2,2,2.
Tilted chord vs independent direct joint rejection compares
mean differences against width*sqrt(log(10000)/N).
Coarse ideal-IID statistical calibration, not exact-law proof.
Direct uses original independent site fields and rejection
(10), with directed comparison, cap2^20 and endpoint_attempts=0.
Chord uses registered middle/endpoint caps, endpoint_attempts>=2.
All relevant failure flags zero. Complete synthetic CSV
has the same success end marker.

Commands from the evidence directory after source freezes:
    ./BIN geometry NEW_GEOMETRY_CSV NEW_COLUMNS_CSV
    ./BIN arithmetic NEW_NORMALIZER_CSV NEW_FIELD_CSV
    ./BIN synthetic NEW_SYNTHETIC_CSV
    ./BIN haar NEW_RAW_CSV
    ./BIN timing NEW_RAW_CSV
    ./BIN benchmark NEW_RAW_CSV

This paper/source registration itself dispatches none of these.

## Source interface completion, before execution

The primary source is pair1fp.cu with directed interval helper
pair1fp_interval.cuh; it includes the two unchanged pinned
dependencies. From repository root the prospective compile is

    nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false -I Rust/lattice-gauge/cuda docs/plans/yang-mills-mass-gap/ledger/evidence/YM-PAIR1fp/pair1fp.cu -o NEW_BINARY

No compile, GPU or arithmetic run was made at source freeze.
All numerical text endpoints use %.17g roundtrip binary64,
so enclosure verification interprets the exact binary value
rather than its decimal spelling. Geometry staple order per
transverse direction increasing is forward three links
(U_nu(x),U_mu(x+nu),U_nu(x+mu)), then backward
(U_nu(x-nu),U_mu(x-nu),U_nu(x-nu+mu)); path multiplication
uses the pinned native daggers. IDs are unsigned positive-link
indices. Synthetic trial indices 0..4095 per fixture and method.

The H sidecar RAW_CSV.hcolumns.csv has header

    cell,chain,root,column,middle_attempts,left_attempts,right_attempts,vmf_max,ambiguous,failed,field_error,logZ_width

root-major, then column0..31. Complete END marker as primary
raw schema. It records every column's attempt counts, including
failure rows before abort. Independently aggregate into raw
root counters: middle sum and max, endpoint combined left+right
sum and max over either side, vmf max, OR failure/ambiguity,
max field error and log width. The raw row summaries must agree
with the separately sealed sidecar at both checkpoints.

The timing stderr keys are outer_seconds=, H_seconds=,
inner_seconds= (each %.9f). Existing failure and tilt maximum
logs are independent diagnostics.

Primary reducer commands:

    python3 -B pair1fp_reduce.py controls NEW_JSON
    python3 -B pair1fp_reduce.py synthetic RAW_CSV SHA NEW_JSON
    python3 -B pair1fp_reduce.py cell RAW_CSV SHA NEW_JSON --hcolumns SIDECAR --hcolumns-sha SHA
    python3 -B pair1fp_reduce.py cell TIMING_CSV SHA NEW_JSON --hcolumns SIDECAR --hcolumns-sha SHA --timing-log TIMING_STDERR

The controls JSON is an object with passed (Boolean) and
values (exact fraction strings). Common mathematical keys A,
B,D,E,V,ratio,leaked_B,leaked_V,same_slice_V,
shared_observed_A,lazy_V_a,lazy_delta,lazy_E_L,lazy_E_U,
complete_E,complete_V and lazy_S_W,L,U,bias (names prefixed
lazy_S_), with corresponding lazy_C_ keys. In general,
because u is H-measurable, the erroneous cross product has
expectation E[u P_H g]=E[ug]=E[g^2]=A. Thus the observed-u
leak always forces the erroneous apparent V to zero.

The synthetic report has raw_sha256,rows,groups (ordered
fixture,method,means and se arrays in five-observable order),
zero_target,zero_radius,zero_pass,tilted_delta (signed
chord minus direct),tilted_radius,tilted_pass,passed.

The cell JSON has cell,raw_sha256,rows,hcolumns_sha256,
checkpoints (in checkpoint order),decision. Each checkpoint
has checkpoint,means,se,covariance (5-by-5 component order),
chain_means (four dictionaries),plugin,plugin_se,
display_3se,decision. The plugin/SE/display dictionaries
all use E_L,E_U,delta,V_L,V_U,ratio_lower,ratio_upper.
Plugin delta keeps its signed unmodified point estimate;
negative delta or Va invalidates the square-root bounds.
Display delta is the largest plausible delta. Inconsistent
E interval gives E_L/E_U null; inconsistent V interval
gives V_L/V_U null. A full-sample or any undefined
delete-block field gives null derivative SE. Haar decision
HAAR_PASS/HAAR_FAIL. Benchmark checkpoint16 UNRESOLVED,
checkpoint64 PROMISING_AUXILIARY or UNRESOLVED by the
registered screen. Timing replaces checkpoints with timing
(outer_seconds,H_seconds,inner_seconds,estimate_seconds,passed)
and decision TIMING_PASS/TIMING_FAIL. All complete reduction
outputs must preserve input hashes and exact decision flags.
Independent reader can use mapped keys for its independent
geometry or arithmetic gate report, with exact logical fields
and directed interval comparisons.

The sidecar gate, source build, exact algebra enumeration,
arithmetic fixtures, synthetic tests, Haar calibration,
independent schema/reducer comparison and timing remain
required before any benchmark dispatch. No source-only
commit is performance or physical evidence.
