# N41F9. Source freeze for the first-prime GPU pilot

## Scope

This source-only addition implements the pair sector design
29d0dc99a35d2bf18097ae6214b5c42d0fedc41d and the primary
preflight registration b810557935fa40e27c26a21165079346dcc0c752.
The independent preflight and rational sample are at
4b18bb63d6a67a02ce7c000c9a4a87534a271cf2, and the independent
full one-prime CPU reader is at e6da284cc99115eb4048ca8944557bbee3529458.
Private inputs and preflight results remain with the PI.
No code was compiled or executed in the source authoring lane.

## Build and exact inputs

Use the unmodified E2d-pinned
`3283e9b17:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N41E2/axis_moments.cu`
and adjacent YM-N41D1/modular_contract.cu. The new CUDA
translation unit includes axis_moments.cu from that checked-out
evidence directory. Build in a separately claimed local
Expansion build directory and record the compiler version,
command, source hashes, and shared-library SHA-256.

    nvcc -std=c++17 -O3 -arch=sm_86 -Xcompiler -fPIC --shared \
        -I E2D_PINNED_EVIDENCE/YM-N41E2 \
        F9_SOURCE/center_pair_sector.cu -o BUILD/libn41f9.so

The one-prime physical CLI is fixed:

    timeout 600s nice -n 19 python3 -B F9_SOURCE/cap2_center_pair_gpu_pilot.py \
        F6_BUNDLE E2C_BUNDLE PREFLIGHT_JSON PREFLIGHT_SHA256 \
        PILOT_PLAN_JSON PILOT_PLAN_SHA256 LIBRARY LIBRARY_SHA256 NEW_OUTPUT_DIRECTORY

Use the complete matched primary arithmetic preflight and
its plan; record the independent arithmetic equality
before this run. The host validates the supplied hashes,
recomputes the registered common budget from its sealed
norms and clearings, verifies actual map and center
denominators and max row norms, and exactly reconstructs
the structural schedule. F6 raw ancestor payloads have
already been sealed by the separate preflight; the pilot
rechecks their signed manifest references and stats.
Actual pilot consumption comprises center-H, center-PH,
their stats, and the five sealed E2c local maps.
The preflight and library hashes are required CLI arguments.
There is no prime override. The first prime of the pair-only
inventory is used once. One desktop RTX3060, 600 s wall cap,
nice 19, explicit device allocation at most 65,921,120 bytes
(and below the registered 512 MiB cap), host RSS recorded.
Fresh ym-mon and STATUS claim/release, no laptop GPU.

## Arithmetic and output

The host uses globally cleared input residues. The linear
reductions are done on the CPU in sparse modular integer
arithmetic, keeping charge-selected structural keys even
if their coefficients cancel or reduce to zero at this prime.
Packed left rows use the fixed sorted support union; right
rows are packed in local charge-sector shape. For each
active sector the device applies the existing modular CSR
axis kernels to the right rows, gathers the opposite-charge
target positions of the left support union, and performs
the existing modular GEMM with TransposeB. The original
right allocation is reused for the gather. The host sums
scaled disjoint sector contributions modulo p and recovers
unscaled values by the inverse of each registered moment
clearing exactly once. It checks all 531 non-R0 means,
imaginary components and ordered transpose equalities.

A complete output directory contains:

- residues.csv, header
  moment,R,left_center_flat,right_center_flat,re,im.
  M first with R=0 and right_center_flat=-1, then Z,U,V,U0,V0
  in moment, even twice-R, left-global-center-flat,
  right-global-center-flat order. Both orientations and
  every exact/modular zero appear.
- residues.bin, the same 480,439 unscaled entries in the
  same order, two little-endian uint32 fields re,im per slot,
  exactly 3,843,512 bytes.
- manifest.json, written after successful output and count
  checks, including both hashes, p and inventory index 0,
  all input/preflight/plan/library digests, transpose and
  mean checks, explicit memory peak, sector call and
  operation counts, elapsed host/sector time and peak RSS
  as reported by Linux getrusage (KiB). External wall time
  and GPU monitor records remain the execution receipt.

Compare every CSV key and both residues with the independently
sealed full one-prime CPU table, the binary against those
same residues, and all 155 exact sparse pair samples
(including their reverse orientations) and 99 R0 means
reduced modulo p. A timeout or failure preserves any output
and stderr/monitor logs, with no completed manifest and
no retry without a separate registration. No dimension
factor R+1 enters these tables. No CRT is performed here.

## Manufactured controls and prospective commands

The original complex toy and all-zero-G variant are
unchanged from design 29d0dc99. In that toy, the E2 seed4
mean at weight zero and seed2 G(1,1) are both exactly zero
by formula. This limits the original M/Z sensitivity.
To exercise these two operations, the third prospective
fixture (toy-nonzero-mean) uses exactly the original toy,
except the weight-zero my numerator is (1,-2) and the
weight-zero G(1,1) numerator is (-2,1), both over 5.
R2 H has no all-zero-charge coordinate in any fixture.
For each fixture the direct oracle enumerates every pair
of original tensor entries with exact Gaussian integer
numerators and explicit rational clearings, independently
of the primary sector/gather layout. It writes all 44
exact rows: 4 M (including 2 verified R2 zeros) and
40 ordered same-R pair entries, with no physical inputs.
The oracle is sealed before running the manufactured GPU
comparison.

    timeout 60s nice -n 19 python3 -B F9_SOURCE/validate_center_pair.py oracle NEW_ORACLE_JSON
    timeout 120s nice -n 19 python3 -B F9_SOURCE/validate_center_pair.py gpu \
        ORACLE_JSON ORACLE_SHA256 LIBRARY LIBRARY_SHA256 NEW_RECEIPT_JSON

The GPU control prime is fixed at 2147483647. Each expected
fraction is compared after multiplication by its exact
known moment clearing. The controls require equality of
all 132 entries across the three fixtures; Z,V,V0 vanish
in the zero-G variant; R0 M and Z are actually exercised
in the supplemental variant; an empty sector is skipped;
same-charge target pairing differs in V; a one-dimensional
complex control distinguishes the bilinear transpose from
the conjugate product. Composite prime, zero dimension,
out-of-range gather, one-byte cap and null map return
invalid-input status 2. The all-zero Gram CSR path is
also exercised directly in the synthetic sector calls.
No tolerance or input-dependent exclusion.

The separate independent cap-one F4r exact reference
control and physical exact sparse sample remain prerequisites
from the design; they need their own local dispatch and
sealed receipt. The physical pilot source supports only
the registered cap-two F6 schema. No private file or
physical pair result is required for the manufactured controls.

## Prospective extension for combined reduced/Fourier primes

The pilot CLI and source remain single-prime. A separate
production driver must require a sealed combined reduced/
Fourier inventory, tied to this source and the pair preflight
and plan hashes, the frozen F7c combined clearings/bounds
and projection-map seal. The driver must independently
validate the actual pair-only clearings and signed D,B against
the pair preflight, the reduced and Fourier sufficient
integer-spool bounds against their frozen derivation, the
prime product against every required signed bound, and each
prime for primality, uniqueness, deterministic ordering
and coprimality to every input and projection denominator.
No hard-coded prime count or values, no value-selected
primes. Whether the original pair-only prime is admissible
for all F7c denominators must be checked, so pilot reuse
requires exact membership and source/input seals. Use the
same sector arithmetic per admissible prime and preserve
the unscaled raw residue table privately before downstream
projection. CRT reconstruction is a separately registered
and bounded stripe stage. No combined driver or full
inventory run is authorized by this source freeze.
