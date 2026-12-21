# YM-N41F9. Pair-only arithmetic preflight and prospective one-prime pilot

## Scope and dependencies

The charge-sector CUDA/host design is the preserved source
29d0dc99a35d2bf18097ae6214b5c42d0fedc41d (N41F8-design
lane). The implementation/preflight lane is labeled F9 to
avoid the unrelated invariant SOS F8 packet. F6's complete
center source and exact input seal are in
4ed0dd8c5; the independent pair-only preflight/sample
source is 4b18bb63d, and the independent CPU one-prime pilot
core is separately frozen at e6da284cc. The independent
branches are coordinated by the PI. No matrix or private
bundle has been opened or reader executed.

This registration freezes the primary **host-only** arithmetic
preflight source and eventual first-prime pilot interface.
The CUDA execution source, synthetic oracle and individual
pilot execution dispatch remain separate gates. The
independent sparse sample reader may compute its predeclared
exact means and sample under its own registered dispatch.

## Host-only preflight input and output

Input F6 manifest SHA
c4edd5f2268f5440b949300bf4e30dc10720c27903fc6770344327acec157e29
and E2c manifest SHA
eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4.
Use only E2c's five local maps and manifest (not its scalar
physical H/PH payload). Compare F6/E2c exact coefficient
list, grid20 convention, basis, dimensions and compact
labels. Both seals bind the previously verified higher-grid
reference. Verify all F6 block/map hashes, row counts and
stats, per-entry real reduced rational format, raw-zero and
center charge support, original spin labels, and local map
charge/symmetry constraints. The primary preflight source
re-enumerates the label sets and verifies the 31 upper
sample keys purely from those labels.

Stream center rows to calculate global input denominator
LCMs and maximum row component L1 norms; calculate the
exact column-sum norms of the local Grams and max
mean-row norms. Use the six clearing and rational-range
products of the frozen design and independent registration,
D=lcm(clearings), B=ceil(D max bound), first descending
admissible odd 31-bit primes with product strictly greater
than 2B. The primary uses trial division; the independent
uses its separate sieve-based check. No primary moment
evaluation (including linear mean) is performed in this
arithmetic preflight.

CPU-only, nice 19, 300 s wall cap, 512 MiB address-space
cap, fresh ym-mon and local claim/release. Exact CLI after
PI dispatch:

    timeout 300s nice -n 19 python3 -B cap2_center_pair_preflight.py F6_BUNDLE E2C_BUNDLE NEW_OUTPUT_DIRECTORY

Write preflight.json using the independent common keys:
input_denominators, input_denominator_lcm, scalar_clearings,
scalar_lcm_clearing, raw_component_bounds, row_component_norms,
scaled_component_bound, primes, prime_product,
strict_crt_margin, F6_manifest_sha256, E2c_manifest_sha256,
charge_support_counts, sample_pairs_per_R, mean_rows,
sample_pair_rows. All exact numbers represented by reduced
rational/canonical integer strings, except prime/support/count
fields. The last two count fields are the dimensions
expected by the primary; actual sample/mean values are
independently evaluated under its separate source. Require
exact equality of every common field, not just prime count.

Write pilot-plan.json separately with the deterministic
first prime of the complete frozen inventory, each R/charge
sector's active right/left row list and sorted left support
union in global output-flat keys, sector dimension, local
axis nnz and conservative operation counts, structural-zero
skip flags, exact sample upper keys by even R, number of
logical entries and bytes per prime. Supports for mean-
reduced rows are structural reachability through nonzero
mean factors, possibly including exact cancellation zeros;
there is no residue-dependent pruning. The preflight
per-sector axis/GEMM work accounts for transformed right
sector and compact left union. It is a conservative
pair-stage work schedule, exclusive of preliminary
linear reductions and packing. The spectral-sector
maximum explicit device estimate is 65,921,120 bytes;
the limit is 512 MiB. The actual CUDA source must account
for all buffers, cap and memory explicitly before launch.

Separate input/output directories, atomic complete receipt
only on success. Keep failures and no read of independent
pair values by primary preflight. This stage writes no
mean or pair result. No source execution before dispatch.

## Prospective pilot

After independent matching preflight, completed exact
sparse sample/mean reader, new bounded synthetic/cap-one
controls and separately frozen CUDA/CPU modular sources,
run exactly the first prime of the matched inventory.
Do not choose p on observed pair values or throughput.
The binary raw-output order and shape are the design:
99 R0 mean slots then 5*96068 full same-R pair entries
(including diagonal/offdiagonal both orientations and all
zeros), 480439 canonical real/imaginary residue records.
Validate all 531 non-R0 mean residues are zero, and compare
the unscaled residues including both orientations of every
pair, all output shape/hash/metadata, and all 155 exact
independent sample entries reduced at this prime,
plus 99 means. Seal outputs before comparing.

Proposed pilot limit one desktop RTX3060 invocation,
nice-19 host, 600 s wall cap, 512 MiB explicit device cap,
host RSS monitored. The independently authored CPU
modular reader uses its own predeclared time/memory
budget. Record throughput, explicit bytes, RSS and
actual sector work. A failure or timeout preserves
partial logs; no silent retry or narrowed comparison.
Use fresh ym-mon, STATUS claim/release, local Expansion
storage. No laptop GPU. No new field acquisition.

Only if the complete one-prime match, exact sample
and structural checks pass, the PI may separately
register the full frozen inventory and signed CRT.
Whether all-prime independent CPU verification is
feasible is a separate pilot-based resource decision.
No F7, continuum or physical signed-domain claim
arises from this arithmetic preflight or initial pilot.
