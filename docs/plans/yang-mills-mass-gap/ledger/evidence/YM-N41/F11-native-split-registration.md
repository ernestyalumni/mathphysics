# F11 exact native paired midpoint acceleration and witness-search timing

Separate worktree from the active chart driver. No physical array
or active chart values read to implement the following acceleration.
This does not change any threshold, positive-root claim, independent
certificate schema, or max 64 nodes/depth10/300s/512MiB bounds.

The old F3 de Casteljau formula acts on a degree-n line at fixed
other barycentric indices, with n<=8. Both child controls are
scaled by 2^8. Encode each output row as a sparse integer linear
map on the appropriate group-control positions: left coefficients
binom(k,t)2^(8-k) for 0<=t<=k; right coefficients
binom(n-k,t-k)2^(8-n+k) for k<=t<=n. Every row sum is 256.
Stack left/right rows. Bring that group axis to leading index,
apply the same paired nonnegative sparse integer matrix in
native FLINT via fmpz_addmul_ui, and scatter each child back
to the original layout. Binary wire uses fixed unsigned little-
endian magnitude and explicit sign byte; one extra byte per
output magnitude is sufficient by the row sum bound. Check
bounded dimensions, every row sum, input/output counts and
sign bytes exactly. This is the identical F3 arithmetic
without Python inner loops. Helper receives no files.

Prospective synthetic: deterministic varied signed 240-digit
array of 66,825 controls, compare both complete child arrays
and scale against frozen F3 for all ten edges in the three
groups, then four sequential mixed child choices. Every one
of 14 paired full-array comparisons (1,871,100 coefficients)
must agree, and record the final chain normalized hash.
Separate timing per comparison and external RSS. This is not
a physical value or sign test. Compile existing libflint/gmp
native helper and test under one niced CPU, 120 s wall and
512 MiB for each, fresh monitor/claim/release. Preserve all
failures. Independent pure old-F3 reference and existing
direct leaf verification remain separate checks of future
physical outputs.

Physical CLI on this new branch adds --split-helper and
--split-helper-sha256, --split-kernel native (default only
after synthetic pass) or reference. Keep the earlier root
FLINT helper and its SHA separately. No change to actual
scheduler branch already running. New scheduler script on
this branch uses the new helper for a separately dispatched
batch only, with disjoint fresh output directories.

An optional timing-only change --witness-policy leaves
(default in this optimization), versus the original all
negative-control nodes, delays the exact companion-upper
point evaluations until a visited unresolved terminal
leaf reaches depth/node limit. This preserves all
nonnegative Bernstein acceptances and the definition of
FAIL but may miss a negative witness previously found at an
internal node or unvisited placeholder. Such cases remain
UNRESOLVED, not PASS. Tree and witness schema unchanged.
Both policies are exact where they find a failure. Independent
direct replay need only check the reported leaves/witness,
not reproduce the search order.

Pre-data expectations: all exact synthetic child coefficients
match, native speedup measured rather than assumed. If no speed
gain, keep original reference path. Do not start a physical
rerun/batch until the PI dispatches a fresh isolated schedule
after synthetic verification; preserve prior partial results.
