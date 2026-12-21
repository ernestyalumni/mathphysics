# F8 affine Gram primary source freeze amendment

Implements the bounded F8 cap-one design. No physical coefficients,
candidate values or solver output read before source freeze. Use
system NumPy/SciPy (/usr/bin/python3) with PYTHONNOUSERSITE=1
because the previous user-site import was incompatible, and set
OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1, MKL_NUM_THREADS=1.
No run until independent exact verifier freeze and PI dispatch.
The 300 s / 512 MiB overall caps remain authoritative.

Four input hashes hardcoded from prior receipts: F7 pair-to-fourier
map, F4 inverse, F4 reduced mean and pairs. Complete six moment
Fourier serialization must reproduce established F2/F4r SHA. The
seven directed targets are formed by F7 projection of the two
shifted mean squares and prior moments. F4 inverse determines G_R
using cap-one Peter-Weyl raw norms; every Gram column's constant
coefficient must match the exact Haar trace formula. Exact
rational RREF is computed on the unscaled map, equivalent pivots
under positive normalization, with complete row transformation
check. All targets must lie in the exact affine image.

The synthetic target is L(I); a known strict identity Gram is
perturbed in one free coordinate and exactly repaired with all
99 equalities and strict PD. Both the odd-center sign mutation
and F7 odd-orientation column are checked. Search the synthetic
target in the same bounded LP procedure. If the heuristic fails,
retain its unresolved diagnostic and supply the independently
checkable directly repaired identity as the synthetic certificate.
A synthetic success of this direct fallback does not count as a
successful heuristic LP search for any of the seven targets.

Candidate JSON has tests list of seven registered targets plus
synthetic identity target. Each record contains target, bound
(fraction string), decision CERTIFIED or UNRESOLVED, blocks
(null if unresolved or four records in even twice-color order
0,2,4,6). Every block has integer R and upper, a complete lex
upper triangle including zero entries. Entries are [i,j,num,den],
local zero-based indices within lex center keys and canonical
decimal integer strings (positive denominator). Solver metadata
is not evidence. Every CERTIFIED candidate has all exact
equalities and strict rational PD; a negative target certification
is a failure. Nonpositive integral precheck is recorded unresolved
with no strict search. No LP-derived infeasibility claim.

Independent verifier reconstructs targets and signed map from
separate exact logic and sealed F2 Fourier / F4 mean / F7 map,
then verifies complete rational equality, all strict PD pivots
and negative controls. No primary solver or repair module use.

    /usr/bin/python3 -B F8-affine-gram-scout.py --pair-map SEALED_F7_MAP --inverse SEALED_F4_INVERSE --mean SEALED_MEAN --pairs SEALED_PAIRS --output-dir NEW_DIRECTORY

Output directory must be new. Progress JSONL flushed as targets
finish; final candidates.json exclusively created after all
eight target searches. Preserve partial outputs and logs if
interrupted. Per-target histories include LP status, cuts, margin,
block minimum eigenvalues. Registered 12 LP iterations per
target, 1.5 s per-LP timeout, 10^-6 / 10^-9 / 10^-12 / 10^-15
exact free rounding grids unchanged. Fresh monitor/claim/release,
one niced desktop CPU. No retry or higher cap without prospective
amendment; no GPU, physical acquisition or claim about continuum.
