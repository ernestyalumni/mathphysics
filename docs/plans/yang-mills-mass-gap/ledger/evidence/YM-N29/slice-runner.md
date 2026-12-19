# N29A indexed runner

The pilot's metadata-only index was inspected before this runner freeze.
It contains 297 intended cases at J=0 or J=1, including nine lag-positive
J=0 cases with no admissible marked label transition. No vertex array
values have been inspected or contracted. The runner follows the
provided registered ordering and never invents a file for a structural
zero.

    python3 run-slices.py --index INDEX --cpu CPU_BINARY --gpu GPU_BINARY --output RESULT.json

Either binary option can be omitted. When an independent family reader
has supplied frozen results, pass its JSON as

    --reference REFERENCE.json

The reference must contain a list of records with name and value
(either directly or in a results field), for every registered case
in the index, including structural zeros. This merely compares
values and does not certify the identity or provenance of that
reference. A CPU/GPU comparison by the two producer implementations
is explicitly labeled same-family calibration in the output.

The runner validates the registered geometry, periods, modes, face
and lag labels, distinct case filenames, and declared structural zeros.
It records each physical input's SHA-256, validates an attached
expected SHA-256 when supplied, and checks the bytes are unchanged
through execution. A journal next to the output records every case
as it completes. Both reader receipts must agree in graph dimensions
and modular residues, and FP64 values must meet the registered
relative 1e-10 or zero-case absolute 1e-12 allowance.

The J=0 electric and individual marked-lag controls and the
fundamental unit-weight electric ranks are tested per case.
Only after the individual reader comparisons pass does the runner
check the complete small nonzero-cutoff face-orbit fixture and all
other available face equivalences at each lag. It then forms the
summed marked response by the registered multiplicities (2,1,8
for the two-cube geometry) and period factor. It reports the derived
purity second derivative only when both periods are present and
their electric normalizers are nonzero. At J=0 it checks the
true-projection response and the zero purity derivative. Missing
representatives in any intended marked-response group leave an
unresolved result. A discrepancy stops the affected runner and
preserves the completed cases and failed gate.

This scalar multiplication uses each tensor factor exactly as
supplied. The pilot's marked table generator has already included
the trace normalization 1/4 in its first vertex factor.
No additional factor is applied by either reader or the runner.
Modular response results are arithmetic cross-checks without
a magnitude certificate. No finite nonzero magnetic coupling
or continuum spectrum is inferred.

Do not invoke the physical runner until the gauge-table freeze and
independent family review/reader conditions are met or the PI
authorizes a clearly labeled producer-only calibration.
All actual hardware runs remain subject to the registered resource
claim and release.
