# N41F9. First-prime manifest metadata repair and prospective retry

The first locally dispatched physical pilot using
d7d1e79bab107f3f969d09c277232abc50425e0b completed its
numerical computation and output cardinality checks,
then raised KeyError at the manifest's GEMM work-counter
lookup. Its completed marker is absent. Preserve the
first attempt and its logs; no raw results have been
examined for this repair.

The frozen preflight at b810557935fa40e27c26a21165079346dcc0c752
defines the schedule keys axis_complex_products_upper,
gemm_complex_products, padded_gemm_complex_products,
and explicit_device_cap. The pilot manifest referred
to the nonexistent gemm_complex_products_upper. Replace
solely that lookup by gemm_complex_products, preserving
the manifest's field name. The padded GEMM key, axis
key and explicit cap already match. All other manifest
entries are local variables, constants, argument attributes
or digests of the two previously completed output files;
their definitions and names were audited against the
same frozen source. In particular, no mathematical code,
input, packing, schedule, GPU kernel, residue normalization,
output order, threshold, or failed output is modified.

Prospective prediction: one fresh identical first-pair-
prime run should pass the previously reached cardinality
checks and produce the complete manifest, including the
three frozen schedule counters. The existing manufactured
oracle and GPU controls passed locally using the unchanged
kernel, as reported by the PI. Physical validation still
requires the registered full 480,439-entry independent
CPU comparison, binary checks and rational sample checks.

Subject to the PI's separate dispatch, use the same exact
sealed F6/E2c inputs, pair preflight and pilot plan, same
first prime, same already tested CUDA library digest,
same command and 600 s cap, fresh output directory and
fresh resource claim. No other retry or acquisition change.
This is a source-only metadata repair registration; no
private input was accessed and no code was executed or
compiled in the source authoring lane.
