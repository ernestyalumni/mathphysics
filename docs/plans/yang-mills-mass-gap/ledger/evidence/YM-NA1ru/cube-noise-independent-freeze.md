# NA1ru sealed t80 independent decomposition adapter

Adapted from the independently frozen t40 reader at 260b9bdd and the
t80 registration 18aabcf7. Only the source description, 80 inner
composites, seed pair 7311001200/1, and sealed input SHA-256
dd21dd3bf342e990f7804bfc8218029026dca1db5eef7b01959797ff682947b0
change. N=600 and C=32 stay fixed. The t40 source is preserved.
All calculation formulas, metadata checks, jackknife partitions, negative-A
handling and exact JSON schema are preserved. The previous nominal t40
cost fields remain in this schema as a replay diagnostic only.

The actual post-screen allocation uses the frozen final gate in
18aabcf7 and allocation design 9343e6287, with the measured t80 rate,
t80 work ratios for each candidate C, and 20% reserve. Do not pool
samples or initiate another screen or confirming acquisition.
No t80 raw data or primary decomposition source or output has been
opened. Execution is permitted after both independent adapters freeze.
Retain the sealed independent output and hash before comparison.
Use the 60-second and 512 MiB limits.
