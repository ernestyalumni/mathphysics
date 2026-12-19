# Results of the registered exact cyclic binary controls

The primary joint-law/matrix reader at c5987d9a5 and the independent
Opus scalar-covariance reader at 57942d5d6 completed all 30 records.
Every one of the 390 rational numerical fields matched exactly. In
fact their CSVs are byte-identical. All normalization, positivity,
moment-defect, tail, and registered sign gates in the primary passed.

Before any execution, one specification error in the Opus response was
corrected: its "first" tag retained all coordinates except zero instead of
retaining coordinate zero only. The docstring and the single predicate
were changed; all joint-law, covariance, and trace arithmetic remains
the independent Opus implementation. The raw response SHA-256 is
93f79cee204979a1a1c85246044555444481b58b3fe4c2d2780b23201c9af728.
The extracted corrected executable source hash is
88f2c3018712077621936e9d5eed217995a359c17b972238c80a1e01dca198a9.

All fast-only full products have exact zero defect. All three periods
with a soft coordinate produce strictly positive defects, including
the preregistered P=48 cases. At P=48 the fast-only centered edge is
about 0.3125 and the soft edge about 0.527346495479, above q=0.5.
In the mixed triple with only the first (fast) coordinate tagged, the
retained edge is about 0.3125 while the true defect is 0.027346495479.
The missing-state certificate correctly refuses to certify the comparison:
the tail is about 1.19133757006 and the resulting upper bound on the
defect is 1.59950635505. This bound is conservative; the counterexample
demonstrates the necessity of an omitted-state charge. The product
zero-defect theorem gives the sharper control on the exact fast product.

Both reader CSV SHA-256:
3fb97ec907d32f688e5ee67e11f551c29ae8abea8c434fb59f7849bd92921964.
Comparison SHA-256:
40281e32fee1e7cbd0d852434f3a196d15ec1f928403f1a6553d09c56bde58c2.

Both readers used one bounded niced CPU slot and released it.
No GPU measurement was needed. This verifies the finite binary
algebra of N35 and the contrasting tag/true-edge behavior. It provides
no Wilson uniform bound, and the direct integral replica-word
implementation for a physical gauge transfer remains open.
