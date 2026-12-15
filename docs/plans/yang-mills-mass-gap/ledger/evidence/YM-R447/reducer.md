# Directed reducer for YM-R447

Use Python 3.10 or later. The reducer reads the exact stdout files from the
two frozen readers. Keep reader logs and timings separate from the rows.
It imports neither reader and accepts a partition only after the two files
give identical positive integer values in the registered order.

For the registered two-shape pilot, compare the inputs and check the
applicable controls with the following command.

```sh
python3 -I -B reduce.py --pilot electric-pilot.txt independent-pilot.txt
```

For the full comparison, use both complete row files. Supply the optional
full swapped-plane control with `--mutant`. Its entries must match the
prescribed permutation everywhere. The reducer checks that the inequivalent
01 and 23 twists in cases A and B are rejected and that case Z is unchanged.

```sh
python3 -I -B reduce.py electric-full.txt independent-full.txt \
    --mutant electric-swap-full.txt
```

The reducer checks the period-one formula, constant weights, the equal-axis
symmetries, charge domination and the ordinary and neutral basic purity
inequalities before proceeding. For the synthetic magnetic control it checks
the untouched coefficient \(1/8\mapsto16/65\) against the false charged-mode
quadratic endpoint \(8/65\). In the full run the case-Z check requires every
directional lower endpoint and all final bounds to remain one, with all
nonconstant mode caps zero. A pilot has no intermediate shapes and produces
no lifted estimates.

The five sorted shapes are relabeled onto all sixteen oriented basic boxes
with the plane bits permuted by the inverse stable axis sort. For each new
box the reducer keeps the smallest available upper endpoint for every mode
and the largest available directional purity lower endpoint across valid
parents in (6) and (7). The same-level quantity in (7) is taken directly
from (3) at its lower-grid precursor. It tries every one of the 24 doubling
orders in (8). Last-leg entries are shown with each axis in turn designated
as time, with time length two and the three spatial lengths four.

The resolved variant initializes Fourier caps from the absolute exact
coefficients. The coarse variant uses only the ordinary and mean twisted
partitions to initialize every nonzero cap by
\(\min(1,Z[0]/\bar Z-1)\). Both use the exact ordinary return at the side-two
cube and the propagated caps for the last leg. The separately labeled
ordinary baseline starts with mask zero alone. It reports the exact
\((1,2,2,2)\) purity and applies the single-block recurrence with \(q=1\),
no magnetic imbalance, and no ordinary-return factor to the same side-two
cube and last-leg targets. This is the ordinary positive-transfer purity
comparison, with the same oriented grid and path search.

All computations use rational arithmetic. For propagation only, nonnegative
purity lower endpoints are rounded down and Fourier upper endpoints up to a
\(10^{-50}\) grid. Each individual update is computed exactly before that
rounding. The cube products and ordinary return are then combined as exact
rational bounds, and printed lower endpoints are rounded down again.
The \(\exp(-1/45)\) comparison uses two consecutive rational alternating
Taylor sums. A reported nonpositive lower endpoint means that update did
not establish a positive bound, including when downward rounding reached
zero. An unavailable endpoint means no valid path was found. Neither is an
exclusion for the actual partition ratio. The diagnostic gives the first
such update by grid level, its axis, and the time length of its target.
Add `--timings` to print elapsed reducer times on stderr.
