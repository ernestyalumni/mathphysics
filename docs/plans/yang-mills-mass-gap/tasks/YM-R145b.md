# YM-R145b | Remove rotations of the two cut vectors using local observables

## Objective

Improve the one-copy path in YM-R145 by ignoring changes of the left and right singular vectors that do not affect the purity. Retain ordinary expectation values on the graph with two variable-strength layers.

## Plan and predictions

1. For even gaps, derive the exact angular bound with arbitrary skew-adjoint corrections acting on the two cut configurations. Expect the speed to be determined by the covariance between forces measured on opposite arcs, with no need to condition on or integrate an entire slab.
2. For local skew kernels, write each estimator using only the change to the incident arc plaquettes. Derive a finite positive semidefinite system for the optimum and show how to use a singular system without assuming the existence of a globally regular optimizing family.
3. Test the improvement analytically on independent positive two-state columns. Seek a single local correction with the same coefficient at every site that makes the corrected criterion pass in a regime where the raw rank-one test fails. Compare with the exact purity and give the asymptotic cost ratio if possible.

## Decision

The gain must be an observable sufficient estimate with a genuinely checked example. An arbitrary re-expression of the unknown ratio alone is insufficient. Keep the actual Wilson uniform bound open unless proved. This is a paper-only task. No numerical measurements, external model calls or formal executions are included.
