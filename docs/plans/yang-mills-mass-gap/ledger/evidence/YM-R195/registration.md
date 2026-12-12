# YM-R195 | Finite algebra for the tilted-sphere and matching arguments

## Preregistration

The scope is a pure Lean 4.35.0 and mathlib calculation. No October or November source dependency is needed. Use the program's pinned offline image and one CPU. This is an algebraic check of YM-R190, YM-R192 and the fixed-interval estimate in YM-R196. It does not check the differential geometry on manifolds, a disintegration or a Wilson partition function.

## Predictions and targets

1. Enumerating the sixteen binary vertices, the displayed YM-R190 assignment chooses one axis per vertex, is consistent along either direction on that axis, and picks exactly one edge of every binary face.
2. The real three-coordinate identities for the product velocities, the trace-free quadratic tensors and their pairings, and the four relations used to pass from integrated Bochner and divergence identities to the weighted Hessian bound are consistent. Check the negative square remainder, including the coefficient \(21/704\).
3. Under the scalar inequalities in the route decomposition, check the loss \(14/5\), the corner identity and the \(107/5\) upper estimate with the correct sign for multiplication by a varying nonnegative coefficient. Check \(9/4\) for the diagonal price and \(473/20\) after summing. A triple of route velocities can be formalized by taking sums over three concrete real components.
4. Under the paper hypotheses check the conditional-spin two-mode inequality, variance descent and endpoint arithmetic at \(7/20\), including \(C\le27\). Seek also a conditional implication of the exponential estimate at every real width \(m\ge512\) using the analytic bounds of YM-R196 as named premises. Expressions with zero denominators require explicit treatment.

## Decision and validation

Freeze the source and per-module hashes before a release run. During development allow repeated compilations of these targets and corrections, with no reliance on their logs. Require an error-free, warning-free clean compilation from the frozen sources and an axiom report on every exported theorem. Permit only propext, Classical.choice and Quot.sound or their subsets. The exact released transcripts will distinguish the different subsets. Reject proof gaps, declarations of additional assumptions outside the listed hypotheses, and native evaluation. A failing target is open until corrected, frozen anew and rerun. Retain any exclusions and scope changes in the report.

Use an independently checked transcript verifier and these six altered logs. Predict rejection separately for a changed digest, missing report, altered name, inserted unauthorized dependency, missing footer and trailing line. Require a fresh run directed by a different model family with matching release digest, rejected controls and a review of the definitions and statement boundaries. No conclusion about the analytic hypotheses or the physical trajectory rests on these checks alone.
