# YM-R143T. Scalar comparison for the three-color winding test

## Objective

Independently check the real optimization in sections 3 and 4 of `notes/YM-R143-two-arc-three-colors.md`. Use a single isolated Lean module. Keep all earlier evidence frozen.

## Inputs and predictions

For \(1\le R\le53/50\), \(0\le u\le1\), \(0\le A\le Ru\) and real \(w,S\), assume \(S\le u\sqrt{(R-1)/6}\). Test the comparison
\[
 w\le S+\sqrt{R/6}(1-u)\sqrt{c(A)}
\]
for each of the following choices of \(c\).

1. For \(c(A)=(7+9A)/2\), predict \(w\le\sqrt{7R/12}\).
2. For \(c(A)=[7+9A-(1-3\sqrt A)_+^2]/2\), predict the stronger uniform inequality \(w<39/50\).

The intended derivation uses a decreasing unprojected bracket, the join \(Ru=1/9\), a tangent bound below that join and exact rational comparisons. It must classify all \(Ru\) allowed by the inputs, including zero and the endpoint. Check the unprojected result independently of the projection calculation.

## Decision rule

Require a fresh replay in the pinned offline image with explicit terminal theorem types, axiom reports, source hashes and the transcript. No proof placeholders or added axioms. If only one implication checks, identify the failing step in the other. No numerical measurement.

## Boundary

The area inequality, spectral truncation, Gram laws, midpoint comparison, charged characters, cubic symmetry and identification with Wilson fields stay on paper. Only the stated real implications are in scope. No conclusion about a physical trajectory or mass gap.
