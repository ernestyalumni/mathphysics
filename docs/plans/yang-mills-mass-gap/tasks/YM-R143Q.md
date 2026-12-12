# YM-R143Q. The real scalar bound for the two-arc test

## Objective

Check the real inequalities at the end of the fundamental two-color winding argument in an isolated Lean module. The source statement is `notes/YM-R143-two-arc-quaternion-test.md`, especially equations (4)–(6). No change to the earlier evidence is needed.

## Inputs and predictions

For reals \(R,S,P,A,u,K,D_0,w\), assume
\[
 1\le R\le53/50,\quad S,P\ge0,\quad 0\le A\le1,\quad u\ge0,
 \qquad 3S+5P/2\le R-1.
\]
The two tests of the midpoint law are
\(1-A\le R(1-u)\) and \(K\le Ru^2\).
Here \(K\) represents the long mean of \(a_i^2 c_i^2\), and \(D_0=1-2A+K\).
The two temporal arcs give the separate input
\[
 w\le S+\sqrt{(1+2A)(D_0+2P)/3}.
\]
Predict
\[
 w\le (R-1)/3+\sqrt{(1+(R-1)^2(R+1/R))/3}<3/5.
\]
As exact arithmetic controls, check the lower comparison with \(599/1000\) for the cap at \(R=53/50\) and the failure of \(3/5\) as an upper bound on this expression at \(R=107/100\).

## Decision rule

Run only in the pinned offline Lean image. Require no proof placeholders, no new axiom declarations, a clean fresh replay, source and transcript hashes and an axiom report for the end-to-end scalar implication. A failure of the controls requires checking the numerical claim before relying on it. This is a mathematical proof task with no measurement.

## Boundary

All slice, positivity, representation, symmetry, two-arc and area statements remain external. The theorem is about real numbers with displayed assumptions. It supplies no existence of model data, lattice strip, physical scale, continuum construction or mass gap.
