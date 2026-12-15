# L6g. An exact dimension test of adaptive Wilson spin budgets

## Registration

Use L6d at `2c8ce92a` and L6e at `47e5d1ee`. Assume
their upper-tail arguments only. Measure the exact
number of retained product basis states, counting both
magnetic indices on each link and preserving the parity
of the total twice-spin of each block. The parity here is
the product of link center signs. It does not by itself
label a global electric flux sector.

These are contractions of a budget counter of dimension
D. They are not contractions of a Wilson partition function.
Do not infer a mass, a physical error rate, or the total
tensor network memory from these counts.

## Cases

Use cubic sides \(L=2q\), \(E=3L^3\) and \(p=2q\).
Cover the two periods q and 2q and the fixed log window
\(b=1\) through p. The combined electric error target
is \(\epsilon=2^{-10}\), both in (1) of L6e at p and
in the loss of each normalized ordered power through p.
Include the following \((q,\beta)\) pairs, beta rational.

* Planning rows of R22 as used in R428c H:
  (4,2.04), (6,2.27), (8,2.37), (16,2.60), (32,3), (64,4).
* Additional rows (2,1), (6,2.3898), (8,2.4734),
  (16,1), (16,2), (16,4), (16,8), (16,16),
  (16,32), (16,64), (32,2.3898), (64,2.3898).

For each row use every divisor m of \(q^3\) from
8 through 128, and \(D\in\{32,64,96\}\).
Take \(M=E/m\) and partition each of the 24 classes
into equal blocks. Use the trial grid \(z=1+k/16\),
\(k=1,\ldots,24\), and \(\tau=\log z\).

## Deterministic certified thresholds

Let
\[
 A=3\beta(z+z^{-1}-2),\quad
 a_n=\frac{\sum_{j=-n,-n+2,\ldots,n} z^{2j}}{n+1},
\quad
 k_m(h)=\lceil 3mA/2\rceil+
        \lceil\log_2(Mp)\rceil +3+10+h.
\]
Since \(e<2^{3/2}\) and \(e^2<8\),
\(2^{k_m(h)}\ge e^{mA+2}Mp\,2^{10+h}\).
Use exact rational and integer comparisons only.

1. For m=1, let \(J(h)\) be the smallest over the
   trial grid of the least \(J\ge0\) such that
   \(a_{J+1}\ge2^{k_1(h)}\).
   Ties prefer smaller k. The sequence \(a_n\) is
   increasing by its hyperbolic-sine formula. Use
   \(J(0)\) as the rectangular reference and \(J(1)\)
   as the separate cap in every adaptive test.
2. For each block trial set
   \(c_n=\lfloor D\log_2(a_n)/k_m(1)\rfloor\), computed
   by comparing the D-th power of the rational to
   powers of two. Allow only \(n\le J(1)\) and
   \(\sum c_n<D\). A first violation of this test implies
   \(\prod a_n\ge2^{k_m(1)}\). The two tests spend
   half the target each, by (3) of L6e and a union bound.
3. In the truncated polynomial ring \(u^D=0,\ v^2=1\)
   take the m-th power of
   \(\sum_{n\le J(1)}(n+1)^2 u^{c_n}v^n\).
   Sum over u degrees and keep the even and odd v
   components separately. Denote their sum by N.
   Report the smallest N at each (row,m,D) with ties
   favoring smaller k. For comparison over m minimize
   \(N^{1/m}\) by cross-powers, then prefer smaller
   m, D, k. Use exact comparisons for all decisions.
   Report the geometric mean as a display quantity only.

## Predictions, failures and checks

Predict a strict size improvement over
\(\sum_{n\le J(0)}(n+1)^2\) per link for all six planning
rows after optimization, and at least a factor two for
(6,2.3898) at D=96. Predict that the best effective
size at (16,1) falls below 96 but at (16,16) exceeds
96. Assess separately whether the D=96 choice at
(6,2.3898) comes below 96. This is a stretch target.
For the fixed m and k comparisons the D=64 admissible
set is contained in D=32 and D=96 is contained in D=32.
No nesting claim compares 64 directly to 96.

Before acquiring results pin the CUDA and independent
CPU implementations. Use a second model family for the
independent contraction. Match every parity count on
the two RTX devices and the ARM64 CPU. Establish the
reconstruction range by the rectangular dimension to
power m and use coprime modular channels or exact integers.
Require integer lower and upper checks at threshold
changes, nonnegative counts, and disagreement on at
least one test after removing the magnetic multiplicity,
replacing it by a single factor, or deleting the odd
spin labels. Include analytic untruncated small controls
with known products. Any mismatch must be explained
and the affected decision remains open pending replay.
Declare technical amendments before rerunning.
