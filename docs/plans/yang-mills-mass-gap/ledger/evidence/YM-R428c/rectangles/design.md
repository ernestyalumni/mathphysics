# L4b. Uniform electric costs on coupling rectangles

Use [L3c](../recoupling/design.md) at 3da83d7c and the
[L3d positive upper](../pairtail/design.md) at cb06f3f4
without changing the graph or the error model. The
external cutoff is always d=16, J=4, so the entire
retained block has 1922 rows. On the finite omitted
set G this leaves 97862 words. Above 28 take the same
balanced analytic far bound as L3d. W=10^30.
The magnetic comparison inputs are the three times
**spatial** coupling face coefficients and all temporal
multipliers including the far term use the **temporal**
coupling. The separate arguments below are exact.

| Case | Temporal t | Spatial s |
|---:|---:|---:|
|0|3|1/2|
|1|7/2|5/2|
|2|4|3|
|3|4|7/2|
|4|4|15/4|
|5|4|4|

For each row use all five L3d positive test vectors,
beginning at one, with the same integer rounding and
scales. The primary reader will group under cube
isometries. The independent reader by Kimi K3.1 Pro via
Pi will take paired dense face products after fixing
connectors. Read from their separate L3c outputs.
Require identical nine-integer lines for all 30 rows
and exact reproduction of L3d d=16 J=4 for case 5
after adjusting the case number. Stop on mismatch.

The target for every row is an upper, including the
far term, strictly smaller than the elementary maximum
bound on D (with simultaneous check that the far
bound does not exceed that maximum). Predict a bound
below 1.3 times 10^−6 on case 3. Record every cost
and the first minimizing iteration. This test alone
does not bound a gap. It is independent of L4a.

For later use at equal coupling beta, each case covers
the whole interval s<=beta<=t. Indeed the normalized
electric convolution diagonal increases in t, and the
shifted spatial weight decreases pointwise in s.
Apply these comparisons in alternate sandwich orders
on the fixed electric subspace. In particular an
electric cost at mixed arguments can be chosen
separately from the comparison arguments for the
retained block. Choosing the smallest valid upper
for each covered interval requires no monotonicity
of the rounded estimates.
