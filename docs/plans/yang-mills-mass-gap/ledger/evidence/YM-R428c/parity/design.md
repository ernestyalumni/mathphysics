# L4e. Keep the center parity in the return estimate

## Question

Can the same 89 orbit columns and actual departures at
R=32 improve [L4d](../cover/design.md) by retaining
the sign of a center transformation? No new spatial
powers or trial vectors. All L4d cuts, arguments and
costs other than the return estimate stay fixed.
Predict that a strict common upper below 3/4 and an
upper below 0.70 at equal beta four now pass. Predict
at least a 1.5-fold reduction in path cost at (4,4).
As an additional test use the threshold 0.55. Record
the full counts, all failures and every interval.
All claims refer to the same open spatial cube.

## Discrete data

Use both [L4a](../grid/design.md) raw files from the
desktop and the ARM64 independent program. Set
\(Q=2^{60}\), \(H=10^{30}\). On links in direction
i at base vertex x, choose the sign exponent
\(a_i(x)=\sum_{j<i} x_j\bmod2\) and in the second
reader use instead the sum for j>i. Test sum one mod
two around each face, agreement on the physical
states and constancy on every external cubic orbit.
The parity of a label word is the dot product of
the sign cochain with the twice-spin labels mod two.
This is a grading of A, not a flux sector of the
Wilson transfer.

For each temporal argument t divide the L2c B2
and O* sums by initial parity, using the same
integer external multiplier b for each input orbit.
Use the same exit step k+1, k=0,...,80. Require
the sums to give back the L4d totals, and require
the first four exit pairs to vanish by locality.
For parity r=0,1 use
\[
 m_{kr}=\min\left(H,
  \left\lceil\sqrt{O^*_{kr}/(48Q^2)}\right\rceil+
  \left\lceil (400k+560)\sqrt{B_{2,r}}/Q\right\rceil+2\right),
\]
setting k<4 identically to zero. This uses the
absolute orbit bound on physical **columns**,
with no cancellation of signed orbit sums.

## Directed tails and matrices

For each spatial argument s put \(u=6s,\ w_i=u^i/i!\),
\(Z=\sum_{i=0}^{200}w_i,\ d=w_{201}/(1-u/202)\).
For m=2,...,162 and p=0,1 take
\[
 T_{mp}=\left\lceil H\,\frac{
 d+\sum_{m\le i\le200,\ i\bmod2=p} w_i}{Z}\right\rceil.
\]
The blanket long-order cost is the unchanged integer
L2c end term using \(Z+d\) for its survival upper.
For each of the 404 L4d argument pairs, form
\[
 F_{rq}=\sum_{k,l=0}^{80}m_{kr}m_{lq}T_{k+l+2,(r+q)\bmod2}.
\]
Check symmetry. If \(a=F_{00}, b=F_{01}, c=F_{11}\),
the new path cost in H units is
\[
 \left\lceil\frac{a+c+
   \lceil\sqrt{(a-c)^2+4b^2}\rceil}{2H^2}\right\rceil+
 E_{\rm end}.
\]
Report it even if larger than the earlier bound.
Use the minimum with the L4d grouped path allowance
for the same arguments. Do not use any of the old
ratio fields that included a different allowance.
Repeat L4d with its unchanged comparison programs
reading only columns 0 through 12 of the bounds
plus the independently committed L4b and L4c data.
Require agreement of both reductions on all parity
statistics, path rows and final decisions. Check
consistency and no loss of any L4d interval.
Freeze new programs before computing the measures.
