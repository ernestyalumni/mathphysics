# K5c6b. Prediction from other SU(2) couplings at fixed final rank

## Inputs and blind choices

The only trial data are the cross forms and divisors from
K5c6a `0bb5f9d2`. Use the open cube \(H(c)=K-cS/2\).
Columns in the order G,A,E,T are indexed by four times
the node ordinal plus 0,1,2,3. Node zero is free. Positive
targets are precisely K5c3's 19 nodes through \(c=2\).
For each cap \(J=1,\ldots,5\) and total degree cut
\(d=12,16,20\), evaluate these seven families, in this order.

| Family | Nodes used | Rule |
|---|---|---|
| D | Target | Direct snapshot |
| F | Nearest among 0, 1/2, 1, 3/2, 2, taking lower on ties | Frozen snapshot |
| L | 0, 1/2, 1, 3/2, 2 | Degree-four Lagrange interpolation of each physical column |
| T | 0, 1, 2 | Ritz in the complete snapshot span |
| X | 0, 1/2, 1, 3/2 | Same span rule, extrapolation above 3/2 |
| Y | 0, 1/2, 1, 3/2, 7/4 | Same span rule, extrapolation above 7/4 |
| R | 0, 1/2, 1, 3/2, 2 | Same span rule, interpolation on the interior |

Do not rescale a physical column before interpolation.
The physical column is X divided by the positive divisor r
in the earlier registration. Interpolate the **vectors**,
including both indices in the bilinear forms. In a full
span, independent column scaling is immaterial. The
Hamiltonian always uses the target coupling. Otherwise
the construction has no access to a target snapshot
unless that node is in the chosen set. D is the fitted
reference. The positive nodes outside the union of the
F,L,T,X,Y,R training grids (conservatively including every
possible F node) are a common unseen subset. Report these
separately. This is a deterministic test on existing probes.
It does not claim blindness to K5c3's full energy intervals
or to K5c4b's earlier aggregate results.

## Exact energy rule

Build the symmetric generalized pencil in each of the
three types GA, E, T using the forms divided as in K5c6a.
Retain the lowest **two scalar** Ritz values and the
lowest E and T with their full multiplicities two and
three. This is a tensor trial space of final rank seven.
A snapshot span can use at most 35 physical directions
before that selection. We do not claim these choices
optimize over unrestricted distributions of the seven
directions among sectors.

Select a maximal independent list by scanning columns
in increasing node and tag order and omitting a column
exactly if its enlarged Gram determinant is zero.
One may equivalently use another exact basis of the
same span. Record ranks. No epsilon pivot deletion.
A negative Gram pivot, an inadequate rank, failure to
certify the scalar ground first, or inconsistent
ordered min-max bounds blocks the affected decision.
Treat a rank-deficient interpolated vector as a failure
of that construction. No refit.

Compute rigorous lower and upper energy endpoints as
floor and ceiling after multiplication by \(10^{18}\).
Use exact root counts of real definite pencils,
including repeated and grid-aligned roots. Independently
reduce starting from the snapshot tables, before any
thermal use. Require exact agreement for all 1,995
rows in target c, family, J, d order. The row format is

    c family J d Glo Ghi Alo Ahi Elo Ehi Tlo Thi

with c as reduced fraction text. Include a separate
comparison of the three ranks at each key. As checks
use equality after cap saturation, D=F=L on positive
base training nodes, and monotonicity of each selected
energy under a nested enlargement of the trial span.
In particular R contains T, X, F and L, and Y contains X.
The monotonicity check concerns **energies**, not gaps.

## Thermal and selection rules

Use K5c4b `b831da1d` and its design `9b355290`,
including the K5c3 all-spin intervals at `05e2d48e`
for scoring only, the K5c2 floor table `a40214d5`
and the K5c1 rank counts `8745f2a9`. Take times
\(p=1,2,4,8,16,64,256\). Retain the common-reference
\(W_0,W_7,W_B,W,W_X\) and p times the absolute gap
error, including the omitted-state bound. Use its
two independently written exponential reductions.
The trial compression is made once before taking the
heat function. Require all 13,965 heat rows and 2,128
decision rows to match between implementations.

| Tier | Minimum vacuum | Minimum full | Minimum six excited | Maximum scaled gap error |
|---|---:|---:|---:|---:|
| Primary | .9999 | .999 | .99 | .01 |
| Strict | .999999 | .999999 | .999 | .001 |

Apply the same interval decision rule. For a certified
choice minimize d then J, maximize the lower W and lower
\(W_X\), then use D,F,L,T,X,Y,R order. Preserve each
family's choices separately. This order of resource
proxies has no wall-clock implication. The aggregate
across all families includes training at the target.
For deployment without the target, analyze the families
on the common unseen subset and X,Y on their extrapolation
points. Compare the earlier polynomial B using only its
registered K5c4b outputs, including its J=6 as a separate
option. Verify the digest before reading.

## Predictions and controls

1. Expect agreement on all energies, ranks, thermal rows
   and decisions and no insufficient spans. Expect at
   least one exact linear dependence for multiple nodes
   at J one. Require negative controls for a missing
   divisor in L and a dropped scalar cross term, using
   \(c=7/8,J=5,d=20\) for L and the direct \(c=2\)
   column pair respectively. Reject either mutation if
   it changes at least one reported energy. Include
   a repeated-root and an exact-grid root fixture.
2. At \(c=2,p=256,d=20,J=5\), predict D and R pass
   primary, and predict no strict pass from these
   enclosures in any family. Predict both X and Y have
   a higher lower excited retention there than the
   earlier B at degree and cap five. Whether an
   extrapolation passes primary at this endpoint is
   an open test.
3. At \(p=256\), expect R to achieve more certified
   primary passes on the common unseen subset than F
   or the earlier B with any order and \(J\le5\).
   Expect a point where F has a definite failure while
   R has a strict pass. At one or more off-grid points
   expect R to have strictly smaller upper scaled gap
   error than L even though the same nodes are used.
4. Measure the least cap passing at each time over
   all three degree cuts within each family. At
   \(c=2,p=256\) forecast J two does not suffice
   for D. Do not infer monotonic pass rates in the
   cap from a fixed-span Ritz monotonicity result.

Keep the independent outputs, failures and any source
amendments. Freeze programs before runs. Use separate
niced CPUs if the fresh samples permit. This tests
snapshot reusability and repeated heat propagation on a
fixed open geometry, without extrapolation to large
volumes or to a continuum theory.
