# L5g. Control the error of a rounded spectrum by a change of measure

L5d at 11dc6f5a missed its factor-of-two target at all four
thresholds for u=1/4. Use the **same** paired modular spectra.
This follow-up was designed after those results. It is a new
test of sharper inequalities. Leave the original decisions intact.

## Probability inequalities

On the common occupation and singlet labels let P be the true
Boltzmann distribution and Q the one formed by rounding energies
down on the L5d grid, then multiplying those rounded energies
by c. Use c=1 and 4097/4096. Ordering by Q is unchanged.
For s>1 put
\(D_s(P,Q)=\log\sum_i P_i^s Q_i^{1-s}\)
without division by s−1. For every omitted set A,
\[
 P(A)^s\le e^{D_s(P,Q)} Q(A)^{s-1},\qquad
 Q(A)^s\le e^{D_s(Q,P)} P(A)^{s-1}.
\]
These follow from Hölder and need no agreement of sorted lists.
The moments are ratios of **singlet** partition functions, using
the linear combination of one-body energies in the numerator.
Both signs matter. A product of independently projected species
is not the required trace.

For target missed mass t, use the reverse inequality for a
necessary upper allowance on Q(A), the forward one for a
sufficient lower allowance. Pick the smallest necessary allowance
and largest sufficient one over the declared s set. The
necessary condition applies even if the P-optimal set differs
from the Q-optimal set. The sufficient condition exhibits
a retained set in Q order. Convert to ranks through the exact
downward polynomials. Charge the L5d U term on the sufficient
side, valid for c at least one. Ignore uncomputed terms on the
necessary side. Use outward 240-place weights, the L5d full
reference P denominator, and the independently supplied Qwen
incremental inverse and reverse rank scan at every endpoint.

## Exact controls and predictions

Use s in 32, 64, 96, 128, 160, 192, 224 and 256. Enclose the
log sums by R83 with order at least 512 and maximum Cartesian
component at least 64. Include the remaining spatial tail
by a common geometric bound. Verify positivity of every
combined one-body energy and that each largest price is below
1/2 for the series error estimate. Require the P recomputation
to overlap L5c. Require nonnegative D upper endpoints, and
check that the identity P=Q would give both allowances equal
to t. Test all four f from L5d. Report results for both c values
and the intersection with L5d. Report any failed comparison,
unusable moment or unmatched rank explicitly.

Predict that each of the four intersected rank intervals has
upper/lower ratio below 2. Predict a tighter interval with
c=4097/4096 than c=1 for at least three targets. Do not
claim twofold precision if the test fails. Use one niced
CPU and no new modular spectrum. Freeze the reducer before
running. This concerns the open limiting Gaussian trace only.
