# YM-R428c L3d. A quantitative Wilson gap at equal beta 4 on one open cube

## Result

For the full gauge-invariant SU(2) Hilbert space of
**one open spatial cube**, twelve links and six faces,
the following upper bounds on \(\rho=\lambda_1/\lambda_0\)
are obtained for the ordinary Wilson step.

| Equal beta | Internal R | External d, J | Upper ratio |
|---:|---:|---:|---:|
|2.3898|32|20, 4|0.076299306939|
|3|32|20, 4|0.117069534751|
|4|32|16, 4|0.824242566265|

Thus at beta 4 the gap in temporal lattice units is
greater than **0.19**, using
\(-\log x\ge2(1-x)/(1+x)\) for \(0<x\le1\).
There is no continuum or spatial-volume statement.
The calculation assumes the physical transfer and
recoupling proofs in K5c1 and L1, the exit calculation
in [L2b](YM-R428c-opencube-onehop.md) and the
ordered spectral comparison in [L2c](YM-R428c-opencube-hopgap.md).
The new denominator at 4 is the direct
[L3b character trial](YM-R428c-opencube-surface.md).
The arithmetic has independent reductions. The chain
of proof is subject to separate source review.
Strict separation itself is expected at fixed volume
from kernel positivity. The result here quantifies
the separation while accounting for all omitted labels.

## Why the best cut is smaller

At beta 4, the [registered target](../ledger/evidence/YM-R428c/pairtail/design.md)
was a new electric omission cost at most
\(1.80\cdot10^{-7}\) at d=20, J=4. Both the direct
tensor contraction and orbit calculation pass. The
new bound there is below \(6.817\cdot10^{-8}\)
including the far tail. The previous elementary cost
was above \(7.730\cdot10^{-6}\). This improvement
exceeds a factor of 113 and retains the full L2c
return cost. At d=16 more electric mass is omitted
but the bound on returning excursions drops enough
to give the strongest final ratio.

The costs in this table are rounded up in units of
\(10^{-6}\) in the common shifted normalization.
The margin is the vacuum lower minus the entire
upper on the next eigenvalue, rounded down in those
units. The registration uses all integer digits and
selects the smallest of the five tested positive-row
bounds, attained at the last trial in these cases.

| d | J | Words in G | Electric upper | Margin lower | Ratio upper |
|---:|---:|---:|---:|---:|---:|
|12|4|99,416|5.626485|−2.809397|1|
|14|4|98,936|2.057754|0.057054|0.987927|
|16|4|97,862|0.663835|0.830555|0.824243|
|18|4|95,750|0.208360|0.488877|0.896547|
|20|4|91,670|0.068165|0.112743|0.976142|
|20|5|91,616|0.068176|0.111373|0.976432|

The d=12 result is inconclusive. It would require a
reduction in total cost exceeding \(2.80939\cdot10^{-6}\).
Reducing the path allowance alone to zero would still
leave the electric cost larger than the vacuum lower.
The two neighboring d=20 results also illustrate that
the rounded upper estimates need not order by rank.
The updated points are discrete tests, with no
interpolation assumption.

## Positive comparison before taking absolute values

Use the shifted spatial multiplication V on the full
physical space and the temporal product D of L1b. Let
\(D_{\rm keep},D_G,D_{\rm far}\) denote the three
disjoint diagonal restrictions in the design, extended
by zero off their supports. In the representation
\(\sqrt V D\sqrt V\) the two omissions are positive.
The min-max upper comparison costs at most the sum
of their norms, while lower comparisons cost nothing.
For the far part \(n>28\) implies \(n\ge30\), and
the balancing inequality in L1b bounds its diagonal
by the virtual multiset with six labels 2 and six
labels 3. Since V is a contraction this costs at most
\(T/W\) in the notation of the registration.

For the finite part use the two orders of a product
with its adjoint to write
\[
 \|\sqrt V D_G\sqrt V\|=\|\sqrt{D_G}V\sqrt{D_G}\|.
\]
Let \(V_a\) multiply by the two shifted face weights
normal to axis a. With three commuting nonnegative
functions, pointwise arithmetic-geometric mean gives
\[
       V=V_0 V_1 V_2 \ \le\ \tfrac13\sum_{a=0}^2 V_a^3 .
\]
This precedes the sandwich by \(\sqrt{D_G}\), so
there is no matrix AM–GM assumption. The factor on
each of the two disjoint faces now has coupling
\(3\beta\), and the scalar shifts match exactly.

At fixed a and connectors r the full \(V_a^3\)
matrix is the tensor product of the two single-face
matrices by [L3c](YM-R428c-opencube-recoupling.md).
After restricting to G we retain the entries
indexed by complete admissible words. We do not
enlarge G to the product of the separate face
supports. The ordinary character series in
[L3b](YM-R428c-opencube-surface.md) is absolutely
convergent for these finite couplings. Its coefficient
upper formula still holds with argument through 12,
since after the first omitted term the Bessel ratio
is at most \(36/(82\cdot83)\), and we use a lower
bound on the normalizing exponential. On each face
pair only the finitely many fusion labels tested by
L3c contribute. There is no tail in the *allowed*
face label s beyond 14. The positive series, triangle
inequality and upward rounding show that \(f_r/W\)
bounds the absolute single-face entries. No phases
are inferred from the squares.

Write \(A\) for the symmetric, entrywise nonnegative
matrix with entries \(\sum_a f_{r_a}f_{r_a}/(3W^2)\)
on matched connectors, zero otherwise, and let
\(D^+\) be diagonal with the integer entries of the
design divided by W. For any vector z supported on G,
the absolute-value bound gives
\[
 \langle z,\sqrt{D_G} V\sqrt{D_G}z\rangle
      \le |z|^T\sqrt{D^+} A\sqrt{D^+}|z|.
\]
This bounds a positive operator. A need not be
positive semidefinite. Its nonnegative entries suffice.
All \(D^+\) entries on G are positive. The matrix on
the right is similar to \(A D^+=M/(3W^3)\). For
any strictly positive vector v the spectral radius of
this last matrix is bounded by its maximum weighted
row sum, by diagonal conjugation with v. Hence
\(B_k/W\) is a valid upper at every step. Choosing
the smallest of finitely many verified uppers needs
no hypothesis on the power iteration.

This argument bounds the electric omission separately
from all costs on the retained block. The vacuum lower
may use a different trial space because it bounds
the same full \(\lambda_0\) in exactly the same units.
The second-eigenvalue upper retains L2c's numerical
and return allowances. No part of the comparison
follows from a finite-volume fit or extends directly
to a periodic lattice.

## Computation

The first implementation uses one representative of
each cubic orbit. All the costs depend only on the
word orbit and the two face tables. The planar group
was checked on the rounded square roots. Each cube
symmetry permutes axes and transforms the two faces
by a shared square symmetry, possibly swapping them.
Consequently the full M commutes with cubic permutations.
The initial positive vector and every updated vector
are orbit constant. Summing the destination coefficients
over each orbit is exact. The first implementation
also checked detailed balance with orbit sizes on the
symmetric part. The largest such matrix had 2,613
rows and 1,099,913 nonzero entries.

The other implementation, written by Kimi K3.1 Pro
via Pi, retained the full set of words. At fixed
connectors it assembled Z on the two face labels,
inserting the integer D weight times v, and zero
at excluded words. It computed the two successive
products \(f Z f^T\) and read only G back. Thus
the second contraction is ungrouped and does not
assume the orbit calculation. The two raw inputs
were the recoupling squares from the two distinct
programs in L3c. Sol proposed the opposite-face
comparison. The Perron row estimates use positive
integer trial vectors on the entire cut.

## Reproduction

Design `1ccdd7fd`, orbit and margin programs
`57638e95`, independent full and margin programs
`0dd09e18`. All 40 iteration records and all eight
final decisions match exactly. The desktop CPU took
about 31 seconds for the grouped calculation. The
ARM64 Mac used about 96 seconds for the full one.
Both used one niced core and were released.

Use SRC for the absolute `ledger/evidence/YM-R428c/pairtail`
directory, WIDE for L2a outputs, REC for L3c outputs.
Use fresh scratch and claim hosts first. Run the
second calculation on the Mac and transfer the
output before comparison. The decision programs
use the committed L2c and L3b integer tables.

```sh
python3 -I -B "$SRC/orbits.py" "$WIDE/desktop.bin" "$REC/squares.txt" >cost.txt 2>orbits.log
python3 -I -B "$SRC/full.py" "$WIDE/mac.bin" "$REC/other.txt" >other-cost.txt
cmp cost.txt other-cost.txt
OLD="$SRC/../hopgap/r32/bounds.txt"
VEC="$SRC/../surface/values.txt"
python3 -I -B "$SRC/decision.py" cost.txt "$OLD" "$VEC" >decision.txt
python3 -I -B "$SRC/other_decision.py" other-cost.txt "$OLD" "$VEC" >other-decision.txt
python3 -I -B "$SRC/decision.py" report >report.txt
sha256sum -c "$SRC/results.sha256"
```

The committed `decision.txt` has case, d, J, iteration,
population, largest selected D, middle cost, far cost,
their sum, elementary cost, chosen cost, second-level
upper before the electric term, vacuum lower, margin,
ratio upper and path reduction needed. The vacuum
and margin are in \(10^{-45}\) units. Costs and
ratio use \(10^{-30}\).
