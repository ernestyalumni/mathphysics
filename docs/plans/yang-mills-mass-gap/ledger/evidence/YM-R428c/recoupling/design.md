# L3c. Exact single-face characters at fixed connector spins

## Purpose

The direct trial `5051aec0` makes a cost of
\(1.80\cdot10^{-7}\) on omitted electric states
sufficient for a positive ratio decision at beta 4.
This stage checks a tensor building block for that
task. The next stage will need a separate registration
for bounds on the complete omission.

Take the [L2a](../widecube/design.md) graph through
degree 28, retaining only its words for this stage.
For a fixed axis, the four parallel edges have
connector labels \(r=(r_{00},r_{10},r_{01},r_{11})\)
in order \(y+2z\). At the near face use
\(x=(A_0,A_1,B_0,B_1)\), with \(A_z\) horizontal and
\(B_y\) vertical. At axis 0 this is \(r=(j_0,\ldots,j_3)\)
and \(x=(j_4,j_5,j_8,j_{10})\). At each r take the
union of all near-face patterns in the retained words.
The far-face set and the other axes in their cyclic
charts must give the same list by geometric symmetry.

For each unordered pair \(x\le w\) in the list for r,
intersect the four integer SU(2) tensor-product ranges
\(s=|x_e-w_e|,|x_e-w_e|+2,\ldots,x_e+w_e\).
For all surviving s including any zero matrix elements
output the reduced rational
\[
  |\langle w|\chi_s(U_{\rm face})|x\rangle|^2 .
\]
The ket and bra here refer to a face transition
between normalized spin-network states. The opposite
face is held fixed at an admissible choice, with no
degree restriction during the multiplication. The
spectator labels do not enter the resulting scalar.
All labels use twice-spin units. Sort by the four-digit
strings r, x, w, then numeric s. Emit these four fields
followed by numerator and denominator.

## Independent reductions

* Use the signed K5c1 one-face fundamental action with
  corner labels \((A_z,B_y,r_{y+2z})\). Form
  \(\chi_{s+1}=\chi_1\chi_s-\chi_{s-1}\).
  For work limits, an intermediate link at step k can
  never exceed \(7+k\), and must be no larger than
  \(7+14-k\) to return to any allowed label by step
  14. Only suppress terms outside both-step reach,
  never truncate at the external degree. The metric
  is the product of the four moving link dimensions
  divided by the four K5c1 corner norm factors. Square
  the rational coefficient and multiply by target
  divided by source metric.
* The other reader via Pi uses the factorial Racah
  formula for the Wigner \(6j\) square. With \(d_a=a+1\)
  and i,j incident labels at one corner, primes denoting
  target labels, its prediction is
  \[
  \prod_{e\subset P} d_{x_e}d_{w_e}
  \prod_{v\in\partial P}
   \begin{Bmatrix}
       i/2&j/2&r_v/2\\ j'/2&i'/2&s/2
   \end{Bmatrix}^{\!2}.
  \]
  This computation does not call the character
  recurrence or use the signed data.

## Decision

Use one niced desktop CPU with the first binary and
an independent niced Mac CPU with the spinor binary.
Require all square records and their ordering to
agree bytewise. Predict every squared magnitude at
most one, identity at s=0, and one for every allowed
transition at r=0000. Require a nontrivial negative
control at s=1 where omitting the metric conversion
changes the result. Check every nonzero computed output
inside the external sets has allowed fusion labels.
Check signed symmetry consistency by the metric when
the two directions are available. Report the total
records, strict fractions, zeros, and the largest s.
Retain the failed data and amend the design explicitly
if a test fails. Cross-family agreement is on squares.
Signed cancellations in a Wilson sum cannot be used
without a further check. No spectral claim here.
