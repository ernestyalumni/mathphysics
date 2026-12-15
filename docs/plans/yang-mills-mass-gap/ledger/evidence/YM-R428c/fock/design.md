# L5c. Rank versus heat weight in the singlet limit

## Registration

Use the ordered limit in L5b (6135399a). Open spatial
SU(2) Wilson, p/L tending to u and beta/L^10 tending to
infinity. This numerical calculation concerns the limiting
color-singlet oscillator ensemble. L5a and L5b still
require independent source review. The calculation can
be interpreted directly for the Gaussian theory.

Use \(u=1/4,1/2,1,2\). Each nonnegative integer triple k
with at least two positive entries gives
\(\#\{i:k_i>0\}-1\) distinct vector oscillators.
A quantum costs \(\pi|k|\) in the rescaled Hamiltonian.
Project onto total color spin zero. Fix the retained
**total ranks** 1, 7, 32, 64, 96, 256, 1024, 4096.
For each, enclose the sum of the largest weights divided
by the complete singlet sum. Use ties with multiplicity.
Report any unfilled ranks rather than padding them.
Also report the full log trace, entropy from the first
two powers, and the all-color log trace as a control.

## Reduction

1. Include every excitation with total energy at most
   \(8\pi\). Sum distinct terms as integer vectors on
   squarefree radicals. Separate all unequal sums by
   outward integer square roots. Reject an unresolved
   comparison, including to the cutoff. For the primary
   calculation, expand the angular generating function
   for a degenerate radial shell using three magnetic
   weights. Subtract the weight-one multiplicity from
   the weight-zero multiplicity. Require nonnegativity.
2. Compute total weights with the R83 positive difference
   formula using the pinned integer interval library,
   cutoff 96 in each coordinate and order at least 320.
   Include the geometric spatial tail and occupation
   remainder. Carry at least 55 places in the library.
   Widen inputs and outputs before rounding. Require each
   reported retention width below \(10^{-11}\) and a
   strictly positive lower bound. Compare \(u=1/2\)
   entropy to the old interval [1.4830860876,1.4830860877].
3. A second implementation using the symmetric powers
   of a color vector and ordinary integer spin coupling
   must match all included energies and counts exactly.
   Use a separate angular determinant integration on
   the second machine as a floating-point diagnostic.
   Require absolute log agreement within \(10^{-9}\)
   and absolute retention agreement within \(10^{-9}\).
   Have another model family implement independent code
   before freezing both readers. Preserve the distinction
   between an independent reducer and a full proof audit.

## Predictions and decisions

The vacuum has count one. There is no one-particle
singlet. At \(2\sqrt2\pi\) there are six states.
A reader that keeps the zero magnetic weight in place
of projecting must disagree already at \(\sqrt2\pi\).
The color-projected log trace must be strictly smaller
than the all-color one. Retention must increase in R
and in u up to possible display rounding.

Judge the threshold \(99\%\) independently at each u.
Predict rank 96 fails at \(u=1/4,1/2\) and passes at
\(u=1,2\). The target at \(u=1/2\) is the full
normalized trace on the geometry L=2p. A failure
of this global rank target alone says nothing about
a local virtual bond of dimension 96. Neither a pass
nor a failure is a mass-gap certificate.
