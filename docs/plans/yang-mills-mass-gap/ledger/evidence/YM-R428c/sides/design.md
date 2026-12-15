# L5e. Thermal ranks in the finite open Gaussian comparison

## Question and domain

On the open cube with L equal to 8, 12, 16, 32, 64 or 128 and
period p=L/2, how much does the finite dispersion change the
smallest complete color-singlet rank needed for thermal fidelity?
Follow L5c and L5d with the **finite** Gaussian transfer appearing
in L5a. Include the vacuum. Neither periodic gauge data nor an
interacting spectrum is being computed. The side lengths use the
same numbers as six seed geometries solely to communicate scale.

## Freeze before measuring

Use all nonnegative triples up through L, with
\(m=(\#\{i:k_i>0\}-1)_+\) vector species each. Take

\[
 y_k={2L\over\pi}\operatorname{arsinh}
       \sqrt{\sum_i\sin^2{\pi k_i\over 2(L+1)}}.
\]

Thus the price at our time is \(e^{-\pi y_k/2}\). Round every
occupied \(Hy_k\) both ways, H=8192. Generate sorted orbits with
R83 outward intervals, writing the integer spectrum and total
singlet trace enclosures. Independently verify the bins with
direct MPFR inverse hyperbolic sine and directed rounding.
Require agreement in every nonzero orbit, total species count
\(2L^3+3L^2\), strictly positive bins, strict separation from
integer boundaries, first multiplicity three and exactly six
states in the first populated singlet bin above the vacuum.

For each energy rounding count all states through bin \(64H-1\).
Use six distinct primes above \(2^{29}\) supporting roots of
order \(2^{20}\). Reuse the two L5d algorithms, Newton in color
weight with NTT convolutions and the angular determinant over
64 points using FLINT. Require the maximum degree plus one to
lie strictly below 64. Require byte-identical modular results
in every bin and channel, exact root order, primality and the
reconstruction bound below. The two spectra need not have the
same ordering of microstates. Use decreasing rearrangement
separately in each, as in L5d. Compare rank and CRT results
with the previously frozen independent offline Qwen functions.

## Complete tail test

Write Z for the true sum and Zup, Zdown for the two rounded
sums. Here 'up' means rounding the energy up, giving lower
weights. Use R83 positive singlet summation for all three sums
with the infinite occupation tail included. Check
\(Z_{\rm up}\le Z\le Z_{\rm down}\) by separated intervals.
All multiplicities reconstructed below cutoff, including
their sum, are at most \(e^{32\pi}Z_{\rm down}\).
Require strict domination by the product of six primes.

Use L5d directed integer price powers at 240 decimal places.
Bound the up and down **omitted** traces by subtracting the
retained prefix from the corresponding complete rounded sums.
For the necessary rank require
\(S^\uparrow_r \ge Z^\uparrow_{\rm lo}-(1-f)Z_{\rm hi}\)
using an upper price endpoint for the retained prefix.
For the sufficient rank require
\(S^\downarrow_r \ge Z^\downarrow_{\rm hi}-(1-f)Z_{\rm lo}\)
using a lower price endpoint. Here S is the unnormalized
prefix. The directions refer to the small numerical error
after the energy rounding. Report the least integer satisfying
each, including partial multiplicities at ties. If a computed
prefix is too short, record a one-sided result, with no upper
rank extrapolation. Independently bracket the true top 96
retention from rounded prices. Report the residual at the
cutoff without subtracting it twice.

## Decisions and predictions

Use f = .90, .95, .99 and .999. Require increasing ranks with
f, noninverted bounds, and no arithmetic mismatch between the
reverse discarded sum and forward prefix thresholds at adjacent
ranks. Require all complete rounded denominators to enclose
or exceed the corresponding truncated sums in the appropriate
direction. Target a factor below 1.03 per bracket and both
uncomputed tails below \(10^{-5}\) of the true sum.

Predict that every finite side requires a higher 99% rank
than L5d at u=1/2, that it decreases strictly along these
six sizes, and that L=8 needs more than ten times the limiting
rank. Predict that retained mass at rank 96 grows toward the
L5c limiting value from below. Count only strictly disjoint
intervals as support. Mark failures or overlaps explicitly.
No monotonicity between tested sizes is assumed.

Run the L=8 and 128 prime-zero controls in both directions
before the full acquisition. Reuse matched pilot files unchanged.
Freeze sources before running each stage. Allow one niced CPU
on each of desktop and laptop, no GPU. Use fresh ym-mon and
STATUS claims. Keep modular files on Expansion and commit hashes
and compact summaries. Respect the usage checkpoint. If cut
short, report only complete verified sides, then hand off the
other channels for continuation.
