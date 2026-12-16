# YM-R428c L5c. Total rank in the open singlet limit

## What the trace requires

At spatial side L twice the time p, the best 96 states
retain **61.36%** of the complete limiting trace.
Even the best 4,096 retain **79.07%**. At equal side and
time the vacuum alone retains **99.83%**. The word
"best" includes optimization over the entire spectral
subspace and counts degeneracies separately.

These are calculations in the limiting Gaussian theory.
[L5a](YM-R428c-opencube-gaussian.md) and
[L5b](YM-R428c-opencube-filtered.md) propose the same
limit for open SU(2) Wilson boxes with
\(\beta/L^{10}\to\infty\) and \(p/L\to u>0\).
The joint Wilson limit is conditional on those arguments.
A tensor network of bond dimension 96 need not have total
rank 96. The numbers do not control periodic physical
tuning or continuum mass.

| \(u\) | Vacuum | Rank 32 | Rank 64 | Rank 96 | Rank 4,096 |
|---:|---:|---:|---:|---:|---:|
| 1/4 | 1.16436e−13 | 3.80180e−13 | 5.56137e−13 | 6.86423e−13 | 4.56210e−12 |
| 1/2 | .47597723 | .56077810 | .59489057 | .61361941 | .79074671 |
| 1 | .99831700 | .99967433 | .99983756 | .99988690 | .99999880 |
| 2 | .999999866 | .999999999 | >.999999999 | >.999999999 | >.999999999 |

The registered 99% decisions for rank 96 agree with
all four predictions. The denominator includes all
spatial modes and occupations. A truncated list alone
would overstate retention. As a further lower bound,
Cauchy–Schwarz on the normalized weights gives
\(R_f\ge f^2 e^{H}\), \(H=2\log Z(u)-\log Z(2u)\).
At \(u=1/4\) the calculation gives \(H>58.82\).
At \(u=1/2\), \(H\) lies strictly between
1.4830860876 and 1.4830860877 as in R83.
The latter entropy bound alone is very weak compared
with the measured failure at rank 4,096.

## Counting and the total trace

A mode of squared radius s has one-particle weight
\(q_s=e^{-\pi u\sqrt{s}}\). Let \(M_s\) count the
nonnegative triples of squared radius s, each with
multiplicity the positive part of its number of nonzero
entries minus one. Each such copy is a color vector.
The grand product is
\[
 A(1)A(z)A(z^{-1}),\qquad
 A(z)=\prod_s(1-q_s z)^{-M_s}=\sum_{j\ge0}a_j z^j .
\]
Weight zero minus weight one projects to singlets.
The first code expands each shell using stars and bars
on the three color weights. It separates the radicals
of the energy by 40-place outward integer square roots
and checks every adjacent pair, including nonsinglets.
This gives 221 distinct singlet energies through
\(8\pi\), including 18,079 states. There are three
spurious weight-zero one-particle terms at
\(\sqrt2\pi\) before projection and none afterward.
The first excited singlet count is six at
\(2\sqrt2\pi\).

For the denominator we use R83's positive formula
\[
 Z=\tfrac12 A(1)\left(1+\sum_{j\ge0}(a_j-a_{j+1})^2\right).
\]
In the finite box of coordinate indices 0 through 96,
the logarithmic derivative determines the coefficients
through order 384. Since \(2\max q_s<1\), the coefficient
bound \(a_j\le A(2)2^{-j}\) controls the omitted squares.
The omitted spatial factors multiply the angular integrand
by positive terms at most their values at angle zero.
The total singlet sum cannot decrease on adding modes,
as the old singlets tensored with the new vacuum remain.
With \(x=e^{-\pi u}\), the log increment is bounded by
\[
 18\sum_{j\ge97}(j+1)^2 x^j/(1-x^{97}).
\]
There are at most \(6(j+1)^2\) copies at maximum
coordinate j. All numerator prices and these denominator
bounds use the R83 directed integer library at 55 places.

The second calculation enumerates individual species.
Occupation n carries spins \(n,n-2,\ldots\) down to
zero or one. Every intermediate total spin is retained.
The Mac calculation gives exactly the same integer table.
Its angular midpoint integration is a floating-point
cross-check. Across all 44 comparisons the largest
absolute difference to either directed endpoint was
below \(5.04\,10^{-13}\). The first local model draft
incorrectly projected at intermediate steps and was
discarded before freezing. Both replacement kernels in
`color.py` are from local Qwen. The surrounding driver
sorts the radii before filtering and applies the log to
the returned integral. The primary source, wrappers and
reconciliation are by Codex. Independent paper audit
remains separate.

## Files

The [registration](../ledger/evidence/YM-R428c/fock/design.md)
is at `7f9eb7e7` and the source at `85e31e16`.
In `ledger/evidence/YM-R428c/fock/` run
`python3 -I -B singlets.py >intervals.txt` and
`python3 -I -B independent.py >angular.txt` in
separate output directories if desired, then place
both text outputs and the two level tables together
for `python3 -I -B check.py`. Resolve scripts by
absolute path when using another directory. The first
script imports `YM-R83/gaussian_gluing.py` in its
checked-out tree (library revision `11feed65`).
Fields h in the tables mean \(u=h/4\). Use
`intervals.txt` for decisions, as `report.txt` rounds
the summaries for display.
