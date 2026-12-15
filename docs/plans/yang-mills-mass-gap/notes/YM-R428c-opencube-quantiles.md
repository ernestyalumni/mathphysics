# YM-R428c L5d. Minimum rank for the complete open singlet trace

## Question and answer

At half the spatial side in time, **99%** of the normalized
open Gaussian trace needs between **1,194,027,117** and
**1,213,641,135** complete states. At one quarter the same
target needs between
**3.55 × 10⁸²** and **1.34 × 10⁸³** states, rounded
outward. The tabulated entries are rigorous
integer endpoints under the projection and interval arguments
below, subject to source review. The integers need not be
sums of whole level multiplicities. Any number of orthogonal
states in a tied eigenspace can be retained.

| Period / side | Trace kept | Necessary rank | Sufficient rank |
|---:|---:|---:|---:|
| 1/2 | 90% | 174397 | 177226 |
| 1/2 | 95% | 3527050 | 3584755 |
| 1/2 | 99% | 1194027117 | 1213641135 |
| 1/2 | 99.9% | 1106902717726 | 1125444746245 |
| 1/4 | 90% | 834812527299176503598163817495122895664884448474008956105581187268728226 | 4809126326822120355402257286528155400990996900341558141514770340398472110 |
| 1/4 | 95% | 3933209001241869705996096852752622078993145629021278307022484192202031548429 | 18796247162861304696845435130326025169742172844791890054852781688442199410326 |
| 1/4 | 99% | 35506164865347252139765751121686321412765747710212865676790597728361285596930463036 | 133809774090013302301691243758709487504444678964241564295728983893072056569031356330 |
| 1/4 | 99.9% | 2920680912605827170833764768490659430106319718517944415274344156202497330273150639215396652 | 9351177305633788339495237545208169747201448858320741143471499065296775793930729023558754157 |

Both the ground state and every excited singlet are included
in the denominator. These ranks count an entire spatial slice.
A network with local index dimension 96 can represent many
more than 96 slice states. This result supports keeping a
tensor description when a flat list of eigenstates is too
costly. It provides no guarantee on the bond dimensions for
such a network.

## Why the bins bracket a true rank

For the [L5c](YM-R428c-opencube-ranks.md) limiting free modes
write each price as \(e^{-\pi u\sqrt s}\), with u the aspect
and s a squared radius. Round each energy in units of \(\pi\)
to either neighboring multiple of \(1/H\). The singlet
subspace at fixed occupation of each spatial species is
unchanged, since the rotations act on the three color
components within it. Hence weights before sorting lie
between the two grid values, with the same multiplicities.
The kth largest weights retain this order by threshold
counting, even if some levels cross or coalesce. The omitted
sum at each fixed rank is therefore bracketed as well.

Let Z be the true normalized singlet sum from L5c. Evaluate
grid weights by 240-place integer intervals, starting from
an alternating series enclosure of the step and multiplying
with directed rounding. For the necessary rank, sum the
upward-energy omitted weights **below** the grid cutoff
with lower numerical endpoints. Test against
\((1-f)Z_{\rm hi}\). For the sufficient rank, sum the
downward-energy omitted weights below the cutoff with
upper endpoints. Test against \((1-f)Z_{\rm lo}-U\).
Here U bounds the entire remaining downward-energy tail
and f is the requested fraction. This controls all omitted
states at the reported crossing because it lies inside
the finite grid.

With energy cutoff C and \(0<v<u\), the upper tail and
a common count bound are respectively
\[
 U=e^{-\pi(u-v)C} Z_{\rm all}(v(1-1/H)),\qquad
 N=e^{\pi v C} Z_{\rm all}(v(1-1/H)).
\]
Use all three colors without projection on the right.
The rounded-down energy is at least \(1-1/H\) times the
true energy, since every single radius exceeds one.
Tilt the weights by v to get both inequalities. The sum
in the second bound counts all states strictly below cutoff.
For the auxiliary log partition function take every label
through maximum component 96 and bound the rest by summing
\(18(j+1)^2 x^j/(1-x^{97})\) from \(j=97\), where
\(x=e^{-\pi v(1-1/H)}\). This uses at most \(3(j+1)^2\)
labels, each with at most two color vectors.

## Exact integer contractions

For grid multiplicities \(m_j\) and formal variables x,z
set \(A(z)=\prod_j(1-zx^j)^{-m_j}=\sum a_l z^l\).
All polynomials are taken modulo \(x^{CH}\).
Extract magnetic weight zero minus weight one from
\(A(1)A(z)A(z^{-1})\). On the laptop the Newton recurrence
for \(a_l\) with modular convolutions gives
\(A(1)(\sum_l a_l^2-\sum_l a_l a_{l+1})\).
On the desktop use the raw Cartesian list and the formal
exponential of the log determinant at discrete angles.
Averaging with \(1-(z+z^{-1})/2\) over roots of unity
extracts the same coefficient. Each angular order strictly
exceeds the maximum occupation plus one. The number-theoretic
transform has room for every product of two truncated series
before truncating again. All series denominators are invertible
in every channel.

Use the Chinese remainder theorem for each coefficient, with
modulus strictly greater than N. Primality, root orders and
the full reconstructed count are checked by the reducer.
A separate reverse sum and incremental reconstruction from
the first complete pair of functions supplied by the offline
Qwen model on the Mac check every crossing and coefficient.
The Newton and angular algorithms were both written by
Codex. The Qwen check concerns integer reduction and ranks.
It is not an independent derivation of the physical model.

## Checks and interpretation

All 48 paired files matched byte for byte. This covers 5,111,808
modular coefficients including zero entries, from 12 series of
131,072 coefficients at u=1/2 and 36 series of 98,304 at u=1/4.
Both reconstructed count tables passed the vacuum and first
multiplet checks, L5c cumulative low levels, all eight L5c
retentions, the total trace brackets, monotonic thresholds
and the independent inverse and rank checks.

| Period / side | H | C | v | Primes | Angular order | Upper tail / Z, rounded up | Upper / lower rank |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/2 | 2048 | 64 | 7/20 | 6 | 64 | 5.54e−9 | 1.0162 to 1.0168 |
| 1/4 | 256 | 384 | 1/5 | 18 | 512 | 4.35e−7 | 3.20 to 5.77 |

All three lower-bound predictions passed. All four factor
targets below 1.1 passed at half time. **All four factor
targets below 2 failed** at quarter time. At 99% the ratio
there is 3.768635 to display precision. The two bins per
quantum give substantial accumulated uncertainty in the
location of a very dense threshold even with a small tail.
A claim of factor-two precision would need a finer or
different enclosure. No predeclared target was changed.

The desktop batch continued through a session restart. Its
temporary release entry was corrected when the surviving
process was found. All files finished without rerunning a
channel. The laptop had completed its independent batch.

Design 676d4f81, polynomial sources 470817b9, four matched
pilot arrays 8b0bd27b, and reductions b9387e8c. See
[the registered procedure](../ledger/evidence/YM-R428c/quantile/design.md),
[integer bounds](../ledger/evidence/YM-R428c/quantile/ranks.txt)
and [array hashes](../ledger/evidence/YM-R428c/quantile/results.sha256).
Large modular arrays stay on Expansion. Run the two batch
programs in a common data directory with separate angular
and newton outputs, then run reduce.py there.

The oscillator evidence is about an open spatial boundary.
The [L5a](YM-R428c-opencube-gaussian.md) and
[L5b](YM-R428c-opencube-filtered.md) comparisons require
fast growth of bare beta. The [short-period law](YM-R428c-opencube-short-periods.md)
describes an asymptotic regime and was not used to infer
any table entry. The periodic continuum gap remains open.
