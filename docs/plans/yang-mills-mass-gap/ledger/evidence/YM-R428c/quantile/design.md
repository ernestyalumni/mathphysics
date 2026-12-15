# L5d. Certified quantiles of the limiting singlet spectrum

## Target

Follow L5c `ba7f2169`. How many **complete** states
are needed for 90%, 95%, 99% and 99.9% of the normalized
singlet heat trace when \(u=p/L\) tends to 1/2 or 1/4?
Enclose the least integer ranks, including ties, with
a bound on the contributions of every unlisted state.
The physical interpretation is confined to the limiting
open color-singlet Gaussian ensemble and conditional L5a/b.
This measurement is separate from local link and counter
dimensions. No periodic or continuum claim is intended.

## Precommitted algorithm

Let \(s=k_1^2+k_2^2+k_3^2\), with nonnegative k, and
take \((\#\{i:k_i>0\}-1)_+\) color-vector species for
each triple. Price a quantum at \(\pi\sqrt{s}\).
Use the following parameters, with C in units of pi
and H bins per unit. Keep indices 0 through \(CH-1\).

| u | H | C | v for the tail | prime channels |
|---:|---:|---:|---:|---:|
| 1/2 | 2048 | 64 | 7/20 | 6 |
| 1/4 | 256 | 384 | 1/5 | 18 |

1. Form two spectra by pricing each quantum in integer
   bins, rounding \(H\sqrt s\) down or up. Order by
   total resulting integer energy. The weight lists
   in decreasing order enclose the exact list term by
   term. Equal levels keep their exact multiplicities.
2. Use commuting formal variables x for energy and
   z for magnetic weight. If \(m_j\) counts species at
   bin j, form
   \(A(z)=\prod_j(1-zx^j)^{-m_j}\).
   The required series is the constant coefficient
   minus the z coefficient of
   \(A(1)A(z)A(z^{-1})\), truncated modulo \(x^{CH}\).
   The primary reader computes the coefficients in
   powers of z by Newton's identities and exact modular
   convolutions. An independent route takes a discrete
   angular average of the determinant using finite
   fields and a univariate formal exponential. Include
   at least one extra angular mode beyond maximum
   occupation so no z alias is possible after the
   weight-one correction.
3. Use pairwise distinct primes above \(2^{29}\),
   each supporting a root of order \(2^{18}\).
   Check primality, exact root orders and all input
   schedules. Recover nonnegative counts by Chinese
   remaindering. Prove their range using
   \(\exp(\pi v C)\,Z_{\rm all}(v(1-1/H))\), where
   \(Z_{\rm all}\) includes all three colors. Require
   the product of the primes strictly above the bound.
   Require the two exact polynomials to agree in every
   compared coefficient. Aim for every prime in both
   routes. If a time or memory limit intervenes,
   mark the affected coefficients as incomplete
   cross-checks and specify how many channels passed.
4. The upper bound on the uncomputed downward-rounded
   tail is
   \(U=e^{-\pi(u-v)C} Z_{\rm all}(v(1-1/H))\),
   since each rounded-down one-body energy is at least
   \(1-1/H\) times its exact value. Bound this product
   by outward rounding and a geometric spatial tail.
   Require \(U/Z(u)<10^{-4}\), with the full singlet
   Z from L5c. Use rational endpoints with at least
   210 decimal places for accumulated grid weights.
   For lower rank bounds allow the upward-rounded list
   its full tail allowance \((1-f)Z_{\rm hi}\), ignoring
   its uncomputed part. For upper ranks use
   \((1-f)Z_{\rm lo}-U\) on the downward-rounded list.
   Sum omitted weights backward. Require the resulting
   threshold integers and the inequalities at the
   adjacent ranks to agree with a second model family's
   independently coded rank reduction.

## Decisions, controls and scheduling

Require vacuum multiplicity one, no state at one lowest
quantum, and six states at twice that quantum. Check
the exact low-energy list against L5c below a boundary
that is separated from unresolved levels. Require
all eight reported L5c prefix retentions at each u to
fit their rounded-grid enclosures. Confirm both total
trace brackets, with the tail on the upper side.
Require monotonic ranks across the four targets and
no inverted interval. Detect the spurious single
quantum if the weight-one subtraction is removed.

Predict \(R_{.90}>4096\) and \(R_{.99}>10^6\)
at u=1/2. Predict the rank at 99% exceeds \(10^{30}\)
at u=1/4. Accuracy targets are upper/lower factors
below 1.1 at u=1/2 and below 2 at u=1/4, separately
for each threshold. These are testable predictions.

Freeze the two series codes, channel order and all
rank readers before their measurements. Use one
low-priority core on each of desktop and laptop.
Check a pilot channel for both cases and both
rounding directions against the independent series
before scaling up. Reuse successful pilot files
only unchanged. If a resource or correctness issue
arises, record any revised procedure before rerunning.
Retain raw modular polynomials on Expansion by hash.
Report any partial comparison, adjustments, failed
prediction and the theoretical limits separately.
