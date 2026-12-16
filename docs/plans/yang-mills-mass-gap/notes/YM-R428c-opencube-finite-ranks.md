# YM-R428c L5e. Finite open boxes at fixed time ratio

## Comparison

Use the thermal trace of the open Gaussian color-singlet model
at period \(p=L/2\). Count the vacuum and all excited states,
including multiplicities. The six sides match a set of planning
sizes. Each box has its own finite dispersion. There is no
bare-coupling interpolation in the table.

The best 96 complete states capture about **4.21%** at side 8
and **59.09%** at side 128. Even at side 128, reaching 99%
requires between 1.93 and 1.99 times the limiting rank.
The limited size of the box is consequential at fixed time
ratio. The two observables show very different sensitivity
to the same dispersion change.

| Spatial side | Share of the trace in the top 96 | Necessary rank at 99% | Sufficient rank at 99% |
|---:|---:|---:|---:|
| 8 | 4.2086% to 4.2094% | 3,398,932,212,590,118,839,604,050 | 3,448,869,779,973,641,222,833,751 |
| 12 | 22.6376% to 22.6405% | 14,337,654,266,872,517 | 14,462,364,964,246,858 |
| 16 | 35.0242% to 35.0283% | 15,572,493,639,553 | 15,678,368,161,781 |
| 32 | 50.5320% to 50.5371% | 35,769,442,929 | 35,955,352,404 |
| 64 | 56.5273% to 56.5326% | 5,146,282,204 | 5,170,479,944 |
| 128 | 59.0851% to 59.0905% | 2,353,988,629 | 2,364,609,620 |
| Infinite list | 61.3619% to 61.3620% | 1,194,027,117 | 1,213,641,135 |

The limiting row comes from [L5c](YM-R428c-opencube-ranks.md)
and [L5d](YM-R428c-opencube-quantiles.md). A rank is the
dimension of the whole slice compression, allowing partial
multiplicities inside a tie. Local tensor indices are different.
See [all thresholds and exact endpoints](../ledger/evidence/YM-R428c/sides/ranks.txt).

## Dispersion and checks

For an ordered nonnegative triple \(k\) with entries at most L,
put \(S=\sum_i \sin^2(\pi k_i/(2(L+1)))\) and use
\(m=(\#\{i:k_i>0\}-1)_+\) copies of a color vector.
The grid has H=8192 steps per unit of
\(y=(2L/\pi)\operatorname{arsinh}\sqrt S\).
The thermal weight is \(e^{-\pi y/2}\).
Enumerate sorted orbits. For each occupied orbit locate
the proposed lower bin j, then require both strict inequalities
\[
 e^{\pi j/(2LH)}<\sqrt{1+S}+\sqrt S<e^{\pi(j+1)/(2LH)} .
\]
This uses outward R83 intervals. Separately require
\(j<Hy<j+1\) by direct 140-bit directed MPFR evaluation
of the inverse hyperbolic sine and cross-check every orbit
size. Check \(2L^3+3L^2\) species at every L.

Use R83 singlet projection with its infinite-occupation
remainder for the original, rounded-up and rounded-down
energies, giving \(Z,Z^\uparrow,Z^\downarrow\).
By the occupation argument of L5d each ordered state weight
is sandwiched between upward-energy and downward-energy
weights. For a retained prefix of size r, let
\(S^\uparrow_r,S^\downarrow_r\) be the corresponding
unnormalized sums in the separately sorted spectra.
The necessary test for retention f is
\[
 (S^\uparrow_r)_{\rm hi}
 \ \ge\ Z^\uparrow_{\rm lo}-(1-f)Z_{\rm hi}.
\]
The sufficient test is
\[
 (S^\downarrow_r)_{\rm lo}
 \ \ge\ Z^\downarrow_{\rm hi}-(1-f)Z_{\rm lo}.
\]
These follow by bracketing the omitted sums rank by rank.
Each full rounded denominator includes its uncomputed tail,
so that tail should not be added a second time.
The top 96 interval instead divides lower and upper prefix
sums directly by opposite endpoints of Z.

Count every singlet through bin \(64H-1\). Each contributes
at least \(e^{-32\pi}\) to its own rounded sum. Thus
\(e^{32\pi}Z^\downarrow\) bounds the total count on either
grid. The code checks the bound against the product of the
six primes. Use the L5d Newton recurrence on the laptop and
the finite-field angular average of the exponential series
on the desktop. Both share the independently verified
integer bin list. Every reported crossing uses both the
direct prefix test and the prior offline Qwen reverse sum.
The two implementations of Chinese remaindering also have
to agree coefficient by coefficient.

## Acquisition and scope

Design de585d41, inputs and series programs 07f14e8d, rank
reducer f21bdbde, four-pilot check c2d937b1. All six sets
of bins agreed. The laptop's single CPU core reached 97–98 C,
so the remaining angular groups were split across three
low-priority desktop cores under dac11f3f. The laptop
completed the Newton series and was released.
All 72 pairs matched byte for byte over 37,748,736 modular
coefficients. All 24 rank intervals had upper/lower ratio
below 1.017, within the registered factor 1.03. Both tail
bounds at every size passed the 1e−5 test. The largest
was below 2.974e−6 of the true sum, at side 8.

All six necessary 99% ranks exceed the limiting sufficient
rank and the side-8 lower bound exceeds ten times the
limiting upper bound. The 99% rank strictly decreases
and the 96-state share strictly increases along these
six sizes, with disjoint intervals between successive
measurements. All six shares lie below the limiting one.
No assertion of monotonicity between sampled sizes is needed.

[Checksums](../ledger/evidence/YM-R428c/sides/results.sha256)
pin the paired series, bin data and summaries. From the
private sides data directory use the committed ranks.py
in isolated Python mode. Building and rerunning the series
from scratch requires the inputs from bins.py, the MPFR
checker and the two C++ readers. Use the four phases pilot,
first, rest, last in a fresh output directory.

The comparison with open Wilson boxes at growing side
requires the fast-coupling assumptions and the operator
estimates of [L5a](YM-R428c-opencube-gaussian.md) and
[L5b](YM-R428c-opencube-filtered.md). These Gaussian numbers
are not finite-beta Wilson certificates. They do not
establish a periodic four-dimensional continuum gap.
