# YM-R498. Exact shell-certificate precision on synthetic spectra

## Result

The two reductions agree on 114 common fields and enclose the six
positive Gamma shell masses independently. Eleven of twelve preregistered
predictions hold. The shifted Gamma bound at degree 4 is \(0.0577684\),
above its predicted ceiling \(0.01\).

At degree 128 the shifted Gamma central bound is \(3.71935\times10^{-17}\).
Independent absolute moment intervals of radius \(2^{-512}\) add
\(1.24033\times10^{23}\) to it. An absolute error budget \(10^{-3}\)
at this degree requires moment radius at most \(2^{-599}\) when rounded
down to a power of two. The unshifted central bound is \(1.99849\) for a
true shell mass \(0.00114105\). A point of mass \(2^{-40}\) at energy
difference \(-\log(3/2)\) contributes \(7.01745\times10^{94}\) to the
bound while its shell mass is exactly zero.

## Labels

Exact recurrence, binomial, moment and enclosure comparisons are
**reproduced**. The two algorithms have common Codex-family authorship.
An independent model-family review is pending.

## Evidence

The [registered design](../ledger/evidence/YM-R498/design.md) precedes
the exact source freeze. The integer and rational reductions run from
repository root with standard-library Python.

```sh
evidence=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R498
python3 -I -B "$evidence/recurrence_reader.py" > "$RUN/recurrence.jsonl"
python3 -I -B "$evidence/binomial_reader.py" > "$RUN/binomial.jsonl"
python3 -I -B "$evidence/compare.py" "$RUN/recurrence.jsonl" "$RUN/binomial.jsonl"
```

The raw per-degree rational rows use hexadecimal numerator/denominator
tokens. Hashes of the two output files and the compact comparator
receipt, in the same order, are

```text
a5606ca2a723aecaef8ce21b555b2e21a69589d2e94e56c91fdeb235ec939812
aa693db88b3faae68a93202e95a426fad0e8dc7fc96049cf516950c22d84ae0b
140e5a4366e4036f66f2da2077929d953395519c9d5d59afdfa39a0dc935bfda
```

Decimal table entries are rounded for display. All checks use exact
numbers and interval intersections.

| Degree | Unshifted true shell | Unshifted bound | Shifted bound | Point contribution | Minimum bits for \(10^{-3}\) |
|---:|---:|---:|---:|---:|---:|
| 4 | \(0.00516902\) | \(0.0664243\) | \(0.0577684\) | \(2.57981\,10^{-10}\) | 21 |
| 8 | \(0.00237224\) | \(0.0205653\) | \(0.00574388\) | \(1.11659\,10^{-7}\) | 37 |
| 16 | \(0.00160664\) | \(0.0137153\) | \(0.0000933320\) | \(0.0815886\) | 71 |
| 32 | \(0.00132153\) | \(0.0211521\) | \(1.74018\,10^{-7}\) | \(4.27146\,10^{11}\) | 143 |
| 64 | \(0.00119833\) | \(0.0956946\) | \(1.83983\,10^{-11}\) | \(4.05940\,10^{38}\) | 293 |
| 128 | \(0.00114105\) | \(1.99849\) | \(3.71935\,10^{-17}\) | \(7.01745\,10^{94}\) | 599 |

The contributions from interval radii \(2^{-128},2^{-256},2^{-512}\)
are \(26.8851,7.58047\times10^7,1.24033\times10^{23}\) at degrees
\(32,64,128\), respectively. All exceed 1 before adding the central
bounds. The interval-box cost is exact for the registered interval
evaluation. A different certificate can use correlations among the
moment errors or constraints from positivity.

## Scope

The inputs are explicit synthetic positive measures. Use the precision
results to test the design of a physical readout. An upper bound on
actual returned spectral weight requires physical data or a physical
operator estimate on the same interval.
