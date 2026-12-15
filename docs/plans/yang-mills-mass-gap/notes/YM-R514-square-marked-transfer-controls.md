# YM-R514. Marked transfer errors on the open SU(2) spatial square

## Result

Two directed reductions with actual Bessel input enclosures overlap
on all 44 reported quantities. All 17 registered decisions pass.
The R513 spin buffer improves over the same-period R512 bound in
all three cases with a long pad of eight steps. For \(t=2.3898\),
\(s=1/2\) and eight steps, it reduces the normalized error bound
from \(6.73859\,10^{-4}\) to \(3.12798\,10^{-6}\), about 215-fold.
The directly enclosed normalized marked error at that point is
\(2.50924\,10^{-29}\) or less. With four long steps on the same
input, the same-period bound is tighter than the spin-buffer bound.

The separate positive-order magnetic polynomial approximation gives a
normalized marked error of \(0.246492\) or less at \(t=8,s=2\),
where spin projection in the banded fixture changes its word by less
than \(2.43749\,10^{-25}\). The positive-order envelope for the
magnetic comparison is \(1.19956\). A strong spin-projection result
can coexist with substantial magnetic approximation error.

## Labels

The finite-regulator arithmetic is **reproduced** by two distinct
same-family input and contraction methods. Cross-family review remains
pending. The open-square class-character spectrum and normalization
come from [R79](YM-R79-square-endpoint.md).

## Evidence

The [registered design](../ledger/evidence/YM-R514/design.md)
gives the scalar conventions and the two distinct symmetric layouts.
All spin tests involve a true bounded multiplication operator in the
magnetic-symmetric transfer of the banded fixture. The other four
tests use the R513 positive-order hypothesis in the electric-symmetric
layout, and treat the insertion as a specified bounded operator there.
Each outer cap retains 24 class states. The positive polynomial
\(H_m\) is evaluated with its full intermediate halo before compression.

The primary reader uses positive Bessel series and direct class
multiplication, then entrywise Frobenius differences on a 512-bit
dyadic grid. The other reader uses the Bessel ratio recurrence, the
half-line reflection formula for multiplication, binary time powers,
and the trace pairing for the squared norm on a 640-bit grid. They
share the directed matrix arithmetic. The reports intersect their
enclosures and use exact interval comparisons for the decisions.

```sh
evidence=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R514
python3 -E -B "$evidence/run_controls.py" primary > "$RUN/primary.jsonl"
python3 -E -B "$evidence/run_controls.py" reflected > "$RUN/reflected.jsonl"
python3 -I -B "$evidence/compare.py" "$RUN/primary.jsonl" "$RUN/reflected.jsonl"
```

The receipts in command order have SHA-256 values

```text
4babf680435cbb93e849577db8c67a02a86a4d98495e8891edf844cd0f37492f
c369426b465f2081416f7663dad5aeba3b2af3d3f80ed237b1cb042168c7602d
bbae538a49707812c41ffea3fdcce18483a631d14b2b39ca69a26486801f210a
```

The displayed values are rounded. All the errors and bounds are
divided by the square root of the appropriate common paired trace.

| \(t\) | \(s\) | Long pad | Direct spin error | R512 bound | R513 buffer bound | Direct magnetic error | R513 magnetic bound |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2.3898 | 1/2 | 4 | \(2.50923\,10^{-29}\) | \(1.05943\,10^{-6}\) | \(2.21181\,10^{-6}\) | \(0.00462193\) | \(0.511879\) |
| 2.3898 | 1/2 | 8 | \(2.50923\,10^{-29}\) | \(6.73858\,10^{-4}\) | \(3.12798\,10^{-6}\) | \(0.00685816\) | \(0.675033\) |
| 4 | 1 | 8 | \(1.13530\,10^{-29}\) | \(8.23416\,10^{-4}\) | \(6.41432\,10^{-5}\) | \(0.0318419\) | \(0.833516\) |
| 8 | 2 | 8 | \(2.43748\,10^{-25}\) | \(3.08839\,10^{-3}\) | \(1.77376\,10^{-3}\) | \(0.246491\) | \(1.19956\) |

The magnetic inequality is valid throughout the tested grid. The
last bound exceeds one and is therefore weak as an absolute error
certificate. The actual paired trace deficiencies, the shorter-period
losses, and the positive magnetic trace-ratio comparisons are preserved
in the arithmetic receipts.

## Scope

The exact Bessel inputs describe one open spatial square. The outer
class cutoff is part of the tested finite operator. A physical
four-dimensional estimate would require compatible trace losses and
matched insertions on its own transfer.
