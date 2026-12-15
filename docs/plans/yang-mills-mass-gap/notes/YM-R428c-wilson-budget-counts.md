# YM-R428c L6g. Exact adaptive basis counts at counter dimensions 32, 64 and 96

## Main result

For \(q=6\), spatial side \(L=12\), \(\beta=2.3898\),
the best tested shared budget retains a space of
effective size **170.24815 states per link** before
Gauss projection. The comparable rectangular scheme
uses 1,785. This is a factor of 10.48 on the geometric
mean per link. The stretch target below 96 **failed**.
A counter of dimension 96 and a physical link space
of dimension 96 are different resources.

The bound assumed here is the joint moment of
[L6e](YM-R428c-wilson-block-budget.md). In the ordinary
transfer \(T=\sqrt V D\sqrt V\) it targets at most
\(2^{-10}\) relative electric loss of the **full** trace
through period \(2q\) from period two, and the same
loss of powers of ordered levels above \(e^{-1}\lambda_0\).
This is conditional on the proof. The calculation itself
is an exact contraction of the admissibility constraints
of the basis. The Wilson trace, gauge-projected
dimension and a mass gap were not evaluated.

| q | Beta | Rectangular | D=32 | D=64 | D=96 |
|---:|---:|---:|---:|---:|---:|
| 6 | 2.3898 | 1,785 | 271.616 | 208.739 | 170.248 |
| 16 | 1 | 1,785 | 111.882 | 78.601 | 54.087 |

At \(q=16,\beta=16\) even the best tested value was
3,005.53. The predicted signs at beta one and sixteen
both hold. The six R22 planning rows improved by factors
from 11.01 to 13.97. D=96 minimized the registered count
in every row. Comparisons are within the same error
criterion. Earlier [H](YM-R428c-wilson-network.md)
uses another representation and a different target,
so these improvements apply to the L6g reference alone.

## Encoding

Use the [registered thresholds](../ledger/evidence/YM-R428c/budget/design.md)
and [clarifications](../ledger/evidence/YM-R428c/budget/clarifications.md).
Each m-link block lies in one of 24 link classes.
The dyadic rounding charges every link separately in
the reference and in the independent high-spin cap.
It charges every block separately for the overflow
test. The adaptive thresholds split the error in half.
For cost \(c_n\) the tensor for a link adds \(c_n\)
to a counter with D possible values and discards
overflow. It carries all \((n+1)^2\) states of the
spin and updates the accumulated center sign by
\((-1)^n\). If the resulting even and odd dimensions
are \(N_+,N_-\), the reported effective size is
\((N_++N_-)^{1/m}\). This sign is a block statistic.
It is not the three-component spatial flux label.

The winning \(q=6,\beta=2.3898\) case uses m=72,
\(z=21/16\), D=96 and \(J(0)=J(1)=16\).
The maximum permitted one-link dimension is still
1,785. All decisions about roots use integer
cross-powers, and rounded decimal roots are for
display only.

## Verification

* The design is at `89145a79`. The programs and
  clarifications are at `00995c43`. CUDA input and
  independent builds were pinned at `ad68571a`.
* The RTX 3060 and laptop RTX 3070 propagated the two
  parity counts directly. The 126,582 modular channels
  were identical on the two devices. In each channel
  the total one-site multiplicity is below \(2^{30}\)
  and each incoming residue below \(2^{31}\), so a
  parity dot product fits in 61 bits. The final
  sum over at most 96 counter states fits as well.
* On ARM64 the independent local Qwen function in
  `paritypower.py` used binary powering at signs
  \(+1,-1\) in unrestricted Python integers. Its
  first complete function was frozen unedited. Codex
  supplied the separate recurrence for the characters,
  the driver and the comparison. This is an independent
  arithmetic route with shared review of the design.
* The costs, caps and 13,684 parity counts on 6,842
  rows including two controls all agreed. Each product
  of distinct verified primes exceeds the corresponding
  rectangular count, so agreement determines the exact
  integer. The three deliberately broken multiplicity
  and parity choices disagreed on the controls.

See `ledger/evidence/YM-R428c/budget/`. With output
in a scratch directory run `grid.py`, compile
`mask.cu` in C++17 mode for sm_86 and run the binary
on each device with arguments `input.bin desktop.bin 0 "RTX 3060"`
or `input.bin laptop.bin 0 "RTX 3070"` using the
appropriate CUDA device index. Run `other.py >other.txt`
independently and `check.py >report.txt` with all
outputs together. In the selected tables a zero
threshold column means none of 32, 64 and 96 strictly
exceeds the effective size. Full private outputs
are identified by `results.sha256`.
