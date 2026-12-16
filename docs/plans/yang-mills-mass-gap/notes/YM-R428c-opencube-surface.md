# YM-R428c L3b. A direct adaptive Wilson vacuum lower bound

## Result

On the same open spatial cube as [L2c](YM-R428c-opencube-hopgap.md),
the full, shifted Wilson vacuum eigenvalue at equal
beta 4 satisfies
\[
                 \lambda_0\ \ge\ 4.725577161964\cdot10^{-6}.
\]
This improves the best L2c lower \(4.200384077120\cdot10^{-6}\)
and passes the two other predictions of
[the design](../ledger/evidence/YM-R428c/surface/design.md).
The constant alone gave about \(0.682647\cdot10^{-6}\).
At the other nine couplings the L2c lower remained
stronger. The direct estimate still leaves the
**ratio inconclusive at beta 4**.

The best direct lower after each level at beta 4, in
units of \(10^{-6}\), is rounded down here. The rank
counts invariant trial directions. Link labels on the
twelve electric edges can be larger than the labels
of the trial characters.

| Total face label h | Rank | Vacuum lower |
|---:|---:|---:|
|0|1|0.682646507412|
|1|2|2.163566896465|
|2|5|3.590965532796|
|3|9|4.383729508061|
|4|16|4.657275934832|
|5|23|4.717184775214|
|6|33|4.725577161964|

The direct estimate at rank 9 already improves the
best previous vacuum lower. The old R=32, d=20, J=4
upper for \(\lambda_1\), including the path allowance
but **excluding** the omitted D term, is under
\(4.545\cdot10^{-6}\). This is a cost target only.
An independently valid omitted D cost of at most
\(1.80\cdot10^{-7}\) would suffice for a positive
gap bound with this trial. The existing D cost exceeds
\(7.73\cdot10^{-6}\). The final column of the B records
in `values.txt` omits that cost and cannot support
a gap conclusion.

## Direct Rayleigh comparison

Write \(T=\sqrt D V\sqrt D\), with the same shift,
metric and normalization as L1b. Each finite character
trial \(g\) in [L3a](YM-R428c-opencube-facegram.md)
has finite degree. At the positive couplings tested
every D entry is positive. Thus \(D^{-1/2}g\) belongs
to the physical Hilbert space even though the inverse
is unbounded on the whole space. Its Rayleigh quotient
is the one in the design. In the denominator, the L3a
coefficients grouped by the twelve link labels take
exactly the same inverse multiplier on every word in
the group. Each term is rounded after accounting for
its sign.

For the numerator use the SU(2) class angle \(\theta\)
with \(\chi_1=2\cos\theta\). The single-face character
coefficient of \(e^{\beta(\cos\theta-1)}\) is
\[
 e^{-\beta}(I_i(\beta)-I_{i+2}(\beta))
   = e^{-\beta}(i+1)
      \sum_{m=0}^\infty\frac{(\beta/2)^{2m+i}}{m!(m+i+1)!}.
\]
The first equality to the coefficient follows by
integrating \((2/\pi)\sin((i+1)\theta)\sin\theta\)
against the exponential. The series follows directly
by subtracting the two Bessel series. Multiplication
by the two trial characters and the common sphere
character j gives the two fusion sums of the design.
The vertex and edge contraction is L3a (1). Holding
the first tuple fixed and multiplying by orbit size
is exact because the second tuple ranges over a full
orbit and the six factors are invariant under simultaneous
cube permutations. The other implementation uses
counts of face-pair patterns.

To check the infinite sums, the Bessel series ratio
after the first omitted term is at most \(4/(82\cdot83)\)
and the exponential ratio at most \(4/162\). Twice the
first omitted term is an upper bound on either tail.
The exact character coefficient is nonnegative and
at most
\[
   \frac{(\beta/2)^i}{i!}
       \exp[-\beta+\beta^2/(4(i+2))]\le 2^i/i!.
\]
This gives absolute uniform convergence even with
the character dimension. For \(j\ge25\) each of
the six factors uses at most nine terms with
\(i\ge j-4\). Dropping the inverse fourth power from
the sphere formula, the first tail term is bounded by
\((9\cdot2^{21}/21!)^6\), and the subsequent ratio
of the majorant is at most \((2/22)^6\). The total
times \(10^{45}\) is strictly below one. Hence
one grid unit per ordered tuple pair suffices.
No approximation of magnetic excursions is used.

## Verification and scope

The experiment was registered at `44b2100f`. The
paired interval readers at `e551cb7a` matched on
**5,610 symmetric matrix records**. The desktop used
fraction-free elimination on integer midpoint matrices
and checked the solution against each original system.
A deterministic rounding produced 350 candidate vectors.
The second reader verified the directed quotients of
these nominated integer vectors, including signs, and
all ten comparisons with L2c. It did not need to
regenerate the iteration or assume its convergence.
Both secondary readers were written independently
through Pi with Kimi K3.1 Pro. The second matrix
and quotient calculations ran on one ARM64 Mac CPU.
The first ran on one desktop CPU. Both were released.

The result uses the finite cube graph and its transfer
identification. In particular the sphere identity
uses exactly two opposite incidences per link. A
periodic three-dimensional spatial lattice has more
incidences and requires another contraction. No spatial
volume or continuum claim follows.

## Replay

Use SRC for the absolute `ledger/evidence/YM-R428c/surface`
directory. Set GRAM to the L3a output directory and
OLD to the L2c output directory. Register resources
before replay. Run the second readers on the Mac with
the indicated files and return each result before
its comparison. The report displays integers on a
\(10^{-18}\) grid. Full trial quotients use
\(10^{-45}\).

```sh
for r in 24 28 32; do cp "$OLD/r$r/bounds.txt" "old$r.txt"; done
python3 -I -B "$SRC/matrices.py" "$GRAM/primary.txt" >matrices.txt
python3 -I -B "$SRC/counters.py" "$GRAM/other.txt" >other-matrices.txt
cmp matrices.txt other-matrices.txt
python3 -I -B "$SRC/trials.py" old24.txt old28.txt old32.txt >values.txt
python3 -I -B "$SRC/check_trials.py" other-matrices.txt vectors.txt old24.txt old28.txt old32.txt >other-values.txt
python3 -I -B "$SRC/trials.py" report >report.txt
sha256sum -c "$SRC/results.sha256"
```
