# YM-R428c L2c. Measured departures resolve the finite cube through beta 3

## What the bound says

The ordinary SU(2) Wilson transfer on **one open spatial
cube** has a quantitative all-spin ratio enclosure at nine
of the ten equal couplings tested. The interval for
\(\rho=\lambda_1/\lambda_0\), in decreasing order on
the complete physical space, bounds the energy gap in
temporal lattice units by \(-\log\rho\), reversing the
endpoints. At \(\beta=2.3898\) the previous procedure
gave \([0,1]\). With the extra hop the upper endpoint
is 0.158240 even at unchanged internal degree 24.
With degree 32 the interval is contained in
\([0.01941970,0.07642708]\).

Two reductions matched all 840 rows of sufficient
statistics and 840 interval decisions. The following
table gives outward enclosures intersected over all
tested cuts, including [the earlier L1b result](YM-R428c-opencube-isogap.md).
Every displayed upper is achieved up to rounding already
at R=32. The best cut there at 0.5 has \((d,J)=(20,5)\)
and 8,168 states. All other nontrivial R=32 upper
endpoints use \((20,4)\) and 8,114 states. The internal
degree R differs from d, the external total label cutoff.
J is maximum twice-spin on a retained external link.

| Equal beta | Lower ratio | Upper ratio |
|---:|---:|---:|
|0.5|0.000227358181|0.000229184047|
|1|0.002965601992|0.003351482393|
|1.5|0.010455827969|0.016772205624|
|2|0.018197254976|0.048039891374|
|2.25|0.019778299208|0.066822466215|
|2.3898|0.019419704329|0.076427079728|
|2.5|0.018321612074|0.083383765120|
|2.75|0.011960559792|0.099563959048|
|3|0.000434554827|0.129356541817|
|4|0|1|

These are discrete tests with no assertion for the
intervening couplings. The lower bound on the ratio
becomes very weak at 3. The interval at 4 is inconclusive.
No physical scale has been set. The result assumes the
transfer and recoupling identities in K5c1, L1a and
L1b. The arithmetic has independent reproductions.
It does not test growing spatial volume or decreasing
spatial mesh.

## Paired error comparison

Hold \(\beta=2.3898,d=20,J=4\) fixed. Values use
the common shifted scale in L1a. Round all upper costs
up and vacuum Rayleigh values down.

| Internal treatment | Path upper | Vacuum trial lower before errors | Ratio upper |
|---|---:|---:|---:|
|R=24 boundary projection|0.000040829386|0.000045209811|1|
|R=24 actual departure|0.000003475828|0.000045209811|0.164175|
|R=28 actual departure|0.000000335706|0.000045321370|0.083633|
|R=32 actual departure|0.000000028409|0.000045333763|0.076428|

The first two rows use **identical** low matrices,
arithmetic budgets, omitted electric cost and finite
trial statistics. The reduction in path cost exceeds
a factor 11.746 at R=24. At R=32 it exceeds a factor
1,437 relative to the original charge. This comparison
does not validate the smaller value from deleting the
allowance. Such deletion would have changed 17 decisions
at R=24 at the strict ratio threshold one. The unchanged
omitted electric cost here is at most \(5.499\cdot10^{-9}\).

Across the 280 paired cuts per R, every path allowance
decreased compared with L1b. No decision was lost at
the three registered strict thresholds. The entries
below count passing cases, with additional passes versus
L1b in parentheses. Each column has 280 tests and the
remainder missed that threshold. These are dependent
tests on the same graph.

| R | Ratio below 1 | Below 1/2 | Below 1/4 |
|---:|---:|---:|---:|
|24|167 (+41)|152 (+44)|137 (+33)|
|28|184 (+58)|168 (+60)|153 (+49)|
|32|184 (+58)|170 (+62)|160 (+56)|

At 4 with R=32 and the same external cuts, the omitted
electric allowance is \(7.731\cdot10^{-6}\) rounded up.
Even eliminating that term alone would leave
\(L_0=6.0830\cdot10^{-6}\) approximately against
\(U_1=0.5614\cdot10^{-6}\) and a two-sided path
allowance \(3.9833\cdot10^{-6}\) rounded up. The
path term alone exceeds half the finite separation.
This motivates a direct vacuum comparison and a
separate bound for the high electric sectors.

## Why the correction remains valid

Use the proof of [L1b](YM-R428c-opencube-isogap.md)
with general R. In the first-exit, last-return
decomposition the middle operator is the full \(A^j\),
including all additional crossings. With
\(B=K\sqrt D\) the precise endpoint factors are
\(C_R A_R^k B\) and its counterpart at the other end.
[L2b](YM-R428c-opencube-onehop.md) supplies their rounded
columns at **step k+1**. The exterior group sums give
the norm bound from L1a (2). The true column correction
is at most \((c_R k+h_R)/Q\). Weighting each column
and applying the Hilbert–Schmidt estimate gives the
second ceiling in the registered \(m_k\). Replacing
the exact diagonal square roots by the lower integer
weights costs at most \(2/H\) on the true contraction.
The k=0 operator is zero on these inputs by locality.
The full Poisson survival sum and its tail in L1b
then hold unchanged. The weighted low matrix rounding
cost uses \(z_R\) from L2b. Nothing in this argument
uses a positive sign of the difference of exponentials.

The separate electric comparison applies in the
\(\sqrt V D\sqrt V\) ordering. The same degree-26
balanced word and the exact omitted states through
degree 24 cover all labels outside K even when the
internal power calculation uses a wider graph. All
ordered spectral comparisons and the six face trial
lower estimates are the ones of L1b. The interval
intersection was nonempty at every beta.

## Reproduction

[Registration](../ledger/evidence/YM-R428c/hopgap/design.md)
`ba2d24ff` and reducers `c3237f61` preceded the
reductions of the accepted L2b files at `57b5eb6a`.
The two readers are adaptations of the L1b programs.
The second statistics and decision programs were
originally written by Kimi K3.1 Pro via Pi. The
step-zero layout and constants were adapted here.
The first desktop invocation lacked the graph path
and returned an empty output. It was rerun with the
explicit path and unchanged source. All three Mac
tables and all three desktop tables matched. The
interval stage used one niced desktop core. All
machine claims have ended.

Use SRC for the absolute `ledger/evidence/YM-R428c/hopgap`
path. GRAPH is the K5c1 binary, OLD is the L1a output
directory, BASE is the L1b output directory and RAW
is the root of the three L2b outputs. Claim resources
before replay. Run the second raw read on the ARM64
machine and return its results before comparison.

```sh
for r in 24 28 32; do
    mkdir "r$r"
    cd "r$r"
    python3 -I -B "$SRC/primary.py" "$GRAPH" "$OLD" "$RAW/r$r/desktop.bin" >statistics.txt
    python3 -I -B "$SRC/other.py" "$GRAPH" "$OLD/orbits.txt" "$RAW/r$r/mac.bin" >other-statistics.txt
    python3 -I -B "$SRC/bounds.py" stats "$r" "$BASE/statistics.txt" >gate.log
    cd ..
done
for r in 24 28 32; do
    cd "r$r"
    python3 -I -B "$SRC/bounds.py" bounds "$r" >bounds.txt
    python3 -I -B "$SRC/other_bounds.py" other-statistics.txt "$r" >other-bounds.txt
    python3 -I -B "$SRC/bounds.py" report >report.log
    cd ..
done
python3 -I -B "$SRC/compare.py" >compare.log
sha256sum -c "$SRC/results.sha256"
```

The committed output directory includes `compare.log`
and the three `r*/bounds.txt` tables. Their last two
columns are the inadmissible zero-return comparison
and the valid ungrouped upper bound.
