# YM-R428c L4b. A two-parameter comparison for Wilson spectra

## Coupling rectangles

Use the ordinary shifted convention in
[L3d](YM-R428c-opencube-pairtail.md), temporal parameter t
and spatial parameter s. The following comparison applies
on any fixed finite graph with finite nonnegative Wilson
couplings and any fixed electric reducing subspace (a
projection commuting with every D). Denote the restriction
of the temporal diagonal to this subspace, extended by
zero, by \(D_P(t)\). Write
\[
 T_P(t,s)=\sqrt{D_P(t)}V(s)\sqrt{D_P(t)},\qquad
 \widehat T_P(t,s)=\sqrt{V(s)}D_P(t)\sqrt{V(s)}.
\]
These two positive compact operators have the same ordered
nonzero eigenvalues including multiplicities. Use zero
padding at finite rank. In this note eigenvalues are in
decreasing order, starting at zero.

For integer \(n\ge1\) define a probability density proportional
to \(e^{tu}(1-u^2)^{n-1/2}\) on \([-1,1]\). By
[NIST DLMF 10.32.2](https://dlmf.nist.gov/10.32.E2)
the normalizing integral is a constant times \(t^{-n} I_n(t)\).
Differentiating the logarithm, using
[DLMF 10.29.4](https://dlmf.nist.gov/10.29.E4) at k=1,
gives mean \(I_{n+1}(t)/I_n(t)\). Its derivative is the
variance, strictly positive for finite t. The ratios are
nonnegative, with limit zero at t=0. Every normalized
link multiplier \(I_{j+1}/I_1\) is the product of the first
j ratios, including the empty product for j=0. Hence
\(D_P\) increases with t in form order. Pointwise,
\(V(s)=\prod_f\exp(s(\mathrm{Tr}(U_f)/2-1))\)
decreases with s. Use the first monotonicity on
\(\widehat T_P\) and the second on \(T_P\). Min-max gives
for \(a\le\beta\le b\)
\[
 \lambda_j(T_P(a,b))\ \le\
 \lambda_j(T_P(\beta,\beta))\ \le\
 \lambda_j(T_P(b,a)).
\]
This is an order statement on each eigenvalue. No
monotonicity of spectral ratios is assumed.

## An application to discarded electric labels

Decompose the **second** sandwich additively into
retained, finite omitted and far omitted contributions.
Use complete physical representations on one open cube.
For the 1922 retained words of degree at most 16 all
twice-spins are at most 4. There are 97862 other words
through degree 28. The [registered calculation](../ledger/evidence/YM-R428c/rectangles/design.md)
uses the opposite-face matrix bound on those other words,
and balancing for the entire far tail, with electric and
magnetic arguments chosen separately. Each entry below
bounds the cost \(\|\widehat T_G\|+\|\widehat T_{\rm far}\|\)
for the whole indicated interval. Values are rounded up.

| Spatial lower | Temporal upper | Cost upper in units of 10^−6 |
|---:|---:|---:|
|0.5|3|0.925871072|
|2.5|3.5|0.435415616|
|3|4|1.205765196|
|3.5|4|0.880467618|
|3.75|4|0.761684139|
|4|4|0.663834238|

All 30 positive-row results agree between the grouped
calculation and the independent Kimi K3.1 Pro via Pi
ungrouped contraction. Each best trial was the fifth
and improved on the elementary electric bound. The
registered 3.5 to 4 target was 1.3 in these units.
The last row reproduces all five L3d data lines at the
same cut.

For a subinterval the retained eigenvalue upper may
use a different spatial lower endpoint than the
omitted costs. This follows by applying min-max at
the **actual coupling** to the additive decomposition
first. Bound each resulting quantity separately
over the desired interval. Applying the omitted costs
to a retained comparison point outside their validity
range would not justify the same step.

## Reproduction

Registration 9c2a1de2 and programs 82f93bf3 preceded
the reductions. SRC is the absolute path to
`ledger/evidence/YM-R428c/rectangles`. Use the wide
word data WIDE from L2a, and squares REC from L3c.
Claim the machines, run the first program on the
desktop and the second on ARM64, then compare locally.

```sh
python3 -I -B "$SRC/compare.py" "$WIDE/desktop.bin" "$REC/squares.txt" >cost.txt
python3 -I -B "$SRC/full.py" "$WIDE/mac.bin" "$REC/other.txt" >other-cost.txt
python3 -I -B "$SRC/check.py" "$SRC/../pairtail/cost.txt" >report.txt
sha256sum -c "$SRC/results.sha256"
```

The two CPU calculations used about 40 and 76 seconds.
Claims are released. The table is a cost on the
finite cube. It does not suffice to bound a gap.
