# YM-R428c L4d. Quantitative separation on a whole coupling interval

## Result on the single open spatial cube

For the ordinary physical SU(2) transfer with six spatial
plaquettes, twelve spatial links and **every electric
representation included**, the calculation gives
\[
  0<\beta\le4 \quad\Longrightarrow\quad
  \rho(\beta)=\lambda_1/\lambda_0\le0.861398347658,
  \qquad -\log\rho>0.1489.
\]
The time unit is one Wilson lattice step. The estimate is
conditional on the paper proof and earlier lemmas cited
below, pending independent source review. The numerical
records have independent integer reductions. The spatial
sides all have **one** edge. Neither removal of the
spatial regulator nor a macroscopic-volume estimate
follows from this result.

The [registration](../ledger/evidence/YM-R428c/cover/design.md)
tested 26 consecutive closed intervals and 27 isolated
points plus a separate analytic initial interval. The
worst upper comes from [3.975,4]. This does not identify
the actual location of the smallest gap. At the point
beta 4 the ratio itself satisfies
\[
  0.016598060443\le \rho(4)\le 0.823393488531.
\]
The ratio lower target 0.01 passed. The stretch targets
0.75 on the interval and 0.70 at the point **failed**.

## Proof of coverage

For 0<beta<=1/2, a nontrivial physical spin word
has no degree-one support vertex by gauge invariance.
Its support contains a cycle, hence at least four
edges. Each occupied link has multiplier at most
\(I_2(\beta)/I_1(\beta)\) by the ratios in
[L4b](YM-R428c-opencube-rectangles.md). The positive
series gives \(I_2/I_1\le\beta/4\) term by term.
The shifted V is at most one, so min-max bounds the
second eigenvalue by \((\beta/4)^4\). The constant
trial gives a vacuum lower of \(\exp(-6\beta)\)
by Jensen since each face has Haar mean trace zero.
Consequently the ratio is at most 27/4096 on this piece.

On every other interval use indices x<=y in the
[L4a grid](YM-R428c-opencube-grid.md). Let t denote the
temporal argument and s the spatial one, and suppress
the grid-to-argument map in the subscripts. Use K for
the 1922 retained words and R=32 for internal evolution.

1. Lower bounds at (x,y) hold throughout the interval by
   L4b. [L4c](YM-R428c-opencube-twotrial.md) is a direct
   lower on the full operator. A second lower comes
   from the [L2c](YM-R428c-opencube-hopgap.md) low
   transfer at (x,y), subtracting the numerical and
   departure-return costs. The full operator dominates
   this retained transfer spectrally in the second
   sandwich of L4b. Take the larger valid lower on
   each eigenvalue separately.
2. For an upper, split the actual transfer in the second
   sandwich into retained plus positive electric remainder.
   Weyl's inequality costs at most the norm of that
   remainder for either eigenvalue. The L4b table and
   the elementary diagonal bound at y each cover the
   actual omitted cost on the interval when their
   parameter conditions hold. Take the smallest applicable
   upper E. For the retained term only, use L4b at (y,j)
   with any spatial j<=x. At each such comparison the
   L2c finite upper plus the numerical and return costs
   is valid. Taking the minimum over j is valid for every
   coupling in this interval. Add E once.
3. The L2c proof at different arguments uses only the
   diagonal temporal factors at t on the two legs.
   The columns, Poisson survival table and final tail
   use s throughout. The internal and retained projections
   and norm inequalities are independent of these
   choices. All arithmetic uses the directed ceilings
   and floors in that proof and the [registered rule](../ledger/evidence/YM-R428c/cover/design.md).
   Divide each lower by the opposite upper or each upper
   by the opposite positive lower as appropriate.

The union covers the whole range and uses no
interpolation of eigenvalue ratios. The lower energy
bound follows from \(-\log x\ge2(1-x)/(1+x)\) for
\(0<x\le1\). At the worst interval the vacuum lower
exceeds \(4.63067914\cdot10^{-6}\), the excited upper
is below \(3.98885937\cdot10^{-6}\), and the omitted
electric charge in that upper is below
\(0.76168414\cdot10^{-6}\) in the same normalization.

## Controls

Both reductions matched all 404 sufficient-statistic
rows and 404 sets of ordered enclosures. Ten overlapping
cases replayed the previous d=16, J=4 calculation exactly.
All 53 final decisions matched and all interval endpoints
were consistent with the individual point results. The
other statistics and interval programs are adaptations
of the Kimi K3.1 Pro via Pi readers. Kimi also supplied a
separate final decision program.

Keeping the spatial upper comparison fixed at j=x
still covers the full interval. The worst upper rises to
0.861683344013. Only one interval and two points improve
by considering earlier j. At beta 4 the best comparison
for the excited level uses spatial 3.95. Omitting the
L4c direct lower leaves the last **three intervals**
inconclusive, from 3.925 through 4, plus points 3.975
and 4. The direct lower improves the ratio upper on
eight intervals, and improves the ratio lower on every
interval. No claim of necessity for this particular
trial family is intended. The comparison concerns
these cuts and error inequalities.

## Reproduction

Design 9151846f, raw reducers ddc98dc9, decision programs
371ac26e. Use absolute SRC for `ledger/evidence/YM-R428c/cover`,
GRAPH for the K5c1 word graph, ORIG for L1a data, NEW
for L4a and PAST for the R=32 L2c reduction. Use fresh
scratch and claim each host. Run the other statistics
reader on ARM64, using the independently generated low
columns, and return its file before the comparisons.

```sh
python3 -I -B "$SRC/primary.py" "$GRAPH" "$ORIG" "$NEW/desktop.bin" >statistics.txt
python3 -I -B "$SRC/other.py" "$GRAPH" "$ORIG/orbits.txt" "$NEW/mac.bin" >other-statistics.txt
python3 -I -B "$SRC/decide.py" statistics "$PAST/statistics.txt"
python3 -I -B "$SRC/bounds.py" statistics.txt >bounds.txt
python3 -I -B "$SRC/other_bounds.py" other-statistics.txt 32 >other-bounds.txt
python3 -I -B "$SRC/decide.py" bounds "$PAST/bounds.txt"
python3 -I -B "$SRC/decide.py" decide >cover.txt
python3 -I -B "$SRC/check.py" other-bounds.txt "$SRC/../twotrial/summary.txt" "$SRC/../rectangles/cost.txt" >other-cover.txt
python3 -I -B "$SRC/decide.py" report >report.txt
sha256sum -c "$SRC/results.sha256"
```

Each `cover.txt` row is x, y, E, electric id, two
L2c-only lowers, two combined lowers, the two selected
spatial indices, both final uppers, ratio lower and
upper, the fixed-j upper, then the ratio upper and
lower excluding L4c. Eigenvalue units are 10^−45,
E and ratio units 10^−30. Electric id −1 means
elementary, otherwise five times the L4b case plus
its iteration. The shorter `report.txt` gives
outward ratio endpoints in units of 10^−12.
