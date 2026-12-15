# YM-R428c L4c. Adaptive lower estimates for two Wilson levels

The [L3b sphere contraction](YM-R428c-opencube-surface.md)
also estimates the first excited eigenvalue from **below**.
At equal beta 4 on the open spatial cube the registered
pair of the constant and the fundamental face sum yields
a second lower value of \(1.22919\cdot10^{-8}\) rounded down.
Using the last two iterates improves this to
\(1.56279\cdot10^{-7}\) rounded down, a factor above
12.7 using exact integers. The same pair gives a vacuum
lower above \(4.72557716197\cdot10^{-6}\). These are all-spin
lower bounds on the two ordered eigenvalues in the shifted
convention. A ratio also needs upper bounds. The proof
depends on the [face Gram identity](YM-R428c-opencube-facegram.md)
and the sphere formula. None of the argument requires that
the first physical excitation lie in the cubic invariant
space used to choose trials.

## Two-dimensional test

For a coefficient vector z in the 33-dimensional character
space let g be its face function and use the physical trial
\(D(t)^{-1/2}g\). All trial products have finite electric
support and \(t>0\). Their exact numerator and denominator
are A(s) and B(t) as in [the design](../ledger/evidence/YM-R428c/twotrial/design.md).
Twice their H-scaled forms lie between the midpoint-sum
plus or minus the diagonal row widths. Indeed, if E is
the error of the midpoint-sum then
\[
 |z^* E z|\le\sum_{ij}(U_{ij}-L_{ij})|z_i||z_j|
 \le\sum_i |z_i|^2\sum_j(U_{ij}-L_{ij}).
\]
Use the lower numerator and upper denominator. For every
nonnegative threshold v, a direction with nonnegative
compressed \(a-vb\) also has nonnegative true \(A-vB\).
L3a gives independence of the full basis and B is
positive definite. For a pair, \(d=\det b>0\) and
positive diagonal ensure two independent directions.
The larger generalized root supplies at least one direction.
The smaller, if positive, supplies two by diagonalization.
Min-max then proves the two ordered lower bounds, with
negative roots clipped at zero by positivity of the true
transfer. This formulation avoids dividing inequalities
between signed quadratic forms. Only integer square-root
roundings from the design enter the reported values.

Choose the five vectors at the temporal argument, including
the initial constant, and add one pure fundamental-face sum.
The second argument for A can be that same value or the
next spatial grid point. By [L4b](YM-R428c-opencube-rectangles.md)
the latter gives a lower bound throughout the intervening
interval.

## Evidence

[Preregistration](../ledger/evidence/YM-R428c/twotrial/design.md)
13369d4b and programs ee26fa45. The desktop and independent
Kimi K3.1 Pro via Pi ARM64 readers agreed on all 15147
matrix rows and 795 pair evaluations. All 5610 old interval
entries and 50 old full-height trial vectors matched.
All 53 tested second lower values are positive. The
integer decisions at beta 4 meet both the 4.70e−6 vacuum
target and the twofold second-level target.

Each row of `summary.txt` lists i, j, valid pair count,
best vacuum pair and bound, best second pair and bound,
the two (0,5) control bounds and the single fourth-iterate
vacuum bound. Values use H=10^45. All pairs are evaluated
from the same supplied vectors in the independent reader.
Their generation by inverse iteration is a proposal, so
arbitrary vector errors would not invalidate the lower
argument.

For reproduction SRC is the absolute directory
`ledger/evidence/YM-R428c/twotrial` and OLD contains the
L3b `matrices.txt`. Start in fresh scratch, claim the
hosts and stage `second.py` alongside the L3b `counters.py`
on the Mac with the L3a `other.txt`. Return the independent
files to the desktop and pass the generated trial file
to the Mac before its second reduction.

```sh
python3 -I -B "$SRC/lower.py" matrix >matrices.txt
python3 -I -B second.py other.txt >other-matrices.txt
python3 -I -B "$SRC/lower.py" trials "$OLD/matrices.txt" >values.txt
python3 -I -B check_pairs.py other-matrices.txt vectors.txt >other-values.txt
python3 -I -B "$SRC/lower.py" compare >summary.txt
sha256sum -c "$SRC/results.sha256"
```
