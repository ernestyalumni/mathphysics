# YM-R428c K5c6b. Predicting open-cube spectra from other couplings

## Main finding

The SU(2) trial space trained at
\(c=0,1/2,1,3/2,7/4\) passed the primary test at
**every one of the 19 target couplings** and every
tested time from 2 through 256, allowing the degree
and cap to be chosen at each test. Fourteen of those
couplings are outside all the tested training grids.
At \(c=2,p=256\) this family Y succeeds by extrapolation
from smaller couplings. With a maximum link twice-spin
of four, 55 local matrix coefficients and total
degree 20, its certified fractions are
\[
  W_0\ge0.99991346,\qquad W\ge0.99991346,\qquad
  W_X\ge0.99580704,\qquad
  p|\Delta_{\rm trial}-\Delta|\le0.004201.
\]
The first three are respectively the vacuum, full heat
trace and six lowest excited heat weights, using a common
energy reference within each ratio. This is a final rank
of seven on a **single open cube**. The intermediate
subspace has up to 35 physical states. Here c is the
dimensionless spatial coefficient of the continuous-time
Hamiltonian \(H=K-cS/2\), not the isotropic Wilson beta.

Removing the last training node, leaving
only \(0,1/2,1,3/2\), gives no primary pass at that last
point. All fifteen tested choices then definitely fail.
This is a useful limit on extrapolation. Neither family
has a certified strict pass there. There is also **no
certified primary choice at time one** at any target.
A trial failure and a proof of impossibility for every
rank-seven method are different statements.

## Method and provenance

Use the exact integer forms of K5c6a `ae4e5bbf`,
the full-space energy and tail enclosures in K5c2
`fda32e16`, K5c3 `8b9b2c69` and K5c4b `1d0e7e97`.
All thermal claims here are conditional on those inputs.
This is a test of
[eigenvector continuation](https://arxiv.org/abs/1711.07090)
and simpler reuse rules on the fixed 12-link geometry.
The existing Schur probe arrays have a cost. Counting
the final trial states does not charge their acquisition.

The design is `c749d2f7`. For each node and cut the
four representative columns G,A,E,T carry the two scalar
copies, a doublet and a triplet. The treatments are

| Symbol | Training points | How columns are chosen |
|---|---|---|
| D | Target itself | Direct fitted reference |
| F | Nearest point on base grid, lower on ties | Use that snapshot |
| L | Base grid \(0,1/2,1,3/2,2\) | Interpolate each physical column by a quartic |
| T | \(0,1,2\) | Diagonalize in the span |
| X | \(0,1/2,1,3/2\) | Diagonalize in the span |
| Y | \(0,1/2,1,3/2,7/4\) | Diagonalize in the span |
| R | Base grid | Diagonalize in the span |
| B | Earlier K5c4b | Joint polynomial recurrence through order five |

All rules use the Hamiltonian at the target. In the full
spans the specific normalization at each training point
is immaterial, while L needs the physical normalization
of both entries in each bilinear pair. For every rule
keep the lowest two scalar levels plus the lowest E and T
with all their multiplicities. A projection onto these
Ritz vectors compresses H to precisely those diagonal
energies, by the generalized symmetric eigen-equation.
The first excitation is the minimum among all three
positive levels. The choice optimizes within the given
multiplicity allocation for a span. It does not
minimize over all possible allocations or all tensor
network representations.

At link cap one, the multiplet counts in GA,E,T are
\(6,3,2\) for T and \(6,4,2\) for X,Y,R. At larger
caps all requested columns are independent. The exact
dependence at the smallest cap is handled by dropping
only zero Gram pivots. Every trial retains sufficient
rank, and the lowest scalar is always strictly first.

## Exact reduction and checks

The desktop reader formed the real-rooted determinant
by integer polynomial interpolation and counted roots
by translations and Descartes' rule. The independent
Claude Sonnet reader on ARM64 used symmetric inertia
at integer bisection probes. See `review.md` for the
mathematics of the two readers. Both took the original
K5c6a integer tables and positive scales as inputs.
They agreed on all 1,995 rank and energy rows to a grid
of \(10^{-18}\). Using the two K5c4b implementations of
directed exponentials, all 13,965 thermal rows and
2,128 choices agreed. The true energy intervals used
for scoring can be much wider than one grid unit.

The Gram checks, exact roots on the grid, multiplicities,
training-node identities, cap saturation and nested
variational order all passed. The missing-divisor
mutation of L at \(7/8\) was detected. **One control
was invisible at the reporting grid.** At \(c=2\)
in the D trial of degree 20 and cap five, deleting
the scalar Hamiltonian cross entry changes the constant
term of the exact quadratic but leaves the recorded
\(10^{-18}\) endpoints unchanged. The main calculation
retains that entry. Exact symbolic detection cannot
be counted as a grid-level detection. The criterion
is retained for a separate resolution check.

## Decisions

Use both tiers from K5c4b, including the same all-spin
tail bound. The primary requirements are \(W_0\ge.9999\),
\(W\ge.999\), \(W_X\ge.99\) and scaled absolute gap
error at most .01. The strict requirements are
.999999, .999999, .999 and .001 respectively.
The two exponential readers compare the absolute heat
weights of the compression against those of the true
operator using the same energy shift. Renormalizing each
vacuum independently would invalidate \(W_0\) and W.

The counts below allow each family its best available
choice among the registered cuts and caps for that
target and time. The common unseen set consists of all
positive targets **except** \(1/2,1,3/2,7/4,2\).
The word unseen applies to training of the tested
reuse rules. The reference energies were previously
known. D always uses the target, including in the
corresponding comparison subset.

| Rule | Primary, all 133 | Primary, 98 unseen cells | Primary, unseen at p=256 out of 14 | Strict, all 133 | Strict, 98 unseen cells |
|---|---:|---:|---:|---:|---:|
| D, fitted | 114 | 84 | 14 | 87 | 71 |
| F | 37 | 13 | 0 | 18 | 4 |
| L | 114 | 84 | 14 | 87 | 71 |
| T | 101 | 75 | 6 | 46 | 39 |
| X | 113 | 84 | 14 | 87 | 71 |
| Y | 114 | 84 | 14 | 87 | 71 |
| R | 114 | 84 | 14 | 87 | 71 |
| B | 79 | 66 | 9 | 56 | 50 |

Allowing B its extra cap six does not increase its
counts. Counts alone leave L and R tied. At fixed
degree 20, cap five and time 256 on **all 14**
common unseen targets, R gives a strictly smaller
upper bound for the scaled absolute gap error than L.
This compares error bounds and does not prove strict
ordering of the actual errors. Trial energy monotonicity
on nested subspaces alone gives no such gap comparison.

At time 256 the least primary-passing cap for Y across
the three degree cuts is one at \(1/64\), two at the
tested points \(1/32\) through \(3/8\), three from
\(1/2\) through \(3/2\), and four from \(13/8\)
through two. At \(c=2,p=256\), increasing from four
to five uses 91 local coefficients. The table gives
outward rounded intervals or endpoints using that cap
and \(d=20\), or polynomial order five for B.

| Method | Lower W | Interval for \(W_X\) | Scaled absolute gap error |
|---|---:|---|---|
| B | .7903769 | [.5009768,.5030632] | [.45179,.45604] |
| X | .9998826 | [.9832811,.9873760] | [.01258,.01683] |
| Y | .9999144 | [.9958424,.9999897] | [0,.004167] |
| D and R | .9999144 | [.9958528,1] | [0,.004156] |

The upper bound in the X row on the six-state weight
is below the .99 requirement even though the lower
full-trace bound already exceeds .999. All registered
performance forecasts held. One of the grid-level
negative controls missed as described above. These
tests do not establish a coupling interval between
the finite nodes. They give no evidence about the
removal of the spatial mesh by themselves.

## Reproduction

Set SRC to the absolute path of
`ledger/evidence/YM-R428c/continuation`, SNAP to
the output directory of K5c6a, HEAT to the K5c4b
outputs and GRAPH to the graph of K5c1. Use Python
3.10 or newer for the complete replay. Independent
pencil arithmetic also ran on Python 3.9.6.
The source pin is `a8946127`. The files `primary.err`
and `ranks.log` are part of the evidence.

```sh
PARENT="$SRC/.."
python3 -I -B "$SRC/primary.py" "$SNAP/independent.txt" "$SNAP/scale.txt" >primary.txt 2>primary.err
python3 -I -B "$SRC/independent.py" "$SNAP/independent.txt" "$SNAP/scale.txt" >independent.txt
python3 -I -B "$SRC/score.py" spectra >ranks.log
cut -d' ' -f1-4,8-15 independent.txt >other-ritz.txt
cmp ritz.txt other-ritz.txt
python3 -I -B "$SRC/score.py" heat "$GRAPH" >heat.txt
python3 -I -B "$PARENT/heat/thermal.py" "$PARENT/levels/levels.txt" other-ritz.txt "$PARENT/floors/certified.txt" "$GRAPH" >other-heat.txt
python3 -I -B "$SRC/score.py" decide >decide.log
python3 -I -B "$SRC/pick.py" other-heat.txt >other-decisions.txt
python3 -I -B "$SRC/score.py" report "$HEAT/heat.txt" >verify.log
sha256sum -c "$SRC/results.sha256"
```
