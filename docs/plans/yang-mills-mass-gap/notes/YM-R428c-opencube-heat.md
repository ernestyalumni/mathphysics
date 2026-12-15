# YM-R428c K5c4b. The full trace can hide almost all of the excited-state error

## Main finding

On the physical, open, twelve-link SU(2) cube, K5c4a
at `e7c5e27b` supplies four rank-seven bases. The most
informative comparison is \(c=|u|=1/2\), propagation
time \(p=256\), order five and link cap \(J=5\).
This retains 91 local matrix coefficients per link.
Every entry below is a conservative endpoint from the
paired integer reduction, conditional on the full energy
and tail bounds in K5c2 and K5c3. The last column is
an upper error bound.

| Basis | Full trace fraction, lower | Six-excitation fraction | \(p\,\lvert\Delta_{\rm trial}-\Delta\rvert\), upper |
|---|---:|---:|---:|
| B, joint low-state recurrence | 0.99999998310 | at least 0.99999995401 | \(6.0\cdot10^{-8}\) |
| V, vacuum recurrence times marks | 0.99999999985 | at most 0.068359 | 3.913 |
| U, two-term log times marks | 0.99999199743 | at most 0.068260 | 3.917 |
| C, touch-reversed log | 0.99999150797 | at most \(2.40\cdot10^{-16}\) | 36.142 |

V has the better full heat trace and B has a much better
first-gap estimate. The vacuum dominates at this p. Even
a relative full-trace loss below \(1.5\cdot10^{-10}\)
can coexist with loss of over 93 percent of the six
excited weights. This is why the selection rule tests
them separately. A basis that controls the vacuum alone
does not answer the spectral question at long times.

C cancels the leading vacuum overlap. For the same
link cap five, at orders two through five, it had
strictly larger absolute gap error than U in **all 76**
matched comparisons. K5b addresses a joint large-volume,
weak-perturbation asymptotic regime with the full log.
The present finite prescription uses two log terms on a
single open cube. These comparisons test its finite use
and do not contradict the asymptotic statement.

## 1. Interval construction

Keep all 19 couplings from K5c3 `05e2d48e`, the four
constructions, six link caps, six orders beginning at
zero and times \(p=1,2,4,8,16,64,256\). The Hamiltonian
is \(K-cS/2\) after the sign unitary. Each trial space
is built from its polynomial coefficients, projected on
the links, and orthogonally compressed once. Its repeated
propagation uses the heat function of that compression.

All 2,736 Gram tests passed. One reader adds terms as
their maximal order enters and the other recomputes
each full double sum. For the scalar block use the two
ordered roots of \(\det(H_s-zG_s)=0\) with an integer
square root after clearing denominators. Use the single
ratios in E and T with multiplicities two and three.
Every energy is rounded outward in units \(10^{-18}\).
The lower scalar is first in every trial. Take the next
energy as the minimum of the other scalar, E and T.
All ordered levels pass the min-max consistency check.
At order zero the direct two-level equation is
\(z^2-6z-3c^2/2=0\), with five untouched energies six.

Let \(A\) be the sum of the first seven true heat
weights, \(T\) the remaining true sum, and \(V\) the sum
of the seven trial weights. In all three use the **same**
reference b, the lower true ground endpoint. A weight at
energy E is \(\exp[-p(E-b)]\). Unshifted trace ratios
are unchanged.

For free energy k in the complement define
\[
 \ell(k)=\max\big(\{k-6c\}\cup
       \{\gamma(c,E):E\le k\}\big)
\]
with the lower forms of K5c2 at `a40214d5`. By min-max
every corresponding ordered energy lies between
\(\ell(k)\) and \(k+6c\). Indeed the restriction to
\(K\ge E\) excludes exactly the rank below E, regardless
of whether an interacting eigenvector has that free
energy. This is an ordered bound throughout, including
when k is degenerate. Sum the lower and upper heat
bounds for free words with \(k\ge9\) and degree through
24 from K5c1. On the upper side only add
\[
 \frac{50}{49}{37\choose11}\exp[-p(53-6c-b)] .
\]
Each trivalent labeling has multiplicity one, so at
degree n there are at most \({n+11\choose11}\) labels.
Use \(2K\ge5n-24\), even \(n\ge26\) and the ratio
of successive majorants at most
\(39\cdot38\,e^{-5}/(28\cdot27)<1/50\).
This includes all omitted spins.

For a true ground G and a trial ground \(G'\), record
\[
 W_0=e^{-p(G'-G)},\quad W_7=\frac A{A+T},\quad
 W_B=\frac VA,\qquad W=\frac V{A+T}.
\]
Also record \(W_X\) for the corresponding ratio of the
six excited sums alone, using their own common reference
at the lower endpoint of the true first excitation.
Finally record \(p|\Delta'-\Delta|\). All fractions
are at most one by ordered min-max. In particular
\(W_7\) bounds the retention of *every* rank-seven
compression and is attained by the exact first seven
vectors. The identity \(W=W_7W_B\) separates the loss
due to rank from the cost of the chosen basis.

## 2. Decisions

Use conservative interval endpoints for every test.
The two tiers were fixed at `9b355290`.

| Tier | \(W_0\) min | W min | \(W_X\) min | Scaled gap error max |
|---|---:|---:|---:|---:|
| Primary | 0.9999 | 0.999 | 0.99 | 0.01 |
| Strict | 0.999999 | 0.999999 | 0.999 | 0.001 |

| Tier | At least one certified choice out of 133 | Impossible by rank bound | Passing trials | Definite failures | Undecided |
|---|---:|---:|---:|---:|---:|
| Primary | 79 | 3 | 2,982 | 15,822 | 348 |
| Strict | 56 | 12 | 1,622 | 17,516 | 14 |

There are 144 candidate trials per coupling and time,
including the common order-zero subspace once per family
and cap. A point without a certified choice may have a
loose upper bound on omitted weight, a failing basis or
both. Only the explicit rank obstruction rules out *all*
rank-seven choices on the trace target.

The primary count by family, allowing each to choose its
own cap and order, was B 79, V 19, U 19 and C 13.
In the strict tier the counts were B 56, V 11, U 11 and
C 4. At every passing point B supplied at least one
choice. The deterministic cross-family rule first minimizes
order, then cap, then maximizes the lower W and lower
\(W_X\), then uses B,V,U,C order. It chose B at 73
primary points and V at six. Strict choices were B at
49 and V at seven. Order and link size are proxies for
resources. This test does not compare wall-clock speed.

Selected primary choices are shown below. Each decimal
is rounded conservatively. The order is the degree in
the coupling, independent of the free label degree.

| c | p | Family | Order | J | W lower | \(W_X\) lower | Scaled gap error upper |
|---:|---:|---|---:|---:|---:|---:|---:|
| 1/4 | 2 | V | 1 | 2 | 0.99992550 | 0.99556961 | 0.007409 |
| 1/2 | 4 | B | 3 | 2 | 0.99999660 | 0.99980943 | 0.000346 |
| 1/2 | 256 | B | 4 | 3 | 0.99999867 | 0.99999374 | 0.00000677 |
| 1 | 4 | B | 4 | 2 | 0.99992675 | 0.99694025 | 0.005329 |

At \(c=1/64,p=1\),
\(0.9979058207780\le W_7\le0.9981515637250\),
already below the primary target. The first three
couplings have a primary rank obstruction at this time.
At \(c=1/4\) every tested \(p\ge2\) has a primary choice
with \(J\le5\). At \(c=1/2\) the least passing order grows
from three at \(p=4\) to four at 256. The bare vacuum
fraction falls from about 0.999419 at time one to
0.861672 at 256. No basis tested has a strict pass at
\(c=2,p=256\). At order and cap five and six respectively,
B has strictly smaller absolute gap error than each of
V,U,C at all seven couplings through \(1/2\). The cap
saturates at \(J\ge d+1\). All registered predictions
passed. This does not imply monotone improvement before
saturation or optimality over general networks.

## 3. Arithmetic and replay

Both programs use an elementary exponential scale \(10^{24}\)
and a final interval scale \(10^{18}\). At arguments at
least 60 use \(0\le e^{-x}<10^{-24}\), since the positive
Taylor polynomial through degree six gives \(e^5>100\).
Else reduce to \(x/64<1\). The primary reader bounds the
alternating series by terms through 48 and 49 with
directed integer arithmetic. The independent reader uses
the positive series through 63 at precision \(10^{52}\)
and takes a reciprocal. Each term loses less than three
grid units by the floor recurrence, and the remaining
positive tail is at most \(2\cdot10^{52}/64!<1\) grid
unit. Adding 220 units suffices. Both square six times
with outward rounding and check the final endpoint grid.
The two independent reductions agree on all 2,736 energy
rows, 19,152 time-dependent rows and 1,330 decisions.

Use `ledger/evidence/YM-R428c/heat` as SRC with sibling
evidence directories, GRAPH as the K5c1 binary and a
fresh output directory. Sources are at `8130844a`.
All verification uses the Python standard library.

FENCEsh
PARENT="$SRC/.."
python3 -I -B "$SRC/evaluation.py" ritz >ritz.txt
python3 -I -B "$SRC/ritz.py" "$PARENT/seven/forms.txt" "$PARENT/levels/levels.txt" >other-ritz.txt
python3 -I -B "$SRC/evaluation.py" heat "$GRAPH" >heat.txt
python3 -I -B "$SRC/thermal.py" "$PARENT/levels/levels.txt" other-ritz.txt "$PARENT/floors/certified.txt" "$GRAPH" >other-heat.txt
python3 -I -B "$SRC/decision.py" decide
python3 -I -B "$SRC/pick.py" other-heat.txt >other-decisions.txt
python3 -I -B "$SRC/decision.py" compare >verify.log
sha256sum -c "$SRC/results.sha256"
FENCE

The decision table lists c, p, tier, family or wildcard,
pass count, definite failure count, undecided count, rank
obstruction flag, chosen family, cap and order. A dash
means no certified choice. The heat table uses c, family,
cap, order, p, then low/high pairs for \(W_0,W_7,W_B,W,W_X\)
and the scaled gap error, all in \(10^{-18}\) units.
The detailed heat and energy files are reproducible from
the small committed inputs.

The spatial continuum limit remains open. The dimensionless propagation times here and
the finite-volume gap enclosures do not identify a mass
scale in four-dimensional continuum Yang–Mills.
