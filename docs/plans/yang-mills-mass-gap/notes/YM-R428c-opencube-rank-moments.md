# YM-R428c L5g. Tighter rank bounds from two probability measures

## Result

The [L5d](YM-R428c-opencube-quantiles.md) quarter-period
rank brackets missed all four factor-of-two goals. At 99%
their upper to lower ratio was 3.769. Reusing those exact
counts with the comparison below gives **1.360**. This
separate follow-up had access to the original results.
The finer intervals pass all four newly registered tests.

| Fraction of the singlet trace | Necessary rank | Sufficient rank | Ratio |
|---:|---:|---:|---:|
| 90% | 2.3653 × 10⁷² | 3.1562 × 10⁷² | 1.3344 |
| 95% | 9.8699 × 10⁷⁵ | 1.3204 × 10⁷⁶ | 1.3378 |
| 99% | 7.6134 × 10⁸² | 1.0352 × 10⁸³ | 1.3597 |
| 99.9% | 5.5474 × 10⁹⁰ | 7.8424 × 10⁹⁰ | 1.4137 |

Ranks round outward and ratios round up from the underlying
integers. See [integer endpoints](../ledger/evidence/YM-R428c/tilt/summary.txt).
This is the limiting open singlet Gaussian spectrum at
\(u=p/L=1/4\). The entire slice is counted. The construction
does not identify a local tensor bond dimension, an
interacting Wilson spectrum, or a continuum mass.

## Comparing tails without matching the sorted labels

Choose a single orthonormal basis in the color-invariant
subspace for each fixed occupation vector. The thermal
weights are scalar on each such subspace. Let P use the
original single-quantum energy \(x=\pi u y,\ y=|k|\).
Let Q use \(x'=\pi u\,c\lfloor Hy\rfloor/H\), with
H=256. Normalize both probability distributions by their
own complete singlet sums. Use c=1 or 4097/4096. The latter
slightly increases every downward-rounded energy and
preserves the order of the grid.

For \(s>1\) define \(D_s(P,Q)=\log\sum_i P_i^s Q_i^{1-s}\).
If \(F(t)\) is the log singlet trace at one-body energies
\(x+t(x'-x)\), then
\[
 D_s(P,Q)=F(1-s)-sF(0)+(s-1)F(1),\qquad
 D_s(Q,P)=F(s)-sF(1)+(s-1)F(0).
\]
The relation uses one common color rotation across species.
It holds because raising a free occupation weight to a power
multiplies its energy by that power. No singlet multiplicity
is raised to a power.

Write \(\tau=1-f\). Hölder applied to an omitted set A gives
\[
 \begin{array}{lll}
 P(A)\le\tau &\Rightarrow&
 Q(A)\le \exp\{[(s-1)\log\tau+D_s(Q,P)]/s\},\\[2mm]
 Q(A)\le\exp\{[s\log\tau-D_s(P,Q)]/(s-1)\}
 &\Rightarrow& P(A)\le\tau.
 \end{array}
\]
In the first line replace a putative retained set by the
same number of heaviest Q states. Its Q complement can only
decrease. In the second line choose that Q prefix directly.
The first test is necessary and the second sufficient.
They do not assume that the P and Q rankings agree.

Use upper endpoints for both D terms. Minimize the first
allowance and maximize the second over the eight registered
orders from 32 through 256. Convert the first to unnormalized
weight with the upper Q partition endpoint and the second
with its lower endpoint. Ignore the omitted part outside
the grid for the first. Charge the full L5d U bound for
the second, valid because c is at least one. Use directed
240-place integer powers for the grid prices. Take the
intersection of the resulting brackets for both c values
and L5d. At every target, c=1 gives the better necessary
bound and c=4097/4096 the better sufficient bound. The
latter alone is narrower in ratio at all four targets.

## Full trace and controls

For each mixed energy sum use all labels through maximum
component 64. With \(\delta=x'/(\pi u)-y\), one has
\(-c/H\le\delta\le y/4096\). In the remaining tail with
maximum component \(j\ge65\), all mixed radii are at least
\(15j/16\). For the positive tilts use
\(j-256c/H\ge15j/16\), and for negative tilts use
\((1-255/4096)y\ge15j/16\). Thus the upper log tail is
\[
 \sum_{j\ge65}{18(j+1)^2 w^j\over1-w^{65}},
 \qquad w=\exp(-15\pi/64).
\]
The lower tail can be zero by tensoring with the omitted
vacuum. The absolute log determinant bound gives the
upper side before Haar averaging, whose integrand is positive.
The finite list explicitly passed strict positivity of every
mixed energy and the largest-price test below 1/2. Use R83
positive projection through order 512 with its occupation
remainder. The recomputed log Z for P overlaps the tighter
L5c interval. The latter supplies F(0) in both moment ratios.

The first run of fd143d21 stopped on a false zero-moment
control before computing any rank. Identical distributions
give the exact condition \(Q(A)\le\tau\), but finite-order
Hölder alone has slack. The [correction](../ledger/evidence/YM-R428c/tilt/control.md)
checks the two powers of \(\tau\) and their convergence
direction at zero D. Only that control changed. The full
reduction 211dcfab passed the corrected controls. The
design was 9935ecb3. The earlier modular outputs were
compared again and read with both Chinese remainder and
rank implementations, including the previously frozen
offline Qwen functions. A separate Codex Sol source check
found no objection conditional on R83 and L5d. Cross-family
review of the mixed-moment argument is still pending.

To reproduce, keep the L5d data directory as the working
directory and run the adjacent tilt/moments.py with Python
in isolated mode. [Checksums](../ledger/evidence/YM-R428c/tilt/results.sha256)
cover the recorded partial and completed outputs.
