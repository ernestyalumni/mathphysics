# YM-R470. A categorical Wilson seam bridge with joint link refreshes

Let stage k flip the first k faces in the canonical closed
01 stack, and give it an auxiliary fixed weight \(e^{b_k}\).
This expanded ensemble uses the classical staged twist route
of de Forcrand, D'Elia and Pepe and the expanded ensembles
of Lyubartsev and collaborators. Its endpoint stage
probabilities p determine the exact finite partition ratio
\[
 \log(Z_K/Z_0)=\log(p_K/p_0)-b_K+b_0 .
\]
This identity requires data from the expanded equilibrium
law. The proposed chain pilot assesses its acquisition and
finite-trajectory reliability.

In a full-field refresh, conditional log stage weights up
to one common constant are
\(b_k+\sum_{j<k}(-2\beta\tau(U_{P_j}))\).
For the second mode mark the direction-zero link of every
other stack face, chosen by checkerboard parity of its two
transverse coordinates. No plaquette contains two marked
links. A stack face with an unmarked start contains no
marked link, since the other direction-zero link has a
different direction-1 coordinate. Each marked link touches
just one face whose sign changes with k. Its two endpoint
staples are \(A_j+B_j,A_j-B_j\), as in R461. For a marked j
replace that term in the prefix sum by
\[
 \log Q(\beta|A_j-B_j|)-\log Q(\beta|A_j+B_j|),
 \qquad Q(x)=2I_1(x)/x .
\]
This gives all categorical stage weights conditional on
unmarked links in one pass across the stack. Choose k
from those weights and independently refresh each marked
link at its new endpoint staple. Each color update is an
exact joint Gibbs update. Alternating the colors preserves
the same stationary law. It allows stage changes anywhere
in the stack without insisting that a whole-sheet active
mask be compatible.

Conditional probabilities of the two endpoint labels have
the same expected values as their indicators. The influence
observable for the endpoint log ratio is
\(1\{k=K\}/p_K-1\{k=0\}/p_0\); conditioning yields the same
formula with each indicator replaced by its conditional
probability. One-draw variance decreases along that chain of
conditioning. Dependence over repeated Gibbs barriers still
needs to be measured. An observed finite endpoint rate or
a variance reduction gives no equilibrium confidence by
itself. The first experiment stays on a single 4^4 box,
at couplings where R453 measured the global overlap.

## Registered pilot result

The CUDA acquisitions ran all 24 chains on both GPUs. An independent
Kimi complex-matrix reader and the quaternion reader agreed on 6,400
complete categorical decisions and their switch counts. The largest
absolute difference among the recorded endpoint probabilities was
\(1.78\times10^{-15}\). At zero coupling both endpoint weights were
\(1/17\) and both log ratios were exactly zero. At \(\beta=2.3898\)
both modes passed the registered empirical endpoint floor of .005.

The numbers below use each mode's own conditional endpoint weights.
The log ratios are finite-trajectory diagnostics. Both endpoint
biases are zero, so the reported diagnostic is \(\log(p_{16}/p_0)\).

| Beta | Mode | Stage switch fraction | Mean recorded stage jump | Mean \(p_0\) | Mean \(p_{16}\) | Pilot log ratio |
|---:|:---|---:|---:|---:|---:|---:|
| .5 | Full field | .90527 | 4.5264 | .05919 | .05774 | -.02468 |
| .5 | Joint | .91943 | 4.8164 | .05917 | .05990 | .01241 |
| 2.3898 | Full field | .27563 | .3940 | .33965 | .12992 | -.96102 |
| 2.3898 | Joint | .32959 | .4663 | .37148 | .09543 | -1.35913 |

Both high-coupling modes visited each endpoint in all four replicas.
This is an observation about recorded labels. The joint mode's
mean conditional weight at stage 16 fell from .14481 in the first
half to .04604 in the second half. The length-adjusted influence
variance also continued growing across the measured block lengths.
The two high-coupling log ratios differ by .398 in their central
readings. These diagnostics do not establish an equilibrium
estimate or usable error interval. In particular the endpoint floor
did not detect the remaining time dependence.

The complete occupancy and half-chain diagnostics, plus influence
variances through block length 128 where available, are in the three
aggregate JSON reports in the R470 evidence directory. Device and
reader seals precede the acquisition. No calibrated primitive trace
input for R462, larger-volume seed, or continuum result follows.
