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
