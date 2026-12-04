# One open Wilson ratio suffices for the selected energy band

**Kernel-checked conditional theorem.** Fix one lattice axis, a positive integer physical length $L$, and an original ordered Wilson family with the dyadic period geometry of R56. At each regulator set $t=L$ times the mesh denominator. Use the three equal transverse periods $2t$ and the actual bare coupling. Write $O_s$ for the open strip of $s$ steps and $Z_t$ for the periodic strip of $t$ steps. For $s\ge1$ each free Haar endpoint carries one half spatial weight. For $s=0$ there is a single Haar slice with unit integrand, so $O_0=1$. The new physical premise is that frequently in the original ordered filter the coupling is nonnegative and some integer $s\ge0$ satisfies
$$q_{s,t}=\frac{O_{s+t}}{O_s Z_t}\ge e^{-1/90}.$$
The dressing $s$ may depend on the regulator. Under the R56 hypotheses listed below, this implies that the selected Minkowski theory's energy projection on $0<E\le b$ vanishes for every $b<\log(45/44)/L$. Establishing the displayed inequality at bounded physical size on the actual trajectory is **conjectured**.

The change of variables permutes the periods together with their axes and preserves product Haar. It preserves the action because the price of a plaquette agrees with the price of its inverse. Consequently the four one-short-side costs are equal at the same coupling. The R53 inequality $q_{s,t}^2\le Z_{2t}/Z_t^2$ is a lower bound on purity and an upper bound on the squared open ratio. It implies the exact R56 seed for the chosen axis and hence for all four. Strict positivity of each open and short periodic denominator follows from the compact Wilson integrals and is included in the proof. A dressing failing this test leaves the full seed undecided.

The clean replay verified 198 declarations in the pinned Wilson toolchain. [Axis invariance](../ledger/evidence/YM-R57/IsotropicBox.lean) · [Positivity and seed threshold](../ledger/evidence/YM-R57/SingleOpen.lean) · [Ordered physical conclusion](../ledger/evidence/YM-R57/OpenBand.lean) · [Full replay](../ledger/evidence/YM-R57/lean-audit.txt).

The general theorem assumes a `Chamber`, `Spread`, `Resolution` with its `Out` and `receives` hypotheses, `Basic`, `Smooth`, `Homogeneous`, `Attachment`, `FieldCore`, and the original `Ordered` and `Makes` conditions.
The [YM-O09 application](YM-O09-seed-on-original-construction.md) gets these
objects from the original `Spec.Final` and `Almanac`. The frequent open-ratio
premise still supplies the seed via R56, with the period geometry described there.
