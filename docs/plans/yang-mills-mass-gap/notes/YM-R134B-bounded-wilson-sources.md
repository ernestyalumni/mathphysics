# YM-R134B. Bounded spatial insertions and a vanishing plaquette signal

## Result

For bounded continuous functions on the spatial links, the sampled and integral reflected fourth ratios are bounded by \(B_i^2B_j^2\).
The frequent six-percent Wilson strip hypothesis gives one common ultrafilter cluster with the centered estimate at shifts \(0,2m\) for every finite coefficient vector.
If the first and pair integrals already converge on the original filter, the same estimate holds for those limits.
Independently of the strip, at \(\beta\to+\infty\) the mean of every normalized real elementary plaquette trace tends to one uniformly in the box size.
The two pair limits are then one and both centered forms vanish for these unscaled probes.

## Labels

**Kernel-checked.** In `YMR134B`, the first statement is `Room.mesh_fourth` and `Room.exact_fourth`. The two conditional implications are `bounded_cluster`, `cluster_on` and `bounded_support_heat`. The elementary plaquette uses `Square.normalized_trace`, `Square.invariant`, `plaquette_fourth` and `plaquette_cluster`. The strip-free claims are `Cold.uniform_price`, `Cold.unit_bound`, `Cold.first_one`, `Cold.pair_one`, `Cold.actual_limits` and `Cold.forced_trivial`. The last conclusion applied to a cluster is `Cold.no_plaquette_signal`. A separate reading accepted the elementary argument and the conditional cluster argument subject to the referenced dependencies and replay. The conclusions below separate the strip-free mean and pair limits from their cluster corollary.

## Evidence

### Which limit is controlled

Fix a compact matrix gauge group in the given representation, an index set of letters \(I\), and a regulator filter \(F\). Let \(m,n\) be integer-valued with \(m\to\infty\) and \(n/m\to\infty\). Both the period and all three transverse lengths are \(N=2n\). For each regulator and each \(i\in I\) fix a continuous complex function \(f_i\) on the spatial links before choosing a tolerance or coefficients. The functions can vary with the regulator. For each \(i\) require \(B_i\ge0\) and eventually \(|f_i(X)|\le B_i\) for every spatial field \(X\). No uniform bound over \(I\) is required.

The one strip hypothesis is `YMR134S.RawSeed`. The following conjunction must hold frequently on \(F\), using the same coupling at both volumes.
\[
 \beta\ge0,\qquad
 50\,Z_\beta(m,2m,2m,2m)^2\le53\,Z_\beta(2m,2m,2m,2m).                 \tag{1}
\]
The integer \(n\) of the target volume need not equal \(m\). At positive lengths the ratio of the square to the longer partition function in (1) is at most \(53/50\).

Write \(\mu_i\) and \(G_{ij,z}\) for the limits of the first and pair integral ratios below. The index \(z\in\{0,1\}\) selects \(t=0,2m\) respectively. For each finitely supported \(c:I\to\mathbb C\), put
\[
 C_z(c)=\operatorname{Re}\sum_{i,j}\overline{c_i}c_jG_{ij,z}
        -\left|\sum_i c_i\mu_i\right|^2 .
\]
There exists an ultrafilter \(U\) finer than \(F\) on which (1) is eventual. For **every** such \(U\) there are simultaneous limits of all first and pair ratios on \(U\), satisfying
\[
 |\mu_i|\le B_i,\qquad |G_{ij,z}|\le B_iB_j,\qquad
 C_1(c)\le(99/100)^2 C_0(c) \quad\text{for every such }c.             \tag{2}
\]
The choice of \(U\) is made from the frequent set alone. Compactness of closed complex balls gives each coordinate limit on that same ultrafilter. Only finitely many coordinates are used for an individual coefficient vector. No countability or diagonal subsequence argument is needed. Alternatively, `FirstPair` on \(F\) gives (2) for those prescribed limits. One can restrict to the nonnegative couplings because (1) already includes the sign.

### Closed words and their bounds

Let \(T\) denote the graph transfer with the two half weights and the temporal gauge integral. Insert \(A_i(X,Y)=f_i(X)T(X,Y)\). A star reverses the endpoints and takes the complex conjugate. Brackets denote the closed product-Haar integral divided by the unmarked partition function at the same period. Exponents count consecutive unmarked steps. The three ratios are
\[
 \begin{aligned}
 M_i &= [A_i T^{N-1}],\\
 P_{ij,z}&=[A_i^* T^t A_j T^{N-e}],\\
 R_{ij,z}&=[A_j^* T^t A_i T A_i^* T^t A_j T^{N-(e+1+e)}],
 \qquad e=1+t+1 .
 \end{aligned}
\]
Here \(4m+5\le N\) suffices for both choices of \(t\). The last gap is positive since \(N\) is even. This condition holds eventually under the scale hypotheses.

On a common labeled quadrature let \(K\) be the transfer sample with square roots of the cell masses on both sides. The marked sample is exactly \(D_i K\), where \(D_i\) is the diagonal of \(f_i\) on those tags. The Wilson weights give real nonnegative entries. For \(\beta\ge0\) the graph positivity theorem also gives Hermiticity. If matrices are dominated entry by entry in absolute value by \(a K^p\) and \(b K^q\), their product is dominated by \(ab K^{p+q}\). Taking adjoints preserves the domination. The reflected word uses both amplitudes twice and consumes \(N\) steps, giving
\[
   |R_{ij,z}|\le B_i^2 B_j^2 .
\]
This bound holds first at every mesh with Lean's total division convention. The sampled denominator tends to the strictly positive partition function at each fixed positive period, hence is eventually nonzero. The same bound holds for the integral ratios. The corresponding mean and pair bounds yield the compact balls used in (2).

For each finite support split the first and pair accuracy between the regulator and a common fine mesh. The fourth bound holds at that mesh without any assumption of fourth-moment convergence along the regulators. This supplies `Joint` to `YMR134S.raw_graph_heat`. Its calibration uses \(53/50<\exp(99/1699)\) and \((1699/100)(99/1699)=99/100\). All the arrays in (2) come from the fixed observables.

Cyclically moving the adjoint pulse's transfer around the sampled trace yields
\[
 P_{ij,z}=\lim_{\mathrm{mesh}}\frac{\operatorname{tr}(D_i^* K^t D_j K^{N-t})}
                                         {\operatorname{tr} K^N}.
\]
In particular \(P_{ij,0}=M_{\overline f_i f_j}\). Neither of the two marked steps adds an extra unit of separation between the diagonal factors.

### What a single elementary plaquette measures

For a based spatial plaquette \(p\) in distinct directions let
\[
 f_p=\frac{\operatorname{Re}\operatorname{tr}(U_p)}{d_\rho}=1-s(U_p),
 \qquad s(g)=\frac12 d(g,1)^2,
 \qquad d(g,1)=\frac{\|g-1\|_{\rm F}}{\sqrt{d_\rho}} .
\]
Here \(d_\rho\) is the dimension of the fixed matrix representation. Gauge rotations conjugate the loop. Thus this insertion is invariant and bounded by one. The finite reflected bound is one. The position and pair of directions may depend on the regulator.

There is a stronger conclusion for these probes which needs no strip condition. Fix \(\delta>0\) and let \(a\) be the probability Haar mass of \(d(g,1)<\sqrt\delta/4\). It is positive since the ball is open and contains the identity. On any four-dimensional periodic torus with positive side lengths and \(V\) sites, the independent-link event that all \(4V\) links lie in the ball has mass \(a^{4V}\). The triangle and inversion properties of the chord give \(s(U_p)\le\delta\) on this event. For the full energy \(S\) an upper bound \(16V\delta\) follows by allowing all \(4^2\) ordered slots per site in the upper sum. The energy itself counts only \(i<j\).

With \(w=\exp(-\beta S)\), \(\beta>0\), \(Z=\int w\) and \(C=V(16\delta\beta-4\log a)\), the event gives \(Z\ge e^{-C}\). Applying \(1+x\le e^x\) with \(x=\beta S-C\) gives
\[
 \beta S w\le(C-1)w+e^{-C},\qquad
 \beta\int S w\le C Z .
\]
Every translate of a fixed plaquette has the same weighted integral. The sum of its translates over the \(V\) sites is bounded pointwise by \(S\), including reversed orientation since \(s(g^{-1})=s(g)\). Dividing by \(V\beta Z\) gives the uniform estimate
\[
 0\le\langle s(U_p)\rangle_\beta
       \le 16\delta-\frac{4\log a}{\beta}.                             \tag{3}
\]
The argument uses neither a small-ball asymptotic nor any relation between the side lengths.

The marked cut identifies the exact \(M_p\) on the native cube with \(1-\langle s(U_p)\rangle_\beta\). It keeps the insertion on the first spatial slice, combines the cyclic half weights and pulls the product law back through the same Haar-preserving cut as the partition function. For two elementary plaquettes the sampled pair weights before normalization are \((K^t)_{ab}(K^{N-t})_{ba}\). Their two marginals are the diagonal weights of \(K^N\). Nonnegativity and \(|1-xy|\le(1-x)+(1-y)\) for \(x,y\in[-1,1]\) give, after taking the mesh limit,
\[
 |1-P_{pq,z}|\le |1-M_p|+|1-M_q| .                                    \tag{4}
\]
This estimate uses convergence of the denominator at fixed volume. There is no assumption of a uniform positive lower bound on the partition functions over all volumes.

As \(\beta\to+\infty\), choose \(\delta=\varepsilon/32\) in (3), then take \(\beta\) large for that fixed ball. The exact first ratios tend to one whenever \(n>0\) eventually. Both pair ratios tend to one by (4) whenever \(4m+5\le 2n\) eventually. Under scale separation these limits hold on the original filter. On a nontrivial filter any prescribed limits for these ratios must therefore all equal one. For every fixed finitely supported \(c\), both uncentered sums reduce to \(\left|\sum_i c_i\right|^2\) and \(C_0(c)=C_1(c)=0\). The conditional cluster corollary takes a `Cluster`, which includes the strip. Its proof uses only the refinement and limit fields.

### Source map

The new files are under `ledger/evidence/YM-R134B`. Other packet names refer to sibling evidence directories. The October pin is `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464`. The replay compiles the dependencies for the cut and for the conditional heat estimate.

| Step | Location |
|---|---|
| Gauge price, chord, inversion, conjugation and Haar normalization | `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/Gauge/MatrixGroup.lean:112–121,141–166,186–190` |
| Closed product, labeled sampling and convergence | `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/TimeKernel/Trace.lean:76–88,109–119` |
| Graph field and temporal weight, positivity and trace limit | `YM-R54/GraphTorus.lean` lines 10–24 and `YM-R54/GraphTrace.lean` lines 17–38, 77–98 |
| Vertex, volume, orientation and energy at the cut | `YM-R55/AxisCut.lean` lines 16–26, 59–82 and `YM-R55/AxisEnergy.lean` lines 14–19, 30–32, 55–69 |
| Real partition function, positive sides and rectangle | `YM-R56/WilsonRecursion.lean` lines 10–32 and `YM-R134L/Realization.lean` lines 20–32 |
| Native slice, scale, lag, integral order and denominator | `YM-R134S/WilsonRows.lean` line 24, `ReturningScale.lean` lines 18–19, `Chronological.lean` lines 20–22, `SliceOrders.lean` lines 18–29 and `GraphWords.lean` lines 22–46, all in YM-R134S |
| Raw condition and centered forms | `YM-R134S/RawWilson.lean` lines 19–50, `WilsonRows.lean` lines 95–98, `RowLimit.lean` lines 80–88 and `SupportHeat.lean` lines 20–35, all in YM-R134S |
| Domination and one-step pulse | `EntryBounds.lean` lines 18–95, `TourBounds.lean` lines 20–41, `SpatialInsertions.lean` lines 19–61 |
| Geometry and moment bounds | `UnitSlice.lean` lines 20–111, `MomentBounds.lean` lines 21–53 |
| Tolerances, support and cluster | `UnitControls.lean` lines 22–67, `UnitHeat.lean` lines 21–49, `CommonFilter.lean` lines 18–35 and `BoundedCluster.lean` lines 21–79 |
| Plaquette and pair weights | `SquareLoop.lean` lines 18–53, `PlaquetteHeat.lean` lines 21–36, `DiagonalWords.lean` lines 18–78, `ProbabilityPairs.lean` lines 18–91 and `UnitCollapse.lean` lines 19–76 |
| Cost and uniform bound | `Entropy.lean` lines 17–46, `FullAction.lean` lines 20–26 and 51–122, `TranslateAction.lean` lines 20–63 and 80–127 |
| Marked integral and vanishing result | `MarkedCycle.lean` lines 21–82, `CutMean.lean` lines 22–117 and `ColdLimit.lean` lines 24–79 |

### Replay

Use absolute arguments for the October checkout, the evidence root, and a new external staging directory. The stage checks the YM-R134S manifest against `02ac58fb6506412d3473db67dfbb20943d841275e527706e53caca78d1619549`, then uses `YM-R134S/stage.py` lines 38–50 and `YM-R134L/stage.py` lines 57–108. This reuses selected source files and prefixes with adjusted imports, the finite variance extraction, the quadrature measurability update and two finite-index compatibility edits of that replay. Run the second command inside the approved offline Lean 4.35 container with read-only evidence and staged inputs. Capture its standard output outside the container as `lean-audit.txt`.

```sh
python3 "$EVIDENCE/YM-R134B/stage.py" "$SOURCE" "$STAGED"
sh "$EVIDENCE/YM-R134B/check.sh" "$EVIDENCE" "$STAGED"
```

The source replay compiled 70 modules with 230 axiom reports, including 87 in the 20 new modules. The only reported axioms are `propext`, `Classical.choice` and `Quot.sound`. This includes `Cold.move_volume` using the product Haar instance. The transcript SHA-256 is `ff06937d4e6a27a9431b7a099d0a79b99a993de7680ab4629f9f7b99009ad05e`. The SHA-256 of `SHA256SUMS` is `a971bce36f75fb78c92058e6a5550c837f93d0c519aaf75b3dceeaaefedc9673`.

For static checks use a fresh external directory `TRIALS` for altered copies of the transcript.

```sh
cd "$EVIDENCE/YM-R134B"
sha256sum -c SHA256SUMS
python3 verify-log.py "$EVIDENCE" "$STAGED" lean-audit.txt
python3 test-log.py "$EVIDENCE" "$STAGED" lean-audit.txt "$TRIALS"
```

The verifier matches the previous 50-module prefix, all input hashes, declaration order, the new qualified names and the axiom lists against their allowed set. All eight edited transcripts were rejected. `weekend.md` supplies three bounded reviews without Lean. The static checks test consistency. The kernel evidence comes from the offline source replay.

## Not done / not checked

**GAP:** The frequent strip (1) is still an input. Different ultrafilters may give different moments. Nothing here establishes convergence of the general bounded family on \(F\), convergence along a sequence, a physical scaling law for \(m\), a nonzero limiting variance, or identification with renormalized continuum states.

The elementary plaquette is gauge invariant. General `Observable` data need only continuity. In particular \(P_{ij,0}\) integrates the product \(\overline f_i f_j\) before any gauge averaging, so it cannot simply be interpreted as the inner product of separately projected physical sources. No such interpretation enters (2). The cluster does not identify a selected phase, a returned character, an ensemble or a vacuum projection.

The strip-free theorem `Cold.forced_trivial` is stated with `SeparatedScales`, `FirstPair` and a nontrivial filter. The first and pair convergence results `Cold.first_one` and `Cold.pair_one` use only the eventual positive side and eventual `Room` conditions respectively, in addition to \(\beta\to+\infty\). The exact condition `Room` is \(4m+5\le2n\), equivalent for integer lengths to \(n\ge2m+3\). No larger fixed minimum for \(n\) is needed. The uniform field estimate (3) allows every positive side, including one.

The vanishing conclusion concerns unrescaled normalized **real** elementary spatial traces with fixed coefficients. It gives no power law in \(\beta\), no assertion for regulator-dependent rescalings or growing contours, and no assertion that a winding holonomy is close to identity. A zero centered form cannot witness an energy gap. No physical mass-gap, spectral-support or uniqueness claim follows.

## Resume here

Use a bounded gauge-invariant observable whose fluctuations survive the limit, or prove suitable estimates for rescaled sources separately. When comparing growing or winding loops, control the number of plaquettes required to span or transport the contour and track its dependence on both size and coupling.
