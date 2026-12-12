# YM-R134S. A single Wilson strip and the centered source inequality

## Result

A frequent six percent bound on the Wilson strip ratio excess, together with closed source integral controls on the same regulator filter, implies the centered source estimate with factor \((99/100)^2\) at shift \(2L\).
For each finite source set the hypotheses concern first and second moments and a fixed real upper bound on the reflected fourth moments.
The proof constructs the joint samples and the normalized eigenbasis, then controls both errors by the complete nonleading weight at the full period.
The frequent strip estimate remains a hypothesis.

## Labels

**Kernel-checked.** All names in this paragraph are in `YMR134S`. The calibrated closed integral theorems are `closed_wilson_heat` and `closed_wilson_heat_wide`. Their rational specialization is `returning_wilson_heat` and the finite-support result is `finite_support_wilson_heat`. The latter uses `FiniteHaar`, `RawSeed`, and this packet's `sourceVac` and `sourceHeat`. The row with general scalar gate is `source_rows`, using `Slabs.mean_variance` and `Slabs.pair_variance`. An independent reading accepted the formal implication conditional on replay and flagged the physical identifications below.

## Evidence

### Exact hypotheses and constants

Fix a compact matrix gauge group and one regulator filter. Write \(M\) and \(P\) for integer scale and period parameters, both tending to infinity. Suppose the discrete period \(PM\) is eventually \(2n\). Fix an integer \(L>0\), put \(m=LM\), and abbreviate the exact Wilson partition functions at the **same coupling** by
\[
 X=Z(m,2m,2m,2m),\qquad Y=Z(2m,2m,2m,2m).
\]
Assume this set is frequent on that filter.
\[
 \{\beta\ge0,\quad 50 X^2\le53 Y\}. \tag{1}
\]
For positive side lengths this means the ratio excess \(X^2/Y-1\) is at most six percent on the good regulators.

For each finite list of sources assume the closed integral conditions below. For a coefficient vector \(c\) let
\[
 A=\sum_i c_i\mu_i,\qquad H_z=\sum_{i,j}\overline{c_i}c_jG_{ijz},
 \qquad s_0=0,\quad s_1=2L.
\]
Then every such vector satisfies
\[
 \operatorname{Re}H_1-|A|^2\ \le\
 (99/100)^2(\operatorname{Re}H_0-|A|^2). \tag{2}
\]
The same holds for every finitely supported vector on an arbitrary set of letters when the assumptions hold for each finite support. The widths and bounds may depend on the support. No chosen mesh depends on the coefficients once a support is fixed.

The two general calibrations use \(2\log X-\log Y\le d\) instead of the raw inequality, with \(0<d\le1/18\) and \(q=17d\), or \(0<d\le1/17\) and \(q=(1699/100)d\). Both give (2) with \(q^2\). The wide gate at the endpoint is \(1699/1700<1\). For the raw version take \(d=99/1699<1/17\). The first four terms of the exponential series give
\[
 53/50 < 1+d+d^2/2+d^3/6 \le e^d.
\]
Consequently (1) forces \(2\log X-\log Y<d\) on the positive sides. This step uses exact real arithmetic. Clearing denominators gives the positive difference \(635436/(600\cdot1699^3)\) for the cubic polynomial minus \(53/50\).

### What the source hypothesis says

Choose nonnegative integers \(a<k\) and real upper bounds \(J_{ijz}\) before prescribing an accuracy. At a fixed regulator let \(T\) be the Wilson graph transfer kernel on the cubic spatial slice of side \(2n\), with product probability Haar measure on links. For a nonempty word of kernels let \([W]\) denote its cyclic integral divided by the exact graph partition function of length \(2n\). Juxtaposition indicates concatenation of kernels and \(T^h\) means \(h\) copies of the one-step kernel. The adjoint reverses the endpoints and conjugates the value.

For every \(\epsilon>0\), eventually along the regulator filter one family of continuous two-endpoint pulses \(A_i\) must satisfy all the following tests for every ordered pair and both shifts.
\[
\begin{aligned}
 |[A_iT^{2n-aM}]-\mu_i|&<\epsilon,\\
 |[A_i^*T^t A_j T^{2n-e}]-G_{ijz}|&<\epsilon,\\
 \operatorname{Re}[A_j^*T^t A_iT^r A_i^*T^t A_jT^h]&\le J_{ijz},\\
 t=s_z M,\quad e=2aM+t,\quad r=2(k-a)M,\quad
 h&=(P-2(k+s_z+a))M.
\end{aligned}
\]
The pulses can depend on both the tolerance and the regulator. Each pulse occupies one kernel slot and is assigned the duration \(aM\), which can be zero. Inserting a pulse does not by itself establish the correct normalization for that duration. These are the exact words in `HaarData`. The gap formulas give \(2e+r+h=2n\). Both reflected gaps are eventually positive. On these late regulators the denominator has strictly positive real part. In particular pointwise convergence of the first two families of words and eventual real bounds on the fourth family suffice when the pulses are given as functions of the regulator.

### How the row is selected

For each regulator one sequence of sampled matrices \(K\) and sources has the prescribed integral limits by `YM.TimeKernel.learns` and the Wilson graph trace limit. A pulse and its adjoint sample to adjoint matrices. For a given error split the first two tolerances in half between mesh and regulator, and allow one extra unit in the real fourth bound. Finite intersection over indices and shifts gives a common mesh threshold.

The seed must be frequent on the very filter supporting the source hypotheses. The growth result applies at the same regulator to \(m\) and \(n\), eventually with \(128\le m\le n\) in the first calibration or \(512\le m\le n\) in the wide one. Since \(n/m=P/(2L)\to\infty\), the full normalized nonleading weight \(u\) at period \(2n\) satisfies the eventual mesh bound
\[
 u=\sum_{i\ne o}w_i^{2n}<\frac{9}{16}(q^{n/m})^2
\]
on sufficiently late good regulators. Here \(w_o=1\) and \(w_i^m\le q\) off that label. For any small accuracy choose one such regulator where the right side is below the accuracy and the simultaneous source tests hold. Only then choose one mesh realizing both those tests and the spectral bound. The construction also works with a frequent set of good meshes for the sources because the spectral bound is eventual in the mesh.

Use one normalized eigenbasis for the sampled transfer and all source matrices. If \(D_i\) are the source coordinates including the inverse top eigenvalue to the power of the source width, let \(p_i,g_{ijz},v_{ijz}\) be the corresponding three chronological matrix trace ratios in the original basis. The errors obey
\[
\begin{aligned}
 |D_i(o,o)-p_i|^2&\le u\operatorname{Re}g_{ii0},\\
 |(D_i^*\operatorname{diag}(w)^tD_j)_{oo}-g_{ijz}|^2
    &\le u\operatorname{Re}v_{ijz}.
\end{aligned}
\]
The second follows by treating the two-source block as a single slab and reversing its order for the reflected factor. The multipliers for the source row are \(|G_{ii0}|+1\) and \(\max(0,J_{ijz}+1)\). An estimate on only the largest nonleading eigenvalue does not by itself bound this sum over a growing dimension. The joint row limit gives (2).

### Source map

The new evidence files are under `ledger/evidence/YM-R134S`. The table refers to Lean files in that directory unless a sibling packet name is shown. The replay transcript hashes each source.

| Step | Source locations |
|---|---|
| Spectral input and the two calibrations | `YM-R134L/Native.lean` lines 19–25, 197–231 and `YM-R134L/Realization.lean` lines 22–32, 58–79, 102–117 and 137–152 |
| Finite reflected error | `formal/YMFormal/SlabComparison.lean` lines 9–37 and 69 onward, staged by `YM-R42/portable.py`, and `YM-R46/Common.lean` lines 38–52 and 86–97 |
| Actual matrix words, ordering and error multipliers | `Chronological.lean` lines 26–115 and `SourceAssembly.lean` lines 20–79 |
| The joint limit | `YM-R45/Coherent.lean` lines 32 and 47, `YM-R45/Limit.lean` line 38, `YM-R48/Rows.lean` lines 12 and 27, and `RowLimit.lean` lines 28–89 |
| Scale separation, margins and constants | `ReturningScale.lean` lines 18–71, `WilsonRows.lean` lines 21–99 and `RawWilson.lean` lines 20–58 |
| Graph transfer and continuous words | `YM-R54/GraphTrace.lean` lines 77–97, `SliceWords.lean` lines 18–58, `SliceOrders.lean` lines 18–47 and `GraphWords.lean` lines 22–46 |
| Geometry and passage to Haar data | `NativeGeometry.lean` lines 16–91, `ClosedOrders.lean` lines 19–59 and `HaarData.lean` lines 22–72 |
| Final implications | `ReturnHeat.lean` lines 21–50 and `SupportHeat.lean` lines 20–54 |

The external pin is `LEAN@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/TimeKernel/Trace.lean:76–88,109–119`. In particular the two weights in a tagged sample are square roots of cell masses. A tag with repeated coordinates keeps its label and its own weight. The normalized words use the nonempty-list trace limit from that source. The orientation and gap conventions match the formulas at `YM-R39/ScalarMoments.lean` lines 52–65, `YM-R38/Nested.lean` lines 31–37 and `YM-R44/AnyControl.lean` lines 10–16. This last comparison is a reading of the formulas. The large continuum imports of those packets are absent from this replay.

### Replay

`stage.py` checks source hashes and invokes `YM-R134L/stage.py` with the pinned October checkout. That extractor stages selected modules and prefixes with rewritten imports, two quadrature calls changed to `Measurable.of_eval`, and compatibility changes to two finite-index proofs in the axis files. `YM-R42/portable.py` extracts the four finite-variance lemmas with their original proofs. The remaining selected row and growth modules are copied unchanged.

Use absolute arguments for the pinned checkout, evidence root and a fresh external staging directory. Run the second command inside the approved offline Lean 4.35 environment, mounting the two inputs read-only. Save its standard output as `lean-audit.txt`.

```sh
python3 "$EVIDENCE/YM-R134S/stage.py" "$SOURCE" "$STAGED"
sh "$EVIDENCE/YM-R134S/check.sh" "$EVIDENCE" "$STAGED"
```

The source replay compiled 50 modules and reported 143 axiom lists, including 55 in the 14 new Lean files. The only axioms reported are `propext`, `Classical.choice` and `Quot.sound`. The transcript SHA-256 is `ea9df805017c28b07dedca29669874c9d70b99f398b9f72827ee14770df1eeba`. The SHA-256 of `SHA256SUMS` is `02ac58fb6506412d3473db67dfbb20943d841275e527706e53caca78d1619549`.

The following static checks compare the recorded transcript with the exact sources and validate the local evidence manifest. The bounded review in `weekend.md` also checks the statement and quantifier order without running Lean.

```sh
cd "$EVIDENCE/YM-R134S"
sha256sum -c SHA256SUMS
python3 verify-log.py "$EVIDENCE" "$STAGED" lean-audit.txt
```

### Scope of the implication

The input `HaarData` permits arbitrary continuous two-endpoint kernels. It imposes neither gauge invariance nor locality. A given letter may have different representatives and widths on different finite supports. The limiting numbers \(\mu,G\) are fixed across those supports. The stronger sufficient criterion `haar_of_limits` uses one pulse family per regulator, independent of the accuracy. A physical application would still have to identify consistent operators across supports, their duration and the normalization of the *unnormalized* transfer factors they replace.

Two elementary examples show why the distinctions matter. At \(\beta=0\), all Wilson weights are one. Probability Haar normalization gives \(X=Y=1\), so the raw seed holds on any nontrivial filter. At any coupling the zero pulses with \(\mu=G=J=0\) satisfy the source conditions and reduce the estimate to \(0\le0\). These examples follow directly from the definitions at `YM-R54/GraphHeat.lean` lines 18–23, `YM-R54/GraphTrace.lean` lines 18–27 and `ClosedOrders.lean` lines 19–28. They are explanatory checks of the hypotheses.

## Not done / not checked

The lattice shift is \(2LM\). Calling \(L\) a physical length would require a calibrated lattice spacing and coupling trajectory. Neither follows from `SeparatedScales`. No frequent strip bound is supplied along the intended trajectory.

The closed integral conditions remain assumptions for the intended smeared continuum sources. The proof identifies neither the pulses with the pinned `C.Makes` bricks nor the finite sums with the vacuum and heat forms of a reconstructed chamber. It centers both shifts using the same input \(\mu\). For an application to a raw returned character one would have to establish the mixed forms for that character, then justify any passage to a selected phase or to an ensemble. A selected state's vacuum and an ensemble fixed-space projection cannot simply be substituted. Compare the extra resolution, ensemble, reconstruction and attachment hypotheses of `YM-R48/RectangleBand.lean` lines 55–71, which are outside this replay.

This two-shift estimate alone supplies no spectral support exclusion. A spectral application would require the appropriate reconstruction, density or propagation argument, control of the fixed subspace and energy-band conversion. This packet establishes no continuum existence, vacuum uniqueness, phase uniqueness or physical mass gap. It does not rebuild the entire pinned development.

## Resume here

To attach a specific family, identify its two-endpoint kernels with the graph transfer at the cut and show that the resulting one, two and reflected four words obey `HaarData` on the exact regulator filter. The alternative `raw_sampled_heat` allows another common positive sampling when its trace limits and `Joint` are established. Neither route can combine a seed frequent along one filter with moment convergence available only along an unrelated subfilter.
