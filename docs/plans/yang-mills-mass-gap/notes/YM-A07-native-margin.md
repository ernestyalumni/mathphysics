# Native-period strip and finite-row margins

**Kernel-checked, pending independent cross-family review.** Under the four short-side seed bounds and the transfer hypotheses below, `YMA07.frequent_native_rows` supplies the finite spectral weight and tail required for the original row construction at unrestricted native periods. The declarations use Lean 4.35. The public replay and exact axiom output are in `ledger/evidence/YM-A07/check-native.sh` and `ledger/evidence/YM-A07/lean-audit.txt`.

## Statement

Consider abstract data at one regulator with positive integer mesh denominator $M$, native side $N=PM$, and $b=LM$ for fixed positive integer $L$. At that regulator let $Z(x)>0$ be a real partition value for every positive four-rectangle $x$, with $g=\log Z$. The same function $Z$ occurs in the four physical seed inequalities $\operatorname{shortCost}(g,b,i)\le 1/45$ and in every rectangle below.

The transfer premise `AxisQuadrature` nominates a single sequence of finite positive semidefinite complex matrices for an axis and transverse rectangle. For every positive integer time $t$, the unnormalized real trace of the $t$-th matrix power converges to $Z$ of that rectangle with this time side. The dimension may vary with the quadrature index. `HasTransfers` supplies such a sequence on each positive rectangle and axis.

1. `pressure_antitone_of_moments` proves coordinatewise monotonicity of $g(x)/\prod_i x_i$. The finite power inequality `finite_moment_order` uses one spectrum for the two times. `raw_collision` and `directional_costs` use one matrix for three times to derive the two nonlinear cost bounds. The proof fixes the regulator throughout.
2. If $N\ge4b$, `bracket_exists` finds $k\ge0$ with $4r\le N<8r$, $r=2^kb$. Set $j=k+1$, $m=2^jb$, $z=(44/45)^{2^j}$. `costs_from_seed` propagates the four initial inequalities to both required scales. `mixed_cost` uses the four actual mixed short boxes immediately preceding the cube-path steps. `exact_constants` gives $S=31931469/2000000$, conservative strip coefficient $22491/61952$, and slack $3/8-22491/61952=741/61952$.
3. `strip_from_seed` proves $2\log Z(m,N,N,N)-\log Z(2m,N,N,N)<3z/8$. `nominated_native_margin` applies to every specified positive native matrix sequence realizing the same strip partitions. Eventually the matrix is nonzero. Dividing by its maximum eigenvalue and choosing a top index $o$ gives
   $$
      w_o=1,\quad 0\le w_i\le1,\quad
      w_i^b\le44/45\ \ (i\ne o),\qquad
      \sum_{i\ne o}w_i^N<9z^2/16 .
   $$
   The estimate covers arbitrary integer $N$ in the bracket, zero eigenvalues, multiplicities and the whole spectrum. `stronger_margin_fails` exhibits the two-level spectrum $(1,49/50)$ with $b=64$ and $j=1$ for which the trace hypothesis holds and the second level has $w_i^b>(44/45)^b$. The factor in the existing `SourceRow.weight` is $44/45$ at power $b$.
4. If $P\to\infty$ along the given filter, $M>0$ eventually, and the combined transfer and seed hypotheses hold frequently on that filter, then for each $\varepsilon>0$, `frequent_native_rows` gives frequently returning regulators with finite tail below $\varepsilon$. At each, a native quadrature exists and any nominated such quadrature satisfies the bounds eventually. A finite collection of eventual tests can be imposed on its same index. `bracket_tendsto` verifies that the selected exponent escapes independently of the mesh.

## Dependencies and original-cutoff boundary

The unchanged `YM-R56/BoxRules.lean` is the only project source imported from an earlier packet. Its exact content hash appears in the replay. R54 `GraphCollision` supplies the finite collision induction adapted in `Regulator.lean`, R56 `WilsonRecursion.log_scalar` supplies the scalar exponential/logarithm estimate, and R42/R43 supply the spectral-normalization argument adapted in `MatrixMargin.lean`. The 4.35 mathlib positive-matrix spectral theorem is used on the actual matrices in these declarations.

**GAP: original instantiation.** The pinned public construction uses a different Lean/mathlib release. This packet does not instantiate its `Gauge`, Wilson integrals, schedule or selected table. A checked bridge must identify the actual rectangle target and its positive value, reproduce R54 `graph_positive` and `graph_trace_limit` and R55 `box_axis` on mixed rectangles, and identify the nominated native kernels by R37 `strip_matrix_limit` and R55 `uniform_graph`. A compatible bridge must also carry the exact finite basis type, trace normalization and original regulator order.

**GAP: source rows and continuum attachment.** R48 `SelectedRows.lean` constructs `SourceRow` using simultaneous observable tests, both shifts, source-dependent width and period room, and reflected mean, pair and four-point controls. Its existing `RectanglesAtScale` includes a period equality. To replace that premise one must insert the new native matrix and tail at the row selection, retain the schedule's even period for the reflected half-length identities, and prove `meanNear`, `pairNear`, `meanErr` and `pairErr` with uniform constants. R48 `limit_from_rows`, its support tests, and the O09/O10 attachments must then apply to the actual selected theory. R127's selected-continuum exclusion of $0<E\le u$ for every $u<\log(45/44)/L$ remains a conditional paper argument here. A physical proof of the four initial seed bounds, quantitative nontriviality of the field, and uniqueness of the continuum limit remain separate open questions.

## Replay

The offline image `claw-work/lean-agent:lean4.35.0-mathlib` used image ID `sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa` and Lean commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`. Run `sh check-native.sh "$mounted_evidence"` inside that image, with the public plan's `ledger/evidence` mounted read-only and a fresh writable temporary directory. The runner reconstructs the imported modules from source in dependency order, prints their content hashes, and checks each printed axiom list. The only warning in the clean replay comes from R56's deprecated `if_false` spelling.

## Resume here

An independent reviewer should replay `check-native.sh` from a clean container, inspect `pre`, `ScaleCosts`, `AxisQuadrature`, `RowMargin` and R48's original `SourceRow.weight`, and test the boundary between a frequent outer regulator and an eventual predicate on the **same** nominated inner quadrature. A second review can test the first possible bracket $4b\le N<8b$, the stronger-margin counterexample, and the exact original-cutoff mapping above.
