# From finite Wilson transfer data to the R112 and R118 hypotheses

**Kernel-checked, pending independent review.** `YMA08.r112_hyp` returns the actual six-field `YMR112W.Hyp`. `YMA08.r118_from_paired_kernel` returns the actual ten-field `YMR118.Hyp` for the periodic and twisted log partitions and the physical flux ratio. The inputs are finite matrices, convergence to specified rectangle integrals, symmetry and positivity. The two declarations use the same all-zero-face extension as the area-law proofs. Separate positive periodic and twisted transfer matrices cannot replace the shared center operation. `YMA08.missing_common_center` gives an explicit obstruction.

## Finite input

Axes in the prose run from 1 to 4. Their Lean indices are 0 to 3. For a positive box $x$ write $Z(x)$ for the periodic partition and $V(x)$ for the partition with a center twist through the first two axes. `lifted` uses $\log Z$ on positive boxes and zero whenever any side vanishes. `physicalFlux` uses $\rho=(Z-V)/(Z+V)$ on positive boxes with the same extension. A07 `AxisQuadrature` requires a common sequence of positive semidefinite finite matrices at all positive integer times along a specified axis, with the unnormalized traces tending to the indicated native partitions. Cardinalities may vary.

R112 takes $Z>0$, exchange of the first axis with each of the other three, and a positive transfer sequence along the first axis. R118 takes $Z>0$, $0<V<Z$, first/second-axis exchange for $Z,V$, and ordinary positive transfer sequences for $Z,V$ along axes 3 and 4. Its remaining input, `PairedWilsonTrace`, specifies the periodic sampled transfer $K_q$ along axis 1, an involution $c_q$ of its finite sample indices, and the two identities
$$
K_q(c_q a,c_q b)=K_q(a,b),\qquad
\lim_q\operatorname{Re}\sum_a(K_q^t)(c_qa,a)=V(x[1:=t])\quad(t>0).
$$
The ordinary trace of the same $K_q^t$ converges to $Z(x[1:=t])$. `paired_seam` constructs the self-adjoint commuting permutation involution $J_q$. `projection_of_seam` constructs $P=(I+J_q)/2$. `sector_traces` and `projected_quadratures` give positive compressed matrices with trace limits $A_0=(Z+V)/2$ and $A_1=(Z-V)/2$. These finite statements require neither a countably indexed exact limiting spectrum nor a strictly positive eigenvalue gap for the sampled kernel.

## Each field

Here $p_i=2F-F\circ D_i$, where $D_i$ doubles axis $i$. Every row targets the imported predicate, including its zero-side quantifiers. The Wilson identifications still needed for these abstract inputs are listed after the tables.

| R112 field | Construction and remaining input |
|---|---|
| `symm12` | `first_second` lifts the first/second exchange of positive $Z$ through log and extension. Physical source is R57 `rotated_box`. |
| `symm13` | `extended_swap` with transposition $(1,3)$, from the same R57 result. |
| `symm14` | `extended_swap` with transposition $(1,4)$, from the same R57 result. |
| `nonneg` | `one_axis` gives $p_1\ge0$ from a common positive finite transfer and positive native targets. `lifted_first` handles every zero face. The positive-box sign is also the first conclusion of R56 `native_costs`. |
| `mono` | `matrix_logconvex` gives $B^3\le A^2C$ for the same matrix at times $t,2t,4t$. Two finite Cauchy–Schwarz inequalities, passage to the three limits and logarithms give $p_1(D_1x)\le p_1(x)$ at every cost. `one_axis` and `lifted_first` apply this without a smallness condition. |
| `sharp` | `raw_collision` of A07 and the scalar R56 logarithmic bound imply $p_1(D_1x)\le(29/50)p_1(x)^2$ for $p_1(x)\le1/9$. The positive-box implication also follows from the second conjunct of R56 `native_costs`. |

| R118 field | Construction and remaining input |
|---|---|
| `le` | $V<Z$ on positive boxes is supplied by strict odd-sector positivity. `flux_fields` also gives this comparison from the sign of $\rho$ and its logarithmic upper bound. |
| `f3` | `lifted_third`, using only the positive periodic transfer along axis 3. |
| `f4` | `lifted_fourth`, using only the positive periodic transfer along axis 4. |
| `v3` | `lifted_third` applied to $V$ gives both `Tr.nonneg` and `Tr.sharp` from a **transverse twisted** transfer at axis 3. |
| `v4` | `lifted_fourth` applied to $V$ gives both `Tr` fields at axis 4. |
| `rho_nonneg` | `ratio_bounds` with $0<A_1<A_0$, since $\rho=A_1/A_0$. |
| `rho_le` | The one-term lower bound for $\tfrac12\log((1+\rho)/(1-\rho))$ in `ratio_bounds` gives $\rho\le(\log Z-\log V)/2$. |
| `le_rho` | The upper remainder bound in `ratio_bounds` gives $\log Z-\log V\le(201/100)\rho$ for $\rho\le1/100$. |
| `base` | `sector_seed` uses $C\le A_0^2$, $D\le A_1^2$ for the two doubled-sector traces, $\rho=A_1/A_0<1$, and $P=2\log(A_0+A_1)-\log(C+D)\le1/200$. It derives $\rho\le1/300$ and the neutral cost $\kappa^{(0)}\le P$. |
| `plane` | `plane_transfer` constructs R107 `TwoDir` for each **sector log** from first-axis traces and plane exchange. `sector_plane_pos` instantiates the imported `YMR107.area_law_seed` with parameter $P/2$ and one doubling. Its error is $(68/25)P$ in the logarithm, giving $\rho(2n,4n)\le(102/100)\rho(n,2n)^4$. `sector_plane` handles all zero faces. |

## Dependency and attachment inventory

* **Replayed here.** A clean offline Lean 4.35 build compiled 20 source files. All 24 named A08 outputs print exactly `propext`, `Classical.choice` and `Quot.sound`. The transcript SHA-256 is `b28744233c7b6b05710d00a044c825ae3d56fa56d4f18e13c8a4e3b962d652ad`. The source list and SHA-256 of each file are in `ledger/evidence/YM-A08/lean-audit.txt`. The imported R56 `BoxRules` and A07 finite-matrix and rectangle modules provide `AxisQuadrature`, `raw_trace` and `raw_collision`. A08 replays the scalar estimate from R56 `WilsonRecursion.log_scalar`. R107 `TwoDirectionAt.lean` supplies the actual `YMR107.area_law_seed`. R112 `SeedAllWidths.lean` and R118 `WideTori.lean` supply the exact target records and downstream theorems. The local A08 source for each target is named in the field tables and in the transcript.
* **Ordinary Wilson partition, separate toolchain.** In the pinned Wilson development, R56 `WilsonRecursion.realBox_pos` proves positivity and `native_axis` identifies the updated rectangle with a graph partition. R55 `AxisEnergy.box_axis` relates the Wilson rectangle to its chosen transfer direction. R54 `GraphTrace.graph_positive` at $\beta\ge0$ and `graph_trace_limit` give the common finite matrix and trace convergence. R57 `IsotropicBox.rotated_box` gives each transposition. A compatible adapter must identify the fixed transverse indexing, native $Z$, and its finite quadrature indices with A08. A08 did not build the pinned 4.32 source in the 4.35 image.
* **Center twist, positive-coupling SU(2).** R107b sections 2–4, in `notes/YM-R107b-seed-implies-tube-area-law.md`, gives the paper arguments for plane exchange, center action, the signed closure, and strict positivity of the odd flux sector. Positivity of the twisted partition and plane exchange of that specific center stack must be identified with A08's $V$. R54 `GraphHeat.graph_step_positive` accepts a continuous, gauge-invariant spatial half-weight. To supply `v3` and `v4` physically, the twisted half-weight, its invariance and its integrated positive transverse cycle must be constructed and identified with $V$ on mixed rectangles. The generic kernel theorem alone does not give this identity. For `PairedWilsonTrace`, the native finite quadrature must have the center pairing, exact transformed weights and the signed endpoint sum converging to that same $V$. No such original-cutoff declaration was imported. Strict $V<Z$ is distinct from the signed trace representation.
* **Existing sequence library.** `formal/YMFormal/Doubling.lean`, `doubling_cost_nonneg`, and `formal/YMFormal/ShortSide.lean`, `doubling_cost_sharp`, assume their exact `Spectrum` and moment identities at positive integer times. A08 derives the needed inequalities directly on finite sampled matrices and passes to the named target limits.
* **Physical seeds, sources and large-volume consequences.** R112 `seed_all_widths` still assumes the short-side seed $\kappa\le1/80$ at its starting scale. R59 `StrongSeed.unconditional_seed` supplies a side-one bound $1/45$ at $0\le\beta\le1/4320$, while `starting_cost` bounds it by $96\beta$. R60 `CenteredSeed.centered_start` bounds the side-one cost by $(24\beta)^2$. None supplies the seed along the requested continuum trajectory. R118 `wide_induction` and `all_widths` additionally require their scale recurrences and plane and transverse cost estimates. A08 has no observable source rows, Wilson-loop comparison, uniform boundary-state claim or continuum attachment. The physical four-dimensional mass gap remains open.

## Countermodel and review

**Kernel-checked.** `missing_center_witness` uses $Z(x)=1$, $V(x)=2^{-\prod_i x_i}$. Each has an explicit one-dimensional positive transfer in every direction. Both are symmetric and satisfy $0<V<Z$ on positive boxes. The periodic cost is zero everywhere. At $(1,2,1,1)$ the flux is exactly $3/5$, violating the `base` requirement $1/300$. `missing_common_center` rules out a common center-seam realization on this family. The obstruction concerns the abstract implication. It changes no Wilson integral.

**Resume here.** Replay `ledger/evidence/YM-A08/check-premises.sh` in the offline Lean 4.35 image with the evidence root mounted read-only and a fresh temporary directory. Verify the source hashes and the allowed axioms, unfold `PairedWilsonTrace.closed_path` and the original `Hyp` records, and audit zero faces, trace normalization, sector assignments, and the $P/2$ argument. Independently evaluate the countermodel and try replacing signed closure by separate transverse positivity. The next physical attachment is an equivariant quadrature for the original Wilson kernel together with the signed cycle identity for its center-paired endpoint. This narrows the missing operator input to explicit finite weights and a named integral. Independent cross-family review is pending.
