# YM-A05 — What the formal library states

Grok 4.7 (unattended session), 2026-12-10. Unreviewed draft. The packet for this audit is `tasks/YM-A05b.md`. The file `tasks/YM-A05.md` is a different task and was not edited. No Lean build was run. Existing Lean files were not edited.

## Result

Conditional on a short-side seed, the library contains abstract ratio bounds. It does not contain a mass gap for the Wilson theory, and this note does not claim one.

The declaration `conditional_gap_short` (`formal/YMFormal/ShortSide.lean`, lines 268–274) says the following. Let $F$ be a real function of four natural-number sides, let $n\ge 1$, and let $r$ be a sequence of nonnegative reals. Assume that every directional doubling cost is nonnegative on every box with all sides positive, and that a cost at most $1/9$ on such a box doubles to at most $(29/50)$ times its square. Assume that every directional short-side cost at scale $n$ is at most $1/80$. Assume that, in one fixed direction $i$ and at every dyadic scale, $r(k)$ raised to the power $2^k n$ is at most $e^{\kappa_i(2^k n)}-1$. Then $r(k)^n\le 1/2$ for every $k$. The exponent on the conclusion is the seed length $n$, so the bound does not deteriorate as $k$ grows. The sequence $r$ is not identified with a Wilson eigenvalue inside this declaration.

For the elementary $\mathbb Z_2$ gauge theory, `z2_gap_short` (`ShortSide.lean`, lines 332–334) discharges every hypothesis of that statement when $0\le\beta\le 1/(80\cdot 192\cdot n^4)$ and $n\ge 1$. The conclusion is that `z2Ratio` at transverse side $2\cdot(2^k n)$, raised to the power $n$, is at most $1/2$. `z2Ratio` (`Z2.lean`, lines 275–276) is entry $1$ divided by entry $0$ of `z2Spec` on the transverse cube of that side. That spectrum is the sorted spectrum of the $\mathbb Z_2$ transfer matrix (`layerSpec`, `specSeq`). This is a strong-coupling statement about $\mathbb Z_2$. It is not a statement about $SU(2)$.

For a value `G : Gauge` and $\beta\ge 0$, `YM.GraphWilson.native_costs` (`ledger/evidence/YM-R56/WilsonRecursion.lean`, lines 96–99) gives nonnegativity of the side cost of `logBox G β`, the $1/9\to 29/50$ bound, and the $3/16\to 5/8$ bound, when the doubled side is positive. `logBox` (line 33) is the logarithm of `realBox` after `natDims` (line 32), and `natDims` sends each coordinate $x_i$ to $\max(1,x_i)$. A zero coordinate other than the doubled side is read as side $1$. The doubled side remains a positive hypothesis. `wilson_short_recurrence` (lines 103–105) still takes the seed $\kappa\le 1/45$ as a hypothesis and concludes only the next short-side cost, $\kappa(2n)\le 44\kappa^2$. The seed, the identification of a ratio $r$ with an eigenvalue, permutation symmetry of $\log Z$, and monotonicity of an arbitrary cost are not conclusions of these two declarations. The type `Gauge` is used and is not defined in this clone. The import chain leaves this clone at `YM.Slice.Ordered`, as recorded below.

The structure `Hyp` of `ledger/evidence/YM-R112/SeedAllWidths.lean` (lines 69–76) is not a consequence of the hypotheses of `box_short_recurrence` alone. A paper bridge is stated below. It adds permutation symmetry, monotonicity of each directional cost on positive-side boxes, and the extension by zero on any box with a zero side. That bridge is a paper argument. Its label is **conjectured**.

Monotonicity does not follow from nonnegativity, the $1/9$ estimate, and permutation symmetry. For every integer $t\ge 2$ and every real $c>1/9$, the function that equals $c$ when every side is at most $t$, and equals $0$ otherwise, satisfies those three properties on every positive-side box and fails monotonicity at $u=(\lfloor t/2\rfloor,1,1,1)$ in direction $0$. The case split is below. It is a paper proof, so its label is **conjectured**. The function is not a Wilson free energy.

The declarations unfolded in the section “Modules outside the short-side chain” do not discharge the Wilson seed. Two of them are further conditional statements at the separate threshold $1/45$. `seed_half_impurity` (`QuadratureGap.lean:114–120`) and `full_period_excited_bound` (`SlabComparison.lean:120–127`) each assume a `Spectrum` and the trace identity on every positive-side box, in every direction, together with a short-side cost at most $1/45$ in every direction. They conclude a half-period impurity and a doubled-period excited sum. They are not `conditional_gap_short`, and they are not a theorem about the Wilson theory. The lemmas `certified_cost_of_polynomial`, `wide_seed_from_boundary_force`, and `influence_purity_seed` turn a numerical hypothesis into a logarithm at most $1/45$. Those declarations leave that numerical hypothesis open for the Wilson theory.

`jointExistence_mass_gap_from_seed` (`ledger/evidence/YM-O10/GapForm.lean:155–166`) does not discharge that seed. Given `g.IsSimple`, it asserts a construction `run` with `run.Realizes`, and then an implication: if, for a positive integer $L$, the coupling is eventually nonnegative and, in every direction, `shortCost` of `logBox` at lattice side $L\cdot(\mathrm{denominator}\, N).\mathrm{val}$ is at most $1/45$, then some sequence of volumes has `GapAbove` for every $b$ with $44/45<\exp(-L b)$. The docstring on lines 148–154 calls that product the physical length $L$. `GapAbove` (lines 134–139) is a conjunction. In the Wightman theory of the limit, vectors orthogonal to the vacuum give no spectral mass to energies $p_0\le b$, and the same bound holds for every vacuum sector of one phase reconstruction. The seed stays inside the implication. The mass gap of the Wilson theory stays open.

The abstract area-law statements in `ledger/evidence/YM-R107/TwoDirection.lean` and `TwoDirectionAt.lean` are kernel-checked against transcripts whose SHA-256 matches the present files. They assume the structure `TwoDir`. The transcripts say that a lattice model satisfying `TwoDir` is not established.

`box_axis` (`ledger/evidence/YM-R55/AxisEnergy.lean:68–69`) equates `boxPart` with `graphPart` of the transverse lengths, at time extent `(d a).val`, for every real $\beta$ and every `G : Gauge`. It states no cost bound. `graph_step_positive` (`ledger/evidence/YM-R54/GraphHeat.lean:67–69`) concludes that `gaugeHeat` is an `NNKernel` when $\beta\ge 0$, the weight is continuous, and the weight is invariant under `paint`. `wide_box_short_recurrence` (`ledger/evidence/YM-R56/BoxRules.lean:239–246`) assumes $n\ge 1$, nonnegativity, the $1/9\to 29/50$ estimate, the $3/16\to 5/8$ estimate, $\kappa\le 1/45$, and a short-side cost at most $\kappa$ in every direction, and concludes only that the next short-side cost is at most $44\kappa^2$. The proof of `wilson_short_recurrence` (`WilsonRecursion.lean:106–108`) calls that theorem on `logBox`. It takes the three estimates from `native_costs` and passes $\kappa\le 1/45$ and the short-cost bound through unchanged. `dyadic_cost` (`WilsonDyadic.lean:30–32`) iterates the same call and still assumes the short cost at the first scale is at most $1/45$. The layer theorems in `formal/YMFormal/Layer.lean` are statements about configurations in $\{\pm 1\}$, with an arbitrary spatial energy. `layerZ_eq_trace` (lines 120–121) needs $t\ge 1$ and does not need $\beta\ge 0$. `transfer_posSemidef` needs $\beta\ge 0$. None of these declarations discharges the Wilson seed.

## Labels

| Statement | Label |
|---|---|
| `conditional_gap_short`, as read at `ShortSide.lean:268–294` | kernel-checked only as a module record: `ledger/evidence/YM-R29/lean-audit.txt` line 13 names `YMFormal.ShortSide`, and line 24 lists the axioms `propext`, `Classical.choice`, `Quot.sound`. The record has no source hash. This session did not rebuild. |
| `z2_gap` and `z2_gap_short` | same module record for `YMFormal.Z2` and `YMFormal.ShortSide` (`YM-R29/lean-audit.txt` lines 12–13). No source hash. |
| `YMR112W.recurrence_step`, `frozen_recurrence`, `seed_all_widths`, `tube_seed_all` | kernel-checked. `SeedAllWidths.check.txt` names each declaration and the same three axioms. The SHA-256 recorded there equals the hash of the present `SeedAllWidths.lean`. |
| `YMR112.cost_growth`, `tube_seed` | kernel-checked, by the same test against `CostGrowth.check.txt`. |
| `YM.GraphWilson.native_costs`, `wilson_short_recurrence` | the names and the three axioms appear in `ledger/evidence/YM-R56/lean-audit.txt` lines 174–175. That file does not hash the source and does not print the statements. |
| The bridge from positive-side costs, symmetry, and monotonicity to `Hyp` | conjectured. Paper argument in this note. Not formalized. |
| For $t\ge 2$ and $c>1/9$, the plateau $F$ satisfies nonnegativity, the $1/9$ estimate, and permutation symmetry, and fails monotonicity | conjectured. Paper case split below. The finite scan in `ledger/evidence/YM-A05/plateau_costs.txt` is reproduced. |
| `seed_half_impurity`, `full_period_excited_bound` | conditional on a seed $\le 1/45$. `SlabComparison` is module-recorded (`ledger/evidence/YM-R24/lean-audit.txt` lines 1–2, nine theorems; `YM-R29/lean-audit.txt` line 21). No opened report names `YMFormal.QuadratureGap`. Neither source is hashed. |
| `certified_cost_of_polynomial`, `wide_seed_from_boundary_force` | module-recorded (`YM-R22/lean-audit.txt` lines 1–2, six theorems; `YM-R29` lines 20 and 22). Arithmetic implications. The numerical hypotheses are open for Wilson. No source hash. |
| `influence_purity_seed`, `influence_strip_covariance`, and the declarations in `InfluenceFloor`, `SmoothStar`, and `BulkDiameter` | no opened axiom report. Not labeled kernel-checked. None discharges a Wilson seed. |
| `mesh_bound`, `casimir_of_killing`, `slope_values`, and the lemmas in `PhaseFilter`, `TransverseSign`, `ReplicaSwap`, `VacuumLimit`, `DiskMoments`, and `ColorObserver` | module-recorded at the `YM-R29` lines named in the inventory. No source hash. They do not discharge a seed. |
| `YMR107.recurrence`, `iterate`, `area_law`, `area_law_at`, `area_law_seed` | kernel-checked. `TwoDirection.check.txt` and `TwoDirectionAt.check.txt` name them and the three axioms. The SHA-256 of each present file equals the hash recorded for it. The transcripts say that a lattice model satisfying `TwoDir` is not established. |
| `jointExistence_mass_gap_from_seed` | declaration-named in `ledger/evidence/YM-O10/lean-audit.txt` line 199, with the three axioms. No source hash. Conditional on the eventual seed $\le 1/45$. |
| `box_axis`, `graph_step_positive`, `bare_positive`, and `wide_box_short_recurrence` in the evidence files | declaration-named in `ledger/evidence/YM-R56/lean-audit.txt` at the lines given below, with the three axioms. No source hash. The name `wide_box_short_recurrence` is also the library theorem. None discharges the Wilson seed. |
| `rectangular_cycle`, `native_costs`, `dyadic_cost`, `seed_original_ratio` | declaration-named in the same audit, lines 144–148 and 169–178, with the three axioms. No source hash. The cost iteration keeps the seed $\le 1/45$. |
| `layerZ_eq_trace`, `transfer_posSemidef`, `layerSpec_spectrum` | module-recorded: `ledger/evidence/YM-R29/lean-audit.txt` line 10 says `YMFormal.Layer`. That line does not name the declarations and does not hash the source. The spatial energy is arbitrary and the links lie in $\{\pm 1\}$. |
| The four-dimensional seed, and a mass gap for the Wilson theory | open. No declaration read here discharges them. |

## How a report is read

`formal/MAP.md` says the check is `formal/check.sh --strict`, with no `sorry`, and with only the axioms `propext`, `Classical.choice`, and `Quot.sound`. This session did not run that script. A declaration is called kernel-checked here only in the sense of the table above. A module line that does not hash the source does not, by itself, identify the bytes now on disk with the bytes that were compiled.

The opened module records are `ledger/evidence/YM-R11/autoimplicit/check-strict-final-2026-11-29.txt` (125 theorems, through `Mesh`, and `ShortSide`), the sibling file with `autoImplicit` off (123 theorems, through `ShortSide`, without `Mesh`), `ledger/evidence/YM-R28/lean-audit.txt` (180 theorems, through `BoundaryCovariance`), `ledger/evidence/YM-R29/lean-audit.txt` (182 theorems, through `ColorObserver`), and `ledger/evidence/YM-R21/lean-audit.txt` (`CollisionSeed`, 16 theorems). Each of these ends with the same three axioms.

`formal/check.sh` line 14 also names `YMFormal.Influence`, `InfluenceFloor`, `QuadratureGap`, `SmoothStar`, and `BulkDiameter`. No opened report names those five modules. They are not labeled kernel-checked in this note.

Single-module reports opened for this inventory, each ending with the same three axioms and none printing a source hash, are `ledger/evidence/YM-R08/lean-audit.txt` (`VacuumLimit`, one theorem), `YM-R13/lean-audit.txt` (`ReplicaSwap`, eight), `YM-R14/lean-audit.txt` (`PhaseFilter`, four), `YM-R17/lean-audit.txt` (`TransverseSign`, one) together with `YM-R17/countable-lean-audit.txt` (four), `YM-R18/lean-audit.txt` (`DiskMoments`, one), `YM-R22/lean-audit.txt` (`WeightApproximation`, six), and `YM-R24/lean-audit.txt` (`SlabComparison`, nine). Where a count is stated below, it was compared with the number of `theorem` lines in the present file. A matching count is not a hash match.

`formal/Audit/Toy.lean` is not in that module list. Its six theorems end in `sorry` (lines 10–15). `toy_false` (line 11) omits $0\le a$. Those statements are not theorems of the chain.

## The chain, after one unfolding

Indices: in `Purity.lean` lines 9–11 the comment says `lam 0` is $\lambda_1$ and `lam 1` is $\lambda_2$. The structure `Spectrum` (lines 36–40) requires $0<\mathrm{lam}(0)$, $0\le\mathrm{lam}(j)\le\mathrm{lam}(0)$, and summability. It does not require the tail to be decreasing. `specSeq` (`MatrixSpectrum.lean`, lines 29–30) pads `eigenvalues₀` with zeros, and `spectrum_specSeq` (lines 62–64) uses `eigenvalues₀_antitone`, so index $0$ is a largest eigenvalue and index $1$ is a second largest, with multiplicity. `z2Spec` is `layerSpec`, which is `specSeq` of the transfer matrix (`Layer.lean`, lines 240–242; `Z2.lean`, lines 222–224). An abstract `Spectrum` supplied by a caller need not be sorted. A bound on `lam 1 / lam 0` is then a bound on those two entries.

Purity, one unfolding (`Purity.lean`): $\mathrm{partition}(\lambda,n)=\sum_j\lambda_j^n$, and $\mathrm{purity}(\lambda,n)=\mathrm{partition}(\lambda,2n)/\mathrm{partition}(\lambda,n)^2$. `purity_bounds` (line 101) assumes `Spectrum` and $n\ge 1$, and concludes that the purity equals $(1+q)/(1+s)^2$, is at most $1$, that the excited sum $s$ is at most $1/\mathrm{purity}-1$, that this quantity is at most $2s+s^2$, and that the excited sum at $2n$ is at most $s^2$. The comment at lines 12–13 says that $Z(n)=\operatorname{Tr} T^n$ is not formalized in that file.

`doublingCost` ( `Doubling.lean`, line 36) is $2\log\mathrm{partition}(t)-\log\mathrm{partition}(2t)$. For a `Spectrum` and $t\ge 1$ it equals $-\log\mathrm{purity}$ (line 39), it is nonnegative (line 49), and if it is at most $1/4$ then the cost at $2t$ is at most $4$ times its square (line 63). `doubling_cost_sharp` (`ShortSide.lean`, line 49) replaces $1/4$ and $4$ by $1/9$ and $29/50$. The docstring on line 37 says the constant $10577/10000$; the theorem on line 39 says $10578/10000$. The declaration is the larger constant.

`sideCost F i x` (`Rectangle.lean`, lines 346–347) is $2F(x)-F(x\text{ with side }i\text{ doubled})$. `shortBox n i` has side $n$ in direction $i$ and side $2n$ in the other three (`ShortSide.lean`, line 207). `shortCost` is the side cost of that box (line 210). The comment on line 209 and `shortCost_eq` (line 212) agree: the short cost is $2F(\mathrm{shortBox})-F(2n,2n,2n,2n)$. When $F=\log Z$, that is $2\log Z(n;2n,2n,2n)-\log Z(2n,2n,2n,2n)$.

`box_short_recurrence` (lines 239–244) assumes $n\ge 1$, nonnegativity of every directional side cost on positive-side boxes, the $1/9\to 29/50$ estimate on those boxes, $\kappa\le 1/80$, and $\mathrm{shortCost}(F,n,i)\le\kappa$ in every direction. It concludes $\mathrm{shortCost}(F,2n,i)\le 40\kappa^2$. The proof reduces to `short_side_recurrence` on the exponent picture `atScale F n`.

`conditional_gap_ratio` (`RankOne.lean`, lines 44–49) assumes $c_1\ge 2$, nonnegative $\delta$ and $r$, the recurrence $\delta(k)\le 1/(2c_1)\Rightarrow\delta(k+1)\le c_1\delta(k)^2$, the start $\delta(0)\le 1/(2c_1)$, and $r(k)^{2^k n}\le e^{\delta(k)}-1$. It concludes $r(k)^n\le 1/2$. It does not require $n\ge 1$ or $\delta(k)>0$. The omission of $n\ge 1$ does not yield a counterexample at $n=0$. There $r(k)^0=1$, so the printed conclusion would be $1\le 1/2$. The start and $c_1\ge 2$ force $\delta(0)\le 1/(2c_1)\le 1/4$. For every integer $k\ge 2$, $k!\ge 2\cdot 3^{k-2}$, with equality only at $k=2$ and $k=3$. The comparison $24>2\cdot 3^{2}$ starts a strict inequality, and the step from $k$ to $k+1$ multiplies by $k+1\ge 5>3$, so the inequality remains strict for every larger $k$. The geometric majorant of the tail of $\exp(1/4)$ from degree $4$ equals $1/4224$, and the series lies strictly under it. The sum through degree $3$ is $493/384$, and $493/384+1/4224=113/88$, so $\exp(1/4)-1<25/88<1$. The defect hypothesis at scale $k=0$ would require $1\le e^{\delta(0)}-1<1$. The declaration still does not list $n\ge 1$. `conditional_gap_short` does list it. The logarithmic `conditional_gap` (`ConditionalGap.lean`, lines 56–61) does require $\delta(k)>0$ for every $k$, and concludes $(\log 2)/n\le\mathrm{gap}(k)$. A zero defect makes that logarithmic statement inapplicable. The ratio statement remains applicable and gives $r(k)^n\le 1/2$.

`conditional_gap_short` sets $\delta(k)$ to the supremum of the four short-side costs at scale $2^k n$, takes $c_1=40$, and uses $1/80=1/(2\cdot 40)$. The seed hypothesis is the closed inequality $\le 1/80$, not equality with $1/80$. A smaller seed still satisfies it.

The cube-defect chain is a different constant. `conditional_gap_of_boxes` (`Rectangle.lean`, lines 402–409) uses the estimate at $1/4$ with factor $4$, the seed $\Delta(n)\le 1/7480$, and $c_1=3740$. `conditional_gap_strong_coupling` (`Seed.lean`, lines 164–175) adds $0\le$ the upper bound on $\beta$ written as $\beta\le 1/(7480\cdot 192\cdot n^4)$ and the plaquette bound $-2\beta\cdot 6\prod x_k\le F(x)\le 0$. `z2_gap` (`Z2.lean`, lines 302–304) discharges that package for `z2F` and concludes `z2Ratio` at side $2^k n$, raised to the $n$, is at most $1/2$. The transverse side in `z2_gap` is $2^k n$. The transverse side in `z2_gap_short` is $2\cdot(2^k n)$. The two theorems are not the same statement.

The $1/45$ chain is also different. `wide_box_short_recurrence` (`CollisionSeed.lean`, lines 151–158) assumes the $1/9\to 29/50$ estimate and a terminal estimate $p\le 3/16\Rightarrow p(2)\le(5/8)p^2$, takes $\kappa\le 1/45$, and concludes the next short cost is at most $44\kappa^2$. `conditional_gap_wide_short` (lines 198–209) reduces a $1/45$ seed to `conditional_gap_short` at scale $32n$, and the conclusion is $r(k)^{32n}\le 1/2$. `transfer_gap_of_wide_seed` (lines 237–242) still assumes the seed $\le 1/45$. It assumes a `Spectrum` and a trace identity in every direction, and concludes the same power $32n$ for every excited index. `z2_all_ratios_of_wide_seed` (lines 318–321) discharges the trace identity for $\mathbb Z_2$ and still assumes the seed.

## Premises of “seed implies gap”

The sentence read from the library is the conclusion of `conditional_gap_short`: under the hypotheses of that declaration, $r(k)^n\le 1/2$. Each premise:

| Premise | Where it is discharged | Where it stays open |
|---|---|---|
| $n\ge 1$ and $r(k)\ge 0$ | $\mathbb Z_2$: `z2Ratio_nonneg` (`Z2.lean:278`), used at `ShortSide.lean:328` | Wilson: `wilson_short_recurrence` has no ratio $r$ |
| Side costs nonnegative on positive-side boxes | $\mathbb Z_2$: `z2_nonneg` (`Z2.lean:260`). A `Gauge` value: `native_costs`, first conjunct, when the doubled side is positive | Not a theorem for a named $SU(2)$ element. `Gauge` is not defined in this clone |
| $1/9\to 29/50$ | $\mathbb Z_2$: `z2_estimate_sharp` (`ShortSide.lean:298`). A `Gauge` value: `native_costs`, second conjunct | Same remark on `Gauge` |
| Short cost $\le 1/80$ in every direction | $\mathbb Z_2$: `z2_gap_short`, from `shortCost_le_boxDefect`, `seed_of_wilson_bound`, and `z2F_bounds`, when $0\le\beta\le 1/(80\cdot 192\cdot n^4)$ | Open for Wilson. `wilson_short_recurrence` and `dyadic_cost` (`WilsonDyadic.lean:30–32`) take a seed $\le 1/45$ as a hypothesis. `seed_original_ratio` (line 45) takes the same hypothesis |
| $r(k)^{2^k n}\le e^{\kappa_i(2^k n)}-1$ | $\mathbb Z_2$: `z2_from_shortCost` (`ShortSide.lean:308`), using `ratio_pow_le_defect` and `z2Spec` | Open for Wilson. `transfer_gap_of_wide_seed` discharges the corresponding bound from an explicit trace identity, which `z2_all_ratios_of_wide_seed` supplies for $\mathbb Z_2$ and which is not supplied for Wilson in the declarations read here |
| Monotonicity of a cost under doubling its own side, at every size | Not a hypothesis of `conditional_gap_short` | Not a theorem of `Doubling.lean`. It is a field of `YMR112W.Hyp` |
| Permutation symmetry of $F$ | Not a hypothesis of `conditional_gap_short`. The short-side proof quantifies costs in every direction separately | Stated as a paper lemma in the comment at `SeedAllWidths.lean` lines 22–23, and not formalized there |
| Short cost $\le 1/45$, a `Spectrum`, and the trace identity, in `seed_half_impurity` and `full_period_excited_bound` | Not discharged | Both take $\forall i,\ \mathrm{shortCost}\,F\,n\,i\le 1/45$ (`QuadratureGap.lean:119`, `SlabComparison.lean:125`), and both take the spectrum and trace hypotheses on every positive-side box |
| The purity margin of `quadrature_ratio_thermal` | Not discharged | $1/\mathrm{purity}(\lambda,2^k n)-1\le 3\big((44/45)^{2^k}/44\big)$ is a hypothesis (`QuadratureGap.lean:11`) |
| The polynomial sandwich of `certified_cost_of_polynomial` | Not discharged | The bounds on $v_s,v_d$ and the finite cost $\le 7/360$ are hypotheses (`WeightApproximation.lean:99–104`) |
| The mean bound of `wide_seed_from_boundary_force` | Not discharged | $4(1-\mathrm{purity})\le\mathrm{mean}\le 4\big(1-e^{-1/45}\big)$ is the hypothesis (`BoundaryCovariance.lean:92–93`) |
| The deficit of `influence_purity_seed` | Not discharged | $1-P\le 1/46$ is the only hypothesis (`Influence.lean:81`) |
| The geometric hypotheses of `influence_strip_covariance` | Not discharged | Row sums, reach, support, and oscillation bounds are hypotheses (`Influence.lean:124–134`). The conclusion does not remove them |

`LocalLimit.decay` (`Seed.lean`, lines 194–195) is a further conditional statement. `finite_bound` and `tendsto` are fields of the structure (lines 188–190), so they are assumptions. The conclusion is an infinite-volume correlation bound $|C(t)|\le\|A\|^2\,2^{-t/n}$, given $r(k)^n\le 1/2$. Nothing read here constructs a `LocalLimit` for the Wilson theory.

## Strength and vacuity

The following are readings of the declarations, with file and line.

1. `Spectrum` does not order the tail (`Purity.lean:36–40`), while the comment on lines 9–11 writes a decreasing enumeration. For a sorted `specSeq` the comment matches the construction (`MatrixSpectrum.lean:7–9` and `62–64`). For a bare `Spectrum`, a bound on entry $1$ can miss the second largest eigenvalue, or can name a small entry while a larger later entry exists. The $\mathbb Z_2$ theorems use `z2Spec`, so they use the sorted sequence. An abstract caller of `conditional_gap_short` chooses $r$. Seriousness: high if a note treats every `Spectrum` as a decreasing eigenvalue list; settled for $\mathbb Z_2$ by `layerSpec`. What would settle the abstract case is a hypothesis that the sequence is antitone, or a restriction of the gap theorems to `specSeq`.

2. `conditional_gap` requires $\delta(k)>0$ (`ConditionalGap.lean:57`). The file’s own comment (lines 15–16) says a zero defect makes the logarithm undefined and the gap infinite. The ratio form (`RankOne.lean:41–49`) is the one used by `conditional_gap_short`, and it allows a zero defect. Seriousness: the logarithmic statement is empty on a rank-one spectrum; the ratio statement is the one in the short-side chain.

3. `F` in `box_short_recurrence`, `conditional_gap_short`, and `Hyp` is an arbitrary real function of four sides. The headers of `SeedAllWidths.lean` (lines 7–9) and `CostGrowth.lean` (lines 7–9) say so. Seriousness: this is the intended conditional form. It becomes a statement about Wilson only where a later declaration instantiates $F$. The instantiation read here is `logBox G β` for `G : Gauge`, and the seed remains a hypothesis there.

4. `logBox` (`WilsonRecursion.lean:33`) applies `natDims`, which replaces a coordinate $x_i$ by $\max(1,x_i)$ (line 32). `native_costs` assumes only that the doubled side is positive (line 96). A zero in another coordinate is read as side $1$. Seriousness: low for the positive-side recurrence, which passes positive sides. It means the declaration is not a statement about a side of length zero.

5. `z2_gap` and `z2_gap_short` both conclude a ratio to the power $n$. They use different transverse sides and different upper bounds on $\beta$, $1/7480$ and $1/80$. `notes/YM-F02-z2-end-to-end.md` lines 7–9 describes `z2_gap`, including the transverse side $2^k n$ and the factor $7480$. That description matches `Z2.lean:299–304`. It does not describe `z2_gap_short`.

6. `notes/YM-R69-tuned-volume-rows.md` says that `native_costs` gives the one-step bounds and that, from a cost at most $3/16$, every later cost is at most the present cost and the costs tend to zero. The declaration (`WilsonRecursion.lean:96–99`) is one step: if $p\le 3/16$ then the doubled cost is at most $(5/8)p^2$, together with the $1/9$ bound and nonnegativity. The comparison $(5/8)(3/16)^2=45/2048<3/16=384/2048$ shows that one doubled cost remains inside the hypothesis and is at most $p$ when $0\le p\le 3/16$. The infinite iteration is not the text of the declaration. Seriousness: moderate as a reading hazard. The one-step arithmetic is elementary and is not kernel-checked in this session.

7. `Audit/Toy.lean:11`, `toy_false`, is false for $a=-2$ and $b=-1$, since the square reverses the inequality, and the proof is `sorry`. The file’s header says these are development statements for a checker. They are not in `check.sh`. Seriousness: none for the gap chain.

8. `Spectrum.le_top` (`Purity.lean:39`) makes index $0$ a maximum. It does not order the tail, and it does not say that the sequence lists every eigenvalue. `quadrature_ratio_thermal` (`QuadratureGap.lean:12`) bounds $(\lambda_{j+1}/\lambda_0)^n$ for every stored index $j$. If the second largest eigenvalue was omitted from the sequence, the bound does not see it. The comment at `Purity.lean:9–11` writes a decreasing enumeration. Seriousness: the same high reading hazard as item 1, now attached to a $1/45$ statement as well as to the $1/80$ chain.

9. `mesh_bound` (`Mesh.lean:23–27`) is a comparison of two real functions. The header (lines 12–14) says that nothing identifies them with partition functions and that the lemma holds for every gauge group. It does not discharge a seed. Carrying a strong-coupling seed across an interval of $\beta$ by this loss would not name a step true for $SU(2)$ and false for $U(1)$. The lemma itself is not such a proposal. Seriousness: high if it is read as an infrared argument; none as a convex-analysis bound.

10. `casimir_of_killing` (`Casimir.lean:62–63`) concludes $C=2N^2$ from $0<N$, $t\neq 0$, and $2Nt=-C\big(-(1/N)t\big)$. `slope_values` (lines 69–71) substitutes $C=2N^2$ into $11C/(24\pi^2)$ and obtains $11/(3\pi^2)$ and $33/(4\pi^2)$. The header (lines 14–15) says that the identification of this trace with the real trace on $\mathfrak{su}(N)$ is not formalized. Seriousness: high if the arithmetic is cited as the Casimir of $SU(2)$; the file already marks that identification as absent.

11. `ledger/evidence/YM-R17/lean-audit.txt` line 3 says that `YMFormal.TransverseSign` has one theorem. The present file has four theorem declarations (lines 8, 46, 74, and 94). `ledger/evidence/YM-R17/countable-lean-audit.txt` line 3 says four theorems, which matches that count. Neither file hashes the source. Seriousness: moderate. A one-theorem report must not be read as a check of the three later declarations. A matching count is still not a hash match.

12. Several comments name an object the declaration does not mention. `TransverseSign.lean:92–93` calls indices $0$ and $1$ the trivial and fundamental labels in the Wilson character sum; the hypotheses are summability, total mass one, a sign condition, and one strict pair. `BoundaryCovariance.lean:44–45` says that, with squared amplitude mass one, the left side is twice the purity deficit; the theorem does not assume that the mass is one, and the left side is an overlap of the amplitudes $a(i)$. `ReplicaSwap.lean:101–103` says that the conclusion bounds the negative logarithm of a purity; the quantity is $-\log\sum_{p,q}\big(\sum_i a_{i p}a_{i q}\big)^2$, which is not `purity` (`Purity.lean:33`). `formal/MAP.md` line 41 uses the same word for that Gram quantity. `WeightApproximation.lean:73` says “excited-spectrum majorization”; `excited_trace_majorization` (lines 74–77) compares two arbitrary nonnegative summable series. `PhaseFilter.lean:40` and `SmoothStar.lean:25–26` assign the scalar inputs to a spectral mass and to a Haar integral; those inputs are hypotheses. Seriousness: moderate as a reading hazard. The declarations are the statements.

13. `influence_purity_seed` is an implication from $1-P\le 1/46$. If $P\le 0$, then $1-P\ge 1>1/46$, so the hypothesis fails. If $P>1$, the conclusion $-\log P\le 1/45$ is immediate and does not force $P$ near $1$. The same pattern holds for `wide_seed_from_boundary_force`: the two bounds on the mean cannot hold for a nonpositive purity, because $4(1-\mathrm{purity})\ge 4$ while $4\big(1-e^{-1/45}\big)<4$. Seriousness: low. The interesting case is a purity in $(0,1]$, and the Wilson identification is still open.

14. `certified_cost_of_polynomial` does not evaluate a Wilson integral. Read from the proof at lines 106–117: the logarithm gap is at most $96 n^4\log(1/(1-\delta))$, the inequality $\log(1/(1-\delta))\le 2\delta$ for $0\le\delta\le 1/2$ is derived at lines 107–111, and $96\cdot 2=192$. The hypothesis $69120\,n^4\delta\le 1$ then limits that gap by $1/360$, because $192\cdot 360=69120$. Adding the finite-cost hypothesis $7/360$ gives $8/360=1/45$. This arithmetic was checked by direct multiplication in this session. It is a reading of the proof, not a separate kernel check. The polynomial bounds remain hypotheses.

15. The comment at `Rectangle.lean:399–401` says that $r(k)$ is $\lambda_2/\lambda_1$ at side $2^k n$. `conditional_gap_of_boxes` (lines 402–409) takes $r$ to be an arbitrary nonnegative sequence obeying the exponential bound by the cube defect. The identification is not a hypothesis and not a conclusion. Seriousness: the same high reading hazard as item 1. The file ends at line 420, inside the proof of that theorem.

16. `area_law` (`TwoDirection.lean:225–230` and `TwoDirectionAt.lean:229–233`) includes $\kappa(F_1,n)\le 1/19$ and $(12/5)\kappa(F_1,n)\le q$. The proof clears both bindings at `TwoDirection.lean:232` and `TwoDirectionAt.lean:235`. `area_law_at` (`TwoDirectionAt.lean:269–274`) does not take them. The stated theorem asks for more than the argument uses. Seriousness: low. A caller who lacks a small cost for $F_1$ uses `area_law_at`.

17. The name `jointExistence_mass_gap_from_seed` can be read as a proof of the mass gap. The statement is an existence conjunct, given `IsSimple`, and a conditional spectral band. The comment at `ExistencePeriods.lean:51–55` says that the seed is the only premise of the gap clause. The existence conjunct does not depend on the seed. Seriousness: high as a reading hazard. The seed and the Wilson mass gap stay open. The supporting predicate `Realizes` is imported; its definition is not one of the local declarations read in `GapForm.lean`.

18. `box_axis` (`AxisEnergy.lean:68–69`) equates two integrals for every real $\beta$. `graph_step_positive` (`GraphHeat.lean:67–69`) assumes $\beta\ge 0$. The equality does not carry the sign hypothesis. Seriousness: low. Positivity of the heat kernel is the statement of `graph_step_positive` and of `torus_positive`.

19. `BoxRules.lean` and `formal/YMFormal/` both declare `exp_sub_one_le_ninth`, `log_collision_small`, and `wide_box_short_recurrence`. `ledger/evidence/YM-R56/lean-audit.txt` lines 166–168 name those three identifiers and do not name a file. There is no source hash. The displayed statement of `wide_box_short_recurrence` agrees in the two files, as read below. That agreement was not checked by a hash. Seriousness: moderate. A kernel transcript would have to name the file it compiled.

20. `bare_positive`, `graph_step_positive`, `box_axis`, and `cost_swap` do not state a property that holds for $SU(2)$ and fails for $U(1)$. `cost_swap` (`BoxRules.lean:18–19`) is an identity for every real function of four exponents. The heat and energy theorems quantify over `Gauge`. Seriousness: high if one of them is cited as the step that produces a weak-coupling seed. The statements are an algebraic identity, an equality of integrals, and positivity of a kernel.

21. `shortE` (`BoxRules.lean:80`) puts a coordinate equal to $0$. `atScale` (line 54) sends that coordinate to the side $n$. `wide_box_short_recurrence` assumes $n\ge 1$ (line 239), and its proof uses $0<n\cdot 2^{e_k}$. Under that hypothesis the exponent $0$ is not a geometric side of length $0$. Seriousness: low.

22. `realBox_pos` (`WilsonRecursion.lean:16`) has no hypothesis $\beta\ge 0$. The integrand $\exp(-\beta\cdot\mathrm{spaceEnergy})$ is positive for every real $\beta$, and the theorem says the integral is positive. `native_costs` and `graph_positive` assume $\beta\ge 0$. Seriousness: low. Positivity of the integral is not positivity of the transfer kernel.

23. `rectangular_cycle` (`GraphTrace.lean:37–38`) states the closed-trace identity for every natural number $t$, with no hypothesis $t>0$. `graph_trace_limit` and `rectangular_collision` assume $t>0$. The empty time extent was not evaluated. Seriousness: low. The short-side theorems use a positive length.

24. `seed_original_ratio` (`WilsonDyadic.lean:45–48`) concludes a bound with factor $2$. Its proof calls `exp_sub_one_le_ninth`, whose factor is $10578/10000$, and $10578/10000\le 2$. The stated factor is weaker than the lemma it cites. Seriousness: low.

25. `dyadic_cost` (`WilsonDyadic.lean:30–44`) can be read as removing the seed, because the costs at the later scales are bounded. The statement assumes the short cost at scale $n$ is at most $1/45$, and the induction uses that bound as the seed of `wilson_short_recurrence`. Seriousness: high if the iteration is cited as a proof of the seed. The seed stays a hypothesis.

26. `Layer.lean` quantifies the spatial energy `Es` over every real function of the spatial configurations (lines 6–8 and 110–113), and the links take values in $\mathbb Z^\times$. `shift` is an arbitrary function. Nothing in the file names a property that holds for $SU(2)$ and fails for a group of signs. Seriousness: high if the trace formula is cited as a Wilson theorem. The file is a $\pm 1$ layer with an arbitrary spatial weight.

## The bridge to `Hyp`

`box_short_recurrence` assumes, on boxes with all four sides positive: every directional side cost is nonnegative, and a cost at most $1/9$ doubles to at most $(29/50)$ times its square. `YMR112W.Hyp` (`SeedAllWidths.lean:69–76`) asks for three permutation identities, nonnegativity of the first-side cost, monotonicity of that cost under doubling the first side, and the same $1/9\to 29/50$ bound, and it quantifies over every natural number, including zero. The comment on lines 25–27 says that extending a positive-side function by zero meets the zero-side cases. That sentence is a comment, not a theorem.

Monotonicity does not appear among the hypotheses of `box_short_recurrence`. It does not follow from nonnegativity, the $1/9$ estimate, and permutation symmetry. The bridge takes it as an extra assumption, which is the extra assumption named in the queue.

**Counter-model.** Let $t\ge 2$ be an integer and let $c>1/9$. On positive-side boxes, set $F(x)=c$ when every coordinate is at most $t$, and $F(x)=0$ otherwise.

Permutation symmetry holds because the predicate does not depend on the order of the coordinates.

If some coordinate exceeds $t$, doubling any one coordinate leaves an excess in place, so both values are $0$ and every directional cost is $0$. If every coordinate is at most $t$, the box with one coordinate doubled either still has all coordinates at most $t$, and that directional cost is $c$, or it does not, and that cost is $2c$. Every cost is $0$, $c$, or $2c$, so every cost is nonnegative.

A cost equal to $c$ or to $2c$ is greater than $1/9$, so the sharp estimate is hypothesized only for the cost $0$. The double of a zero-cost box still has a coordinate greater than $t$, and its cost is $0$. The estimate holds.

Monotonicity fails. Let $u_0=\lfloor t/2\rfloor$ and let $u=(u_0,1,1,1)$. For an integer $t\ge 2$, one has $1\le u_0$, $2u_0\le t$, and $4u_0>t$. The last comparison is $4>2$ when $t=2$, and for $t\ge 3$ it follows from $\lfloor t/2\rfloor\ge (t-1)/2$, hence $4\lfloor t/2\rfloor\ge 2t-2\ge t+1$. The box $u$ and its double in direction $0$ both have all sides at most $t$, so the cost at $u$ is $c$. The second double has first side $4u_0>t$, so the cost at the first double is $2c>c$.

These are all the failures. A cost $0$ doubles to a cost $0$, so it cannot increase. The only remaining increase among $\{0,c,2c\}$ is from $c$ to $2c$, which is the shape just described: every side at most $t$, the doubled side $x_i$ satisfying $2x_i\le t<4x_i$, and the other sides in $\{1,\ldots,t\}$.

This is a paper case split. It is **conjectured** until a reviewer accepts it. It is not a statement about a Wilson free energy. `box_short_recurrence` quantifies over an arbitrary real function of four sides, and this $F$ is in that class. The products $4\cdot 2^3=32$, $4\cdot 3^3=108$, and $4\cdot 4^3=256$ count the directed failures for $t=2,3,4$, one admissible value of the doubled side times $t^3$ transverse boxes times four directions. The evidence program prints those three counts on the grid of sides $1$ through $32$, which contains every box with sides at most $t$. A box with a side larger than $t$ has cost $0$ in every direction. The same program checks $2\lfloor t/2\rfloor\le t<4\lfloor t/2\rfloor$ for each integer $t$ from $2$ through $100$, and it checks that the constant functions $0$ and $5$ have no monotonicity failure on sides $1$ through $8$.

**Paper statement.** Let $F$ be a real function of four natural-number sides. Assume:

- (N) and (E). On every box with all sides positive, and in every direction, the side cost is nonnegative, and a side cost at most $1/9$ doubles, in its own direction, to at most $(29/50)$ times its square.
- (M). On every such box, and in every direction, doubling the side does not increase that directional cost.
- (S). On every box with all sides positive, $F$ is unchanged by permuting the four coordinates.

Define $G$ by $G=F$ on boxes with all sides positive, and $G=0$ if any side is zero. Then $G$, read as a function of four separate natural numbers in the coordinate order $(0,1,2,3)$, satisfies `YMR112W.Hyp`. On every box with all sides positive, the first-side cost of $G$ equals the side cost of $F$ in direction $0$.

**Paper argument.** A transposition of two coordinates preserves the property of having a zero coordinate, so both sides of each identity `symm12`, `symm13`, and `symm14` are zero when any coordinate is zero. When all four are positive, (S) gives the identity. If any coordinate is zero, doubling the first coordinate cannot remove that zero, and doubling zero stays zero, so both terms in the first-side cost are zero. If all four are positive, the first-side cost of $G$ is the side cost of $F$ in direction $0$, and (N) gives nonnegativity. The same split gives monotonicity from (M), and the sharp bound from (E). The doubled box of a positive-side box still has positive sides. This is a paper argument. It is **conjectured** until it is formalized or a reviewer accepts it.

**What the argument does not give.** If $F$ itself is negative on a box with a zero side, the first-side cost at a zero first side equals that value of $F$, because doubling zero does not change the box. Positive-side hypotheses do not constrain that face. `Hyp` can fail for $F$ while (N), (E), (M), and (S) hold. The theorems `frozen_recurrence` and `seed_all_widths` evaluate positive lengths once $t\ge 1$. For those conclusions it is enough to apply them to $G$ and transfer the values back to $F$ on positive boxes. The seed inequality is an input of `frozen_recurrence` (line 261), not a field of `Hyp`.

A formalization would need the definition of $G$, the six fields of `Hyp`, and the equality of costs on positive boxes. It would still have to receive (M) and (S) from somewhere. `native_costs` supplies (N) and (E) for `logBox`, in the form recorded above. It does not supply (M) or (S). The comment at `SeedAllWidths.lean:22–23` already says that the trace representation and the permutation symmetry of the Wilson partition function are paper lemmas and are not formalized in that file. This reading agrees with that comment.

## Modules outside the short-side chain

None of the declarations in this section discharges the Wilson seed. The threshold $1/45$ is not the threshold $1/80$. A module line in an opened audit is a module record. The five modules absent from every opened report stay unlabeled.

### Reports for these files

| Module | Opened report | Count check against the present file |
|---|---|---|
| `Casimir` | `YM-R29/lean-audit.txt` line 4, and the YM-R11 final file line 4 | four theorems, lines 33, 45, 62, 69. The integrated report does not give a separate count |
| `Mesh` | `YM-R29` line 13, and the YM-R11 final file line 13 | two theorems, lines 23 and 52. No separate count in the report |
| `ReplicaSwap` | `YM-R29` line 14; `YM-R13/lean-audit.txt` line 3 says eight theorems | eight `theorem` lines. The count matches. No hash |
| `PhaseFilter` | `YM-R29` line 15; `YM-R14/lean-audit.txt` line 3 says four | four theorems. The count matches. No hash |
| `VacuumLimit` | `YM-R29` line 16; `YM-R08/lean-audit.txt` line 3 says one | one theorem. The count matches. No hash |
| `TransverseSign` | `YM-R29` line 17; `YM-R17/lean-audit.txt` says one; `countable-lean-audit.txt` says four | four theorems now. Only the second count matches. No hash |
| `DiskMoments` | `YM-R29` line 18; `YM-R18/lean-audit.txt` line 3 says one | one theorem. The count matches. No hash |
| `WeightApproximation` | `YM-R29` line 20; `YM-R22/lean-audit.txt` line 2 says six | six theorems. The count matches. No hash |
| `SlabComparison` | `YM-R29` line 21; `YM-R24/lean-audit.txt` line 2 says nine | nine theorems. The count matches. No hash |
| `BoundaryCovariance` | `YM-R29` line 22; `YM-R28/lean-audit.txt` line 23 names the module | six theorems, lines 8, 35, 46, 66, 80, 92. No separate count was printed |
| `ColorObserver` | `YM-R29` line 23 | two theorems, lines 9 and 19. No separate count |
| `Influence`, `InfluenceFloor`, `QuadratureGap`, `SmoothStar`, `BulkDiameter` | none. They are named in `formal/check.sh` line 14 | not labeled kernel-checked |

`formal/MAP.md` lines 45, 47, and 49 name `phase_response_zero`, `phase_filter_zero`, `phase_moment_interval_zero`, `thermal_excited_block_le`, `centered_vacuum_moment_limit`, `strict_opposite_covariance`, `strict_countable_opposite_covariance`, and `bounded_product_difference`. Those names are the declarations read below. Line 45 says that the application needs a separate physical gap. That matches the declarations: none of the four produces a spectral gap from a Wilson measure.

### Declarations, after one unfolding

`trace_sandwich` (`Casimir.lean:33–34`). On $N\times N$ matrices over a commutative ring, the trace of $Z\mapsto AZB$ equals $(\operatorname{tr} A)(\operatorname{tr} B)$.

`trace_adjoint_comp` (lines 45–47). The trace of $\operatorname{ad} X\circ\operatorname{ad} Y$ equals $2N\operatorname{tr}(XY)-2(\operatorname{tr} X)(\operatorname{tr} Y)$.

`casimir_of_killing` (lines 62–63). If $0<N$, $t\neq 0$, and $2Nt=-C\big(-(1/N)t\big)$, then $C=2N^2$.

`slope_values` (lines 69–71). Substituting $2\cdot 2^2$ and $2\cdot 3^2$ for $C$ in $11C/(24\pi^2)$ gives $11/(3\pi^2)$ and $33/(4\pi^2)$.

`mesh_bound` (`Mesh.lean:23–27`). If $u\le v$, $0\le M$, $f$ is convex on $[u,v]$, and $x\mapsto (M/2)x^2-g(x)$ is convex there, then on that interval $f-g$ is at most the maximum of its endpoint values plus $M(v-u)^2/8$.

`mesh_bound_of_le` (lines 52–56). If both endpoints are at most $c$, the same hypotheses give $f-g\le c+M(v-u)^2/8$ on the interval.

`centered_vacuum_moment_limit` (`VacuumLimit.lean:9–15`). Along a proper filter, if the moments $C_i(k)$ tend to $m(k)$, the one-point values $b_i$ tend to $B$, the rates $r_i$ tend to $q$, and eventually $0\le C_i(k)-\|b_i\|^2\le r_i^k\big(C_i(0)-\|b_i\|^2\big)$, then the same inequality holds for $m$, $B$, and $q$. The finite gap is a hypothesis. The theorem does not create one.

`split_conditional_observer` (`ColorObserver.lean:9–12`). For a finite measure and integrable components, each conditioned on a sub-sigma-algebra, the integral of the sum of the conditional expectations equals the integral of the sum. No gauge field appears.

`distinct_bridge_force` (lines 19–25). For two finite weight systems of total mass one, a double sum of centered products expands into a product of mean differences plus the two within-group variances. The identity is algebraic.

`bounded_product_difference` (`DiskMoments.lean:7–9`). On a finite set, if $|f|\le 1$ and $|g|\le 1$, the absolute difference of the products is at most the sum of $|f-g|$.

`quintic_monotone` (`SmoothStar.lean:8`). The function $(15x-10x^3+3x^5)/8$ is monotone on $\mathbb R$. The proof is a sum-of-squares identity (line 13). There is no Haar hypothesis.

`quintic_observer_range` (lines 18–19). For $-1\le x\le 1$, $(1+\mathrm{detector}(x))/2$ lies in $[0,1]$.

`smooth_star_row` (lines 27–29). If $0<\beta$, $\beta^2<2$, $0<Z$, $\beta\cdot(175/512)\le A$, and $Z\le 1+\beta^2/\big(4(2-\beta^2)\big)$, then the quotient of those two scalar bounds is at most $A/Z$. The comment on lines 25–26 says that a Haar integral supplies the scalars. The theorem takes the scalars as hypotheses.

`smooth_star_thresholds` (lines 36–39). At the numbers $\beta=1/6$ and $\beta=1/4$, with the corresponding inequalities for $(A,Z)$ and $(B,W)$, the conclusion is $1<18(A/Z)$ and $1<12(B/W)$. It does not conclude that a row test fails, and it does not compute the Haar integral.

`frustrated_square` (`BulkDiameter.lean:8–10`). For four vectors of norm one in any real inner-product space, $\langle a,b\rangle+\langle c,b\rangle+\langle c,d\rangle-\langle a,d\rangle\le 2\sqrt{2}$. The comment on line 7 says that the application uses real quaternions. The dimension is not restricted.

`cap_frustration_margin` (lines 25–27). For $0\le v$, $(5/32)v$ is at most the displayed combination $3v\big(1-2(1/8)^2\big)-\big(3v-(v/4)(4-2\sqrt{2})\big)$. The proof uses $\sqrt{2}\le 3/2$.

`diameter_iteration_bound` (lines 32–33). If $0\le x\le 1$, then $1-x^m\le m(1-x)$.

`one_step_diameter_bound` (lines 41–42). If $r\ge 1$, then $1-\big((r-1)/(r+1)\big)^m\le 2m/(r+1)$.

`weighted_influence_floor` (`InfluenceFloor.lean:9–16`). Let $s$ be a nonempty finite set, closed under a neighbor relation, with a minimum degree, and let $C$ be nonnegative and at least $\eta\ge 0$ on neighbor entries. If every weight is strictly positive, some $i\in s$ satisfies $(\mathrm{degree})\,\eta\,w_i\le\sum_j C_{ij}w_j$.

`monotone_pair_covariance` (lines 33–36). Nonnegative weights of total mass one, and $(x_i-x_j)(f_i-f_j)\ge 0$ for every pair, give $(\sum p_i x_i)(\sum p_j f_j)\le\sum p_i x_i f_i$.

`phase_response_zero` (`PhaseFilter.lean:8–11`). A continuous nonnegative integrable function of integral zero vanishes everywhere, on a topological measure space in which every nonempty open set has positive measure.

`phase_filter_zero` (lines 19–26). If, for each member of a common dense family of test vectors, the squared norm of a phase-dependent bounded operator is continuous, integrable, and of integral zero, then the operator is zero at every phase. The Hilbert space may depend on the phase.

`phase_moment_interval_zero` (lines 41–42). If $0\le b$, $0\le q<r$, and $b r^m\le C q^m$ for every natural $m$, then $b=0$. The comment on line 40 says that the application takes $b=(1-s)$ times the spectral mass of an interval. That identification is not a hypothesis.

`thermal_excited_block_le` (lines 57–61). For a finite index set, nonnegative weights, a nonnegative matrix with every row sum and every column sum at most $K$, and $\theta\in[0,1]$, the weighted double sum with exponents $1-\theta$ and $\theta$ is at most $K$ times the sum of the weights.

`strict_opposite_covariance` (`TransverseSign.lean:8–12`). Strictly positive weights of total mass one, opposite ordering of $f$ and $g$, and one strict pair, give a strict negative covariance.

`finite_covariance_witness` (lines 46–51). One pair in a finite set bounds twice a covariance deficit of the unnormalized weights on that set, when every pair contribution has the stated sign.

`countable_covariance_margin` (lines 74–81). If $p$, $pf$, $pg$, and $pfg$ are summable, the weights sum to one, and a fixed $t>0$ is a lower bound, for every truncation of length at least $2$, of $\big(\sum_{i<n}p_i f_i\big)\big(\sum_{i<n}p_i g_i\big)-\big(\sum_{i<n}p_i\big)\big(\sum_{i<n}p_i f_i g_i\big)$, then $\sum_i p_i f_i g_i < \big(\sum_i p_i f_i\big)\big(\sum_i p_i g_i\big)$.

`strict_countable_opposite_covariance` (lines 94–99). The same four summability hypotheses and total mass one, the sign condition on every pair, and one strict inequality at the indices $0$ and $1$, give the same strict covariance. The comment on lines 92–93 calls those indices Wilson character labels. The hypotheses do not.

`swapDiscrepancy` (`ReplicaSwap.lean:6`) is $(x-y)^2/(x^2+y^2)$. For positive $x$ and $y$, `swapDiscrepancy_mem_unit` (lines 8–9) places it in the closed interval $[0,1]$. It is zero when $x=y$.

`swapDiscrepancy_sum` (lines 18–21). A finite involution converts $\sum a(i)^2-\sum a(i)a(\sigma i)$ into the sum of $a(i)^2$ times the discrepancy, for $a(i)>0$.

`replica_affinity_le_marginals` (lines 39–42). For nonnegative arrays, summing out a finite fiber does not decrease the sum of products of square roots.

`replica_affinity_entropy` (lines 47–50). For positive weights of total mass one, and a positive comparison, $-2\log\sum p_i\sqrt{q_i/p_i}$ is at most $\sum p_i\log(p_i/q_i)$.

`replica_gram_expansion` (lines 67–70). The squared norm of a finite matrix applied to a vector expands into the Gram entries.

`replica_product_overlap` (lines 80–84). Two normalized vectors give $\big(\sum_i u_i\sum_j a_{ij}v_j\big)^4\le\sum_{p,q}\big(\sum_i a_{i p}a_{i q}\big)^2$.

`replica_purity_le_twice_information` (lines 104–111). For a positive array of squared mass one, and positive vectors of squared mass one, on nonempty finite index sets, the negative logarithm of that Gram sum is at most twice the relative entropy of the squared array against the product of the squared vectors. This is not `purity` of `Purity.lean:33`.

`replica_conditional_entropy_oscillation` (lines 142–147). A probability space, an almost-everywhere measurable function with values in $[a,b]$, and $\int e^{f}=1$, give $-\int f\le (b-a)^2/8$. The comment on line 141 says that $f$ is a log density ratio. That is not a hypothesis.

`covariance_budget` (`Influence.lean:9–11`). A nonnegative budget that pays each absolute step, and $c(k)\to 0$, give $|c(0)|\le v(0)$.

`influence_step` (lines 26–30). A nonnegative supersolution and a column update with factor $m\ge 1$ give one budget step. Translation invariance is not assumed.

`influence_distance_super` (lines 46–51). A graph-distance exponential is a supersolution when $0<\alpha<1$, row sums are at most $\alpha$, entries are nonnegative, a nonzero entry reaches at most one layer, and the defect is at most $M$ and is supported at distance zero.

`influence_purity_seed` (line 81). If $1-P\le 1/46$, then $-\log P\le 1/45$. No Wilson purity is named.

`influence_covariance` (lines 92–98). The budget, the step, and the limit assemble into $|c(0)|\le\big(\sum_i \mathrm{osc}_0(i)\,p(i)\big)/4$.

`influence_cubic_tail` (lines 111–112). For $0<\alpha<1$, $A b^3\alpha^{b-2}\to 0$ as $b\to\infty$.

`influence_strip_covariance` (lines 124–135). Assume $1\le m$, $0<\beta$, $18\beta<1$, a nonnegative matrix with row sums at most $18\beta$, one-layer reach, a defect at most $24\beta$ supported at distance zero, an initial oscillation summing to at most $12\beta E$ and supported at distance at least $b-2$, the update and loss inequalities of `influence_covariance`, and $c(k)\to 0$. Then $|c(0)|\le 72 E\beta^2(18\beta)^{b-2}/(1-18\beta)$. The proof’s prefactor is $(12\beta E/4)\cdot(24\beta)=72 E\beta^2$, which was checked by multiplication. Every geometric hypothesis remains an input. The symbol $\beta$ is not identified with a Wilson coupling.

`integral_weight_sandwich` (`WeightApproximation.lean:9–15`). A factor $c\ge 0$ on each of finitely many nonnegative weights passes to the factor $c$ raised to the number of weights, on the integrals of the products, and the upper sandwich is preserved. Integrability of both products is assumed.

`rectangular_log_sandwich` (lines 29–33). If $0<c$, $0<z_s$, $0<z_d$, $c^p z_s\le v_s\le z_s$, and $c^{2p}z_d\le v_d\le z_d$, then the absolute difference of $2\log z_s-\log z_d$ and $2\log v_s-\log v_d$ is at most $-(2p)\log c$.

`exponential_polynomial_tail` (lines 47–49). For $0\le x$, the exponential minus its Taylor sum of length $k$ is at most $e^{2x}/2^k$.

`excited_trace_majorization` (lines 74–77). If $0<L\le\mathrm{top}$, both series are summable, $0\le a_j\le b_j$, then $\sum a_j/\mathrm{top}\le\big(\sum b_j\big)/L$. The ground state is not removed by the statement. The caller must pass the series it intends.

`relative_taylor_interval` (lines 87–89). For $0\le x\le b$, $\big(1-e^b/2^k\big)e^x$ is at most the Taylor sum of length $k$.

`certified_cost_of_polynomial` (lines 99–105). If $n>0$, $0\le\delta\le 1/2$, $69120 n^4\delta\le 1$, $z_s>0$, $z_d>0$, $(1-\delta)^{48 n^4}z_s\le v_s\le z_s$, $(1-\delta)^{2\cdot 48 n^4}z_d\le v_d\le z_d$, and $2\log v_s-\log v_d\le 7/360$, then $2\log z_s-\log z_d\le 1/45$. The constant reading is item 14 above. The polynomial bounds are hypotheses.

`quadrature_ratio_thermal` (`QuadratureGap.lean:10–13`). Given a `Spectrum` and $0<n$, if $1/\mathrm{purity}(\lambda,2^k n)-1\le 3\big((44/45)^{2^k}/44\big)$, then every stored ratio $(\lambda_{j+1}/\lambda_0)^n$ is at most $44/45$, and the excited sum at time $2\cdot 2^k n$ is at most the square of that margin. The allowance uses the factor $3$ and the denominator $44$. It is not the factor $1/22$ of the next theorem. The margin is an input. Item 8 applies.

`half_period_quad_margin` (lines 30–33). If a cost tends to $c$ and $c\le 2\big((44/45)^{2^k}/44\big)$, then eventually the cost is at most $3$ times that allowance.

`finite_column_centered` (lines 39–44). In a finite diagonal basis with leading weight $1$ and excited powers at most $q$, a complex combination’s centered second moment is at most $q^2$ times the centered sum of squared coefficients.

`periodic_centered_from_controls` (lines 56–63). Scalar moments pass to a filter limit. The finite vacuum may vary. Three error bounds and the inequality $v_s-\|b\|^2\le q^2(v_0-\|b\|^2)$, all eventually, are hypotheses. The conclusion is $H_s-\|B\|^2\le q^2(H_0-\|B\|^2)$. The gap factor $q$ is not produced by the theorem.

`nested_quadrature_limit` (lines 87–90) and `nested_thermal_zero` (lines 100–102) are filter-composition limits. They take no seed.

`seed_half_impurity` (lines 114–120). Given a `Spectrum` in every positive-side box and every direction, the trace identity $F(\mathrm{update}\,x\,i\,t)=\log(\mathrm{partition}(\lambda_{x,i})\,t)$ for $t>0$, $n\ge 1$, and $\mathrm{shortCost}\,F\,n\,i\le 1/45$ in every direction, the conclusion is $e^{\mathrm{shortCost}\,F\,(2^k n)\,i}-1\le 2\big((44/45)^{2^k}/44\big)$. The proof calls `wide_box_short_recurrence`, `doubling_cost_nonneg`, `doubling_cost_sharp`, `doubling_cost_three_sixteenths`, and `exp_sub_one_le_ninth`. The seed remains a hypothesis. The factor $2$ is the one printed in the conclusion. It is not the factor $40$ of the $1/80$ recurrence.

`finite_complex_cauchy` (`SlabComparison.lean:9–11`). On a finite set, the squared norm of $\sum a_i z_i$ is at most $\big(\sum a_i^2\big)\big(\sum \|z_i\|^2\big)$.

`thermal_variance_algebra` (lines 21–24). If $((1+u)f)=v+t$ and $\|t\|^2\le u\big(j-\|v\|^2\big)$, then $(1+u)\|f-v\|^2\le u\big(j-(1+u)\|f\|^2\big)$.

`diagonal_le_double_sum` (lines 33–34). A nonnegative finite matrix has diagonal sum at most the sum of all entries.

`countable_slab_variance` (lines 40–45). Under summability of $a_i^2$, $\|z_i\|^2$, and $a_i z_i$, the finite identity of `thermal_variance_algebra` passes to the series, when $\|v\|^2+\sum\|z_i\|^2\le j$. The comment on lines 38–39 says that $j$ includes the vacuum and the excited diagonal squares. The inequality $\le j$ is the hypothesis the caller must supply.

`slab_error_vanishes` (`SlabComparison.lean:54–56`). A vanishing control $u$ and a reflected second moment eventually bounded by $u\cdot C$ send the error to zero.

`finite_thermal_slab` (lines 69–75). Nonnegative finite weights with leading value $1$, an arbitrary complex matrix, and an integer second gap $r\le 2h$, give $Z\|F-D_{00}\|^2\le u\big(J-Z\|F\|^2\big)$, with $Z$, $F$, $J$, and $u$ the combinations defined in the statement. No seed.

`full_period_excited_bound` (lines 120–127). The same spectrum, trace identity, $n\ge 1$, and seed $\le 1/45$ as in `seed_half_impurity` give an excited sum, on the short box at scale $m=2^k n$ and at time $2m$, at most $\big((44/45)^{2^k}/22\big)^2$. The denominator is $22$, not $44$, and the bound is already squared. The seed stays a hypothesis.

`ordered_rows_tendsto` (lines 187–191) and `ordered_vacuum_from_periodic` (lines 201–208) are filter limits. The second takes periodic moments and an error bound. A separate vacuum limit at each fixed volume is not among its inputs, as the comment on lines 199–200 says. Neither discharges a seed.

`boundary_log_secant` (`BoundaryCovariance.lean:8–9`). If $0<y\le x$, then $2(x-y)\le(x+y)(\log x-\log y)$.

`boundary_swap_log` (lines 35–36). For positive $x,y$, $2(x-y)^2\le(x^2-y^2)(\log x-\log y)$.

`endpoint_defect_le_mean_log` (lines 46–49). For a finite involution and positive amplitudes, twice the overlap deficit is at most the weighted mean of $\log a(i)-\log a(e(i))$, with weights $a(i)^2$. The mass $\sum a(i)^2$ is not set to one.

`independent_pair_covariance` (lines 66–69). For weights of total mass one, the double-sum expansion equals twice the covariance.

`tilted_boundary_covariance` (lines 80–83). The derivative at $0$ of a finite exponential tilt of the mean of $X$ is the connected covariance. The weights are the weights at the evaluation point.

`wide_seed_from_boundary_force` (lines 92–94). If $4(1-\mathrm{purity})\le\mathrm{mean}\le 4\big(1-e^{-1/45}\big)$, then $-\log(\mathrm{purity})\le 1/45$. The mean bound is a hypothesis. The declaration does not compute a Wilson expectation.

## Evidence-file declarations

### The two-direction area law

`TwoDir` (`TwoDirection.lean:39`, and the same structure in `TwoDirectionAt.lean:42`) asks, for positive integers $x,y$, that $F(x,y)=F(y,x)$, that both directional costs are nonnegative, and that a cost at most $1/9$ doubles to at most $(29/50)$ times its square. $\kappa(n)=p_1(n,2n)$.

`recurrence` (line 93) assumes `TwoDir`, $n>0$, and $\kappa(n)\le 1/19$, and concludes $\kappa(2n)\le(12/5)\kappa(n)^2$. `iterate` (line 123) concludes $\kappa(2^k n)\le(5/12)\big((12/5)\kappa(n)\big)^{2^k}$.

`area_law` (`TwoDirection.lean:225–230`) assumes both functions satisfy `TwoDir`, both costs at scale $n$ are at most $1/19$, both satisfy $(12/5)\kappa\le q\le 12/95$, and $v\le F_0-F_1$ on every positive box. For $k\le m$ the conclusion is $4^{m-k}\big(v-(17/60)q^{2^k}\big)\le F_0-F_1$ at the box $(2^m n,\,2^{m+1}n)$. Item 16 records that the two hypotheses on $F_1$ are cleared.

`area_law_at` (`TwoDirectionAt.lean:269–274`) keeps `TwoDir` for both functions and the smallness hypotheses for $F_0$ only, and takes the floor $v$ at the single box $(2^k n,\,2^{k+1}n)$. The conclusion is the same display.

`area_law_seed` (lines 303–306) assumes $\kappa\le 1/38$, $\kappa(F_0,n)\le 2\kappa$, and a floor at $(n,2n)$. The conclusion is $4^m\big(v-(34/25)\kappa\big)\le F_0-F_1$ at $(2^m n,\,2^{m+1}n)$. The proof sets the intermediate $q=(24/5)\kappa$ and calls `area_law_at` at $k=0$. Exact arithmetic: $2\cdot(1/38)=1/19$, $(24/5)\cdot(1/38)=12/95$, and $(17/60)\cdot(24/5)=34/25$, since $17\cdot 24=408$ and $60\cdot 5=300$. These products were checked by integer multiplication in this session. The threshold $1/19$ is not $1/80$ and not $1/45$.

The SHA-256 of the present `TwoDirection.lean` equals the hash on line 5 of `TwoDirection.check.txt`. The SHA-256 of the present `TwoDirectionAt.lean` equals the hash on line 5 of `TwoDirectionAt.check.txt`. Both transcripts list the three axioms for the named theorems (the second file, lines 66–70). A control with $33/25$ in place of $34/25$ is reported there as rejected, and that rejected copy carries `sorryAx`. The accepted copy does not. The same transcript says that a lattice model satisfying `TwoDir` is not established, and it marks source correspondence unproved. No Wilson area law is claimed here.

### The conditional continuum band

`BandEmpty` (`ExistenceBand.lean:57–61`) says that the energy–momentum projection of a hierarchy, and of every vacuum sector of one phase reconstruction, vanishes on $0<E\le b$.

`realizes_with_band` (lines 66–78) assumes a simple gauge group and a funded run. It concludes a construction that realizes a Maxwell reference, with the same lattice family, and a rectangle clause: if `RectanglesAtScale` holds at length $n$, then every $b$ with $44/45<\exp(-n b)$ makes `BandEmpty`. The funded-run hypotheses are not the short-side seed. Their definitions are imported.

`jointExistence_gap_from_seed` (`ExistencePeriods.lean:56–67`) and `jointExistence_gap_from_eventual_seed` (lines 91–102) put the short-side cost $\le 1/45$, at physical length $L*(denominator)$, inside the hypothesis of the band. `jointExistence_mass_gap_from_seed` (`GapForm.lean:155–166`) is that eventual form, with `GapAbove.of_band` (lines 141–142) turning `BandEmpty` into the orthogonal spectral statement of lines 134–139. `gap_of_band` (lines 97–99) is the corresponding statement for one Wightman theory that already satisfies `W0` and already has an empty band. The empty band is a hypothesis of `gap_of_band`.

`public_phase_band_from_wilson_seed` (`PublicBand.lean:35–42`) takes `DyadicPeriods`, `SeedAtScale`, and $44/45<\exp(-L b)$, and concludes that a public energy–momentum projection of the band is zero. `SeedAtScale` (`WilsonSeedBand.lean:11–15`) is the statement that, frequently in an extraction order, $\beta\ge 0$ and every directional short cost at length $L$ times the denominator is at most $1/45$. `rectangles_from_seed` (lines 27–29) turns that hypothesis and `DyadicPeriods` into `RectanglesAtScale`. `boundary_band_from_wilson_seed` (lines 60–68) calls it and concludes `X.momentum.region (energyBand b) = 0` under the listed chamber hypotheses. None of these declarations removes the seed.

`ledger/evidence/YM-O10/lean-audit.txt` line 199 names `jointExistence_mass_gap_from_seed`, and lines 10–11 name the two public band theorems, each with the three axioms. `ledger/evidence/YM-R56/lean-audit.txt` lines 179–181 name `allowance_vanishes`, `rectangles_from_seed`, and `boundary_band_from_wilson_seed`, with the same three axioms. Neither audit hashes the source. This session did not rebuild. The November existence claim is the outer `Realizes` conjunct of these declarations, as the program already records it. This note does not re-derive it, and it does not mark the seed or the mass gap discharged.

### Trace inequalities for a value of `Gauge`

`rectangular_collision` (`GraphCollision.lean:41–44`) assumes $\beta\ge 0$ and $t>0$. For $Z$ the real part of `graphPart`, it concludes $Z(2t)\le Z(t)^2$ and $2\big(Z(2t)^2-Z(4t)\big)\le\big(Z(t)^2-Z(2t)\big)^2$. `graph_positive` (`GraphTrace.lean:85–86`) and `graph_trace_limit` (lines 88–89) supply the positive-semidefinite approximants and the trace limit used in that proof. `torus_positive` (`GraphTorus.lean:39–44`) applies `graph_step_positive` to `halfWeight` and assumes $\beta\ge 0$. The continuity argument is `half_cont` (line 30). The invariance argument is `torus_invariant` (lines 23–24), which uses `G.price_conj`. `original_cube` (`AxisOriginal.lean:39–40`) equates `boxPart` on the cube of side $n$ with `Wilson.partition`. `cut_volume` (`AxisCut.lean:78–79`) says that cutting preserves the product link measure.

`Gauge` is a parameter in all of these statements. Its definition is not among the local declarations of the files read in this section. `YM-R56/lean-audit.txt` lines 147–151 and 163–165 name `graph_positive`, `graph_trace_limit`, `rectangular_collision`, `uniform_graph`, and `original_cube`, with the three axioms, and without a source hash.

### Layer trace, and the export file

`transfer_posSemidef` (`Layer.lean:225–226`) says that the layer transfer matrix is positive semidefinite when $\beta\ge 0$. `layerSpec` (lines 241–242) is `specSeq` of that matrix, so the index order is the sorted order built by `specSeq`. `layerZ_eq_partition` (lines 249–250) equates the layer partition function with `partition` of that sequence, for $t\ge 1$. This is the elementary layer model. It is not an $SU(2)$ Wilson theorem. The module record is `YM-R29/lean-audit.txt` line 10.

`formal/Audit/Export.lean` defines a JSON exporter for elaborated types (lines 6–11 and 76). It contains no mathematical theorem. It is not in the module list of `formal/check.sh` line 14.

### Axis energy

`separate_axis` (`ledger/evidence/YM-R55/AxisEnergy.lean:10`) says that a sum of a real function over `Axis` equals the value at one axis plus the sum over `Flat a`. No gauge field enters.

`loop_price_swap` (lines 14–16) says that `G.price` of a plaquette with the two directions exchanged equals `G.price` of the original plaquette. The rewrite uses the field `G.price_inv`.

`atCost` (lines 21–24) is the price of the cut mixed plaquette $X_t(v,i)\,u(\mathrm{next}\,v\,i)\,(X_{\mathrm{finRotate}\,t}(v,i))^{-1}\,(u(v))^{-1}$, where $X$ and $u$ are the two components of `cutting`.

`mixed_price` (lines 26–28) equates that price with `G.price` of the geometric loop in the directions `i.val` and `a` at the vertex `(t, v)`. `transverse_price` (lines 30–32) equates a plaquette in two directions of `Flat a` with the plaquette of the cut spatial field at the same time. Both proofs rewrite by `next_space` and `next_time`. Those two statements are recorded in the cut subsection below.

`local_energy` (lines 34–37) says that the sum of plaquette prices at one vertex, over pairs $i<j$, equals the sum of the cut spatial plaquette prices plus the sum of `atCost` over `Flat a`. The two orderings of a pair that meets the axis `a` are identified by `loop_price_swap`.

`full_energy` (lines 55–57) says that `spaceEnergy U` equals the sum over the clock of the cut-slice energy plus `priceAcross` of the slice at $t$, the slice at `finRotate t`, and the temporal field. `priceAcross` is not unfolded in this file.

`boxPart` (lines 65–66) is the integral of $\exp(-\beta\cdot\mathrm{spaceEnergy})$ against `fullLaw`, read as a complex number. `box_axis` (lines 68–69) concludes `boxPart d G β = graphPart (lengths d a) β (d a).val`. There is no hypothesis $\beta\ge 0$ and no cost bound. `G : Gauge` is a parameter. The proof uses `cut_volume` and `full_energy`.

`ledger/evidence/YM-R56/lean-audit.txt` lines 156–162 name `separate_axis`, `loop_price_swap`, `mixed_price`, `transverse_price`, `local_energy`, `full_energy`, and `box_axis`, each depending on `propext`, `Classical.choice`, and `Quot.sound`. The same seven lines appear in `ledger/evidence/YM-R55/lean-audit.txt` lines 48–54. Neither file hashes the source. This session did not rebuild.

### Gauge heat

`paint` (`ledger/evidence/YM-R54/GraphHeat.lean:11–12`) sends an edge field $X$ and a vertex field $u$ to $u(\mathrm{src}\,e)\,X(e)\,(u(\mathrm{dst}\,e))^{-1}$.

`bareStep` (lines 14–15) is $W(X)\exp\big(-\beta\sum_e G.\mathrm{price}(X(e)Y(e)^{-1})\big)W(Y)$, read as a complex number. `gaugeHeat` (lines 17–18) integrates `bareStep` after painting the second field, against the product of `G.probHaar` over the vertices.

`paint_comp` (lines 21–22) says that painting by $v$ and then by $u$ equals painting by the pointwise product $u\cdot v$.

`simultaneous_step` (lines 27–29) assumes that $W$ is unchanged by `paint`. It concludes that `bareStep` is unchanged when both edge fields are painted by the same $u$. The link identity uses `G.price_conj`.

`bare_positive` (lines 46–47) assumes $\beta\ge 0$ and concludes that `bareStep β W` is an `NNKernel`. The proof writes $\sum_e G.\mathrm{price}(X(e)Y(e)^{-1})=|E|-T(X,Y)/G.\mathrm{repDim}$, where $T$ is the sum of the real parts of the traces of $G.\mathrm{mat}(X(e))\,\mathrm{star}(G.\mathrm{mat}(Y(e)))$, and closes that identity by `simp` on `Gauge.price`. The definition of `Gauge.price` is not in this file. The private lemma `overlap` (lines 36–44) is the Gram decomposition of one matrix trace. It is not a public theorem.

`graph_step_positive` (lines 67–69) assumes $\beta\ge 0$, continuity of $W$, and invariance of $W$ under `paint`. It concludes that `gaugeHeat` is an `NNKernel`. The proof calls `bare_positive`. The comment on line 66 says that the integral uses one temporal gauge at each vertex. `pinned_graph` (`GraphTorus.lean:48–49`) was not unfolded.

`ledger/evidence/YM-R56/lean-audit.txt` lines 136–139 name `paint_comp`, `simultaneous_step`, `bare_positive`, and `graph_step_positive`, with the three axioms. `ledger/evidence/YM-R54/lean-audit.txt` lines 21–24 name the same four. Neither hashes the source. `overlap` is not named. These statements conclude that a kernel is an `NNKernel`. They do not bound a doubling cost, and they quantify over every `Gauge` that supplies the fields they use.

### The exponent recurrence in `BoxRules`

`ledger/evidence/YM-R56/BoxRules.lean` is a calculus of an arbitrary real function of four natural numbers. It does not mention `Gauge`.

`cost` (line 13) is $2G(e)-G(\mathrm{dbl}_i e)$, where `dbl` (line 11) adds one to one exponent. `cost_swap` (lines 18–19) is the identity $\mathrm{cost}_i(\mathrm{dbl}_j e)=2\,\mathrm{cost}_i(e)-2\,\mathrm{cost}_j(e)+\mathrm{cost}_j(\mathrm{dbl}_i e)$, for every such $G$, from commutativity of `dbl` (`dbl_comm`, lines 15–16). No sign hypothesis enters. `sideCost` (lines 51–52) is the same difference after `sideDouble` (line 49) doubles a geometric side. `atScale` (line 54) reads an exponent vector $e$ as the box of sides $n\cdot 2^{e_k}$. `cost_atScale` (lines 64–65) equates the exponent cost of `atScale F n` with the side cost of that box.

`OneShort` (line 78) says that one exponent is $0$ and every other exponent is $1$ or $2$. `twos` (line 33) counts the coordinates equal to $2$. `shortE` (line 80) is the vector with a $0$ in one direction and $1$ elsewhere. `shortBox` (line 151) is the box with side $n$ in one direction and $2n$ in the others. `shortCost_eq` (lines 155–156) writes the short cost as $2F(\mathrm{shortBox})-F(\text{all sides }2n)$. `atScale_shortE` (lines 164–165) identifies the exponent cost at `shortE` with `shortCost` at scale $n$. `atScale_shortE_succ` (lines 173–174) identifies the exponent cost at `shortE + 1` with `shortCost` at scale $2n$. The remaining rewriting theorems are `dbl_apply` (line 22), `dbl_update_zero` (line 25), `twos_update_one` (line 35), `atScale_dbl` (line 56), and `oneShort_twos_zero` (line 82). None of them bounds a Wilson cost.

`exp_sub_one_le_ninth` (lines 68–69) says that $0\le p\le 1/9$ implies $e^p-1\le (10578/10000)\,p$. The proved constant is $10578/10000$. This copy has no docstring. The library copy at `formal/YMFormal/ShortSide.lean:37–39` has a docstring that names $10577/10000$ and a proof of $10578/10000$, already recorded above. The two proof texts, BoxRules lines 70–76 and ShortSide lines 40–46, display the same argument.

`exp_small_three_sixteenths` (lines 182–183) says that $0\le p\le 3/16$ implies $e^p-1\le (221/200)\,p$. `log_collision_small` (lines 199–200) assumes $0\le p\le 3/16$, $q>0$, and $1-q\le ((221/200)\,p)^2/2$, and concludes $-\log q\le (5/8)\,p^2$. Neither theorem is called by `wide_box_short_recurrence`. The factor $5/8$ enters that recurrence only as a hypothesis.

`oneShort_step` (lines 96–100) assumes nonnegativity of every exponent cost, the $1/9\to 29/50$ estimate, and $A\le 1/9$. If every one-short vector with $\mathrm{twos}=j$ has cost at most $A$, then every one-short vector with $\mathrm{twos}=j+1$ has cost at most $2A+(29/50)A^2$. The function $G$ is arbitrary. The same displayed hypotheses and the same conclusion appear at `formal/YMFormal/ShortSide.lean:118–122`.

`wide_short_side_recurrence` (lines 209–213) assumes nonnegativity, the $1/9\to 29/50$ estimate, the $3/16\to 5/8$ estimate, $\kappa\le 1/45$, and a cost at `shortE` at most $\kappa$ in every direction. It concludes that the cost at `shortE + 1` is at most $44\kappa^2$. The proof prints the majorants $(2013/1000)\kappa$, $(408/100)\kappa$, and $(838/100)\kappa$ after one, two, and three applications of `oneShort_step`. At $\kappa=1/45$, the one-step expression $2\kappa+(29/50)\kappa^2$ equals $(4529/2250)\kappa$, and $4529/2250<2013/1000$. The one-step expression on each later printed coefficient, again at $\kappa=1/45$, stays at most the next printed coefficient. The first call takes $A=\kappa$, and $\kappa\le 1/45\le 1/9$. The second takes $A=(2013/1000)\kappa$, and $(2013/1000)/45\le 1/9$. The third takes $A=(408/100)\kappa$, and $(408/100)/45=34/375\le 1/9$. The hypothesis $A\le 1/9$ of `oneShort_step` is therefore available for all three calls when $\kappa\le 1/45$. The third coefficient gives $(838/100)/45=419/2250$, and $419/2250>1/9$ while $419/2250\le 3/16$. The last step of the proof therefore calls the $3/16$ hypothesis, `terminal`, on that box. The square bound is $(5/8)(838/100)^2=175561/4000\le 44$. These comparisons were made with exact rational arithmetic in this session. They are a reading of the printed constants, not a kernel check. The proof does not claim that the cost itself exceeds $1/9$.

`wide_box_short_recurrence` (lines 239–246) assumes $n\ge 1$, nonnegativity of every side cost on every positive-side box, both quadratic estimates on those boxes, $\kappa\le 1/45$, and $\mathrm{shortCost}(F,n,i)\le\kappa$ in every direction. It concludes $\mathrm{shortCost}(F,2n,i)\le 44\kappa^2$. The statement and the proof text on lines 239–259 match `formal/YMFormal/CollisionSeed.lean:151–171`. The seed remains a hypothesis. `native_costs` supplies the three estimate hypotheses for `logBox` when the doubled side is positive. It does not supply $\kappa\le 1/45$.

`ledger/evidence/YM-R56/lean-audit.txt` lines 166–168 name `YMFormal.exp_sub_one_le_ninth`, `YMFormal.log_collision_small`, and `YMFormal.wide_box_short_recurrence`, with the three axioms and without a source hash. The audit does not name `oneShort_step`, `wide_short_side_recurrence`, `cost_swap`, or `exp_small_three_sixteenths`. A name in that audit is not a hash of either source file that declares it.

### The cut of a box

`lengths` (`ledger/evidence/YM-R55/AxisCut.lean:9`) keeps the sides of `d` in the directions other than `a`. `Clock` (line 10) is `Fin` of the integer `(d a).val`. `RowAt` (line 11) is a vertex of that transverse torus. `SliceFields` (lines 12–13) is a pair of a spatial-link field and a temporal-link field, one of each at every clock time. `FullField` (line 14) is a link field on the whole box. This file does not define `Side` or `Gauge`.

`siteCut` (lines 16–18) is a bijection from a vertex of the box to a clock time and a transverse vertex. `vertexAt` (lines 20–21) is the inverse. `vertexAt_time` (lines 23–24) says that the coordinate along `a` is the image of the clock time under `ZMod.finEquiv`. `vertexAt_space` (lines 25–26) says that a transverse coordinate is the corresponding coordinate of the row.

`next_space` (lines 28–29) says that a step in a transverse direction stays at the same clock time and steps the row. `next_time` (lines 41–42) says that a step in the direction `a` stays on the same row and moves the clock by `finRotate`. The time direction is periodic of length `(d a).val`.

`cutting` (lines 49–50) reads a full link field as the pair of its spatial links and its links in the direction `a`. `sewing` (lines 52–54) is the reverse reading. `fieldCut` (lines 59–71) packages the two as inverse bijections, and `map_mul'` is `rfl`, so the bijection preserves the pointwise product of link fields. `cut_volume` (lines 78–79) says that `cutting` pushes `fullLaw` forward to `cutLaw`. `fullLaw` (line 73) is `linksLaw`, the product of `G.probHaar` over the links of the box. `cutLaw` (lines 74–76) is the product, over the clock, of the transverse link measure and the transverse vertex measure. The proof uses preservation of Haar measure by a continuous surjective monoid homomorphism. It does not bound a cost. `G : Gauge` is a parameter.

`ledger/evidence/YM-R56/lean-audit.txt` lines 152–155 name `next_space`, `next_time`, `fieldCut`, and `cut_volume`, with the three axioms and without a source hash.

### The graph trace

`Z` (`GraphCollision.lean:38–39`) is the real part of `graphPart`. `linksLaw` (`GraphTrace.lean:11`) is the product of `G.probHaar` over spatial links, and `vertexLaw` (line 12) is the product over vertices.

`priceAcross` (lines 14–15) sums `G.price` of the temporal plaquette $X(e)\,u(\mathrm{dest}\,e)\,Y(e)^{-1}\,u(e_1)^{-1}$. `localWeight` (lines 17–18) is $\mathrm{halfWeight}(\beta,X)\,\exp(-\beta\cdot\mathrm{priceAcross})\,\mathrm{halfWeight}(\beta,Y)$. `halfWeight` (`GraphTorus.lean:21`) is $\exp(-\beta\cdot\mathrm{spaceEnergy}/2)$.

`graphPart` (`GraphTrace.lean:20–23`) integrates $\exp\big(-\beta\sum_i(\mathrm{spaceEnergy}(X_i)+\mathrm{priceAcross}(X_i,X_{\mathrm{finRotate}\,i},u_i))\big)$ against the product link measure and the product vertex measure. The sum runs over a complete clock, so the last slice meets the first. There is no hypothesis on $\beta$ or on $t$.

`transfer` (lines 25–26) is `gaugeHeat` of `halfWeight`. `transfer_weight` (lines 28–29) equates that kernel with the integral of `localWeight` against `vertexLaw`. The proof uses `torus_invariant`. It has no hypothesis $\beta\ge 0$.

`rectangular_cycle` (lines 37–38) says that `graphPart` at time extent $t$ equals `closed` of the link measure on the list of $t$ copies of `transfer`. The proof writes the Boltzmann weight as a product of one-step weights. It has no hypothesis $t>0$ and no hypothesis $\beta\ge 0$.

`transfer_cont` (lines 64–65) says that the transfer kernel is continuous in the pair of spatial fields. `graph_positive` (lines 85–86) assumes $\beta\ge 0$ and concludes that the sampled quadratic form `graphSample` is positive semidefinite, by `torus_positive`. `graph_trace_limit` (lines 88–89) assumes $t>0$ and concludes that the trace of the sample to the power $t$ tends to `graphPart`. Its proof calls `rectangular_cycle` and `transfer_cont`. It does not assume $\beta\ge 0$.

The proof of `rectangular_collision` (`GraphCollision.lean:45–54`) takes the limit of `matrix_collision` on those positive-semidefinite samples. The sign $\beta\ge 0$ enters through `graph_positive`. The two inequalities for $Z$ are that limit. They are not a short-side seed.

`ledger/evidence/YM-R56/lean-audit.txt` lines 144–148 name `transfer_weight`, `rectangular_cycle`, `transfer_cont`, `graph_positive`, and `graph_trace_limit`, with the three axioms and without a source hash.

### From the box integral to the one-step cost

`realBox` (`WilsonRecursion.lean:10–11`) is the real integral of $\exp(-\beta\cdot\mathrm{spaceEnergy})$ against `fullLaw`. `box_real` (lines 13–14) says that `boxPart` is that integral read as a complex number, for every real $\beta$. `realBox_pos` (line 16) says that the integral is positive, again with no sign hypothesis on $\beta$. `natDims` (line 32) replaces a coordinate $x_i$ by $\max(1,x_i)$. `logBox` (line 33) is the logarithm of `realBox` on those sides.

`native_axis` (lines 35–36) assumes $t>0$. It concludes that `realBox` of the box with side $t$ in the direction `a`, and with the other sides read through `natDims`, equals $Z$ of the transverse lengths at time $t$. The proof takes the real part of `box_axis`. A transverse coordinate that was $0$ is read as side $1$. There is no hypothesis $\beta\ge 0$.

`native_moments` (lines 46–50) assumes $\beta\ge 0$ and $x_a>0$. For $A$, $B$, and $C$ the real integrals at the box, at the box with side `a` doubled, and at the box with that side doubled again, it concludes $B\le A^2$ and $2(B^2-C)\le(A^2-B)^2$. The proof calls `native_axis` and `rectangular_collision`.

`log_scalar` (lines 62–66) assumes three positive real numbers and those two inequalities. For $p=2\log A-\log B$ and $r=2\log B-\log C$, it concludes $p\ge 0$, the bound $r\le(29/50)p^2$ when $p\le 1/9$, and the bound $r\le(5/8)p^2$ when $p\le 3/16$. The $1/9$ branch calls `exp_sub_one_le_ninth`. The $3/16$ branch calls `log_collision_small`. No gauge field enters.

`native_costs` (lines 96–99) is `log_scalar` applied to the three real integrals of `native_moments`. The hypothesis $\beta\ge 0$ is the one required by `rectangular_collision`. `wilson_short_recurrence` (lines 103–108) is `wide_box_short_recurrence` applied to `logBox`, with those three estimates and with the seed $\kappa\le 1/45$ passed through.

`ledger/evidence/YM-R56/lean-audit.txt` lines 169–175 name `box_real`, `realBox_pos`, `native_axis`, `native_moments`, `log_scalar`, `native_costs`, and `wilson_short_recurrence`, with the three axioms and without a source hash.

### The cube, the strip, and the dyadic cost

`uniform_potential` (`AxisOriginal.lean:11–12`) equates `spaceEnergy` on the transverse cube of side $n$ with `potential`. `uniform_graph` (lines 26–27) equates `graphPart` on that cube with `stripPartition`. Its proof identifies `halfWeight` with `evenPart` by `uniform_potential`, and identifies `transfer` with `heat` by `pinned_graph` (`GraphTorus.lean:48–49`). That declaration equates `gaugeHeat` of `evenPart` with `heat`. The proof of `pinned_graph` rewrites by `weight_second`, whose statement was not read. `original_cube` (`AxisOriginal.lean:39–40`) equates `boxPart` on the four-dimensional cube of side $n$ with `Wilson.partition`, by `box_axis`, `uniform_graph`, and `strip_cube`. The definitions of `potential`, `stripPartition`, `heat`, `evenPart`, `Wilson.partition`, and `strip_cube` are not in this file. The next subsection says which file `import Rectangular` names, and copies the declarations that file contains.

`short_ratio` (`WilsonDyadic.lean:9–11`) assumes $t>0$ and $2t=n.\mathrm{val}$. It concludes that the exponential of the short cost of `logBox` at scale $t$ equals the real part of $(\mathrm{stripPartition})^2/\mathrm{Wilson.partition}$. There is no hypothesis $\beta\ge 0$ and no seed. The proof uses `box_axis`, `uniform_graph`, and `original_cube`.

`allowance` (line 28) is $(44/45)^{2^j}/44$. Then $\mathrm{allowance}(0)=1/45$, because $(44/45)/44=1/45$, and $\mathrm{allowance}(j+1)=44\,\mathrm{allowance}(j)^2$, because $44\big((44/45)^{2^j}/44\big)^2=(44/45)^{2^{j+1}}/44$. Both identities were expanded in this session.

`dyadic_cost` (lines 30–32) assumes $\beta\ge 0$, $n>0$, and a short cost at scale $n$ at most $1/45$ in every direction. It concludes that $\mathrm{allowance}(j)\le 1/45$ and that the short cost at scale $2^j n$ is at most $\mathrm{allowance}(j)$. The successor step calls `wilson_short_recurrence` with the inductive bound as its seed. At the endpoint $1/45$, $44\cdot(1/45)^2=44/2025$ and $1/45=45/2025$, so the square step stays at most $1/45$. That comparison was checked by crossing the products. It is not a kernel check. The input seed is not discharged.

`seed_original_ratio` (lines 45–48) assumes $\beta\ge 0$, $b>0$, the same seed at scale $b$, and $2\cdot(2^j b)=n.\mathrm{val}$. It concludes that the real part of $(\mathrm{stripPartition})^2/\mathrm{Wilson.partition}$, minus one, is at most $2\,\mathrm{allowance}(j)$. The proof rewrites the real part by `short_ratio` and calls `exp_sub_one_le_ninth`. The factor in that lemma is $10578/10000$, and the theorem states the larger factor $2$.

`ledger/evidence/YM-R56/lean-audit.txt` lines 163–165 and 176–178 name `uniform_potential`, `uniform_graph`, `original_cube`, `short_ratio`, `dyadic_cost`, and `seed_original_ratio`, with the three axioms and without a source hash.

### Where `import Rectangular` resolves

`AxisOriginal.lean` line 2 is `import Rectangular`. `ledger/evidence/YM-R55/verify.py` lines 7–10 pass the pair `("YM-R37", "Rectangular")`, together with `("YM-R35", "DriveTrace")`, to `ledger/evidence/YM-R42/verify.py`. Lines 29–30 of that script copy each named evidence file into one module directory, under the imported name. In that directory, `import Rectangular` is the file `ledger/evidence/YM-R37/Rectangular.lean`. Line 11 of the same script requires the surrounding checkout to be the revision stored in `PIN`. Line 32 searches the copied directory and the built library of that checkout. This clone does not contain the object named by `PIN`, and it contains no file `YM/Slice/Ordered.lean`.

`Rectangular.lean` line 1 imports `DriveTrace`. The pair above takes that file from `ledger/evidence/YM-R35/DriveTrace.lean`. Line 1 of `DriveTrace.lean` is `import YM.Slice.Ordered`. Its only declarations are `wilsonQuad` (lines 11–15) and `normalized_drive_limit` (lines 20–45). It does not define `Gauge`, `potential`, `transition`, `heat`, `evenPart`, `weight_second`, or `partition`. The statement of `normalized_drive_limit` uses `heat` and `partition` without defining them.

In the resolved file, `stripEnergy` (lines 12–13) sums `potential a (x i)` and `transition a (x i) (x (finRotate b i)) (u i)` over the time index. Those two names are not defined in the file. `stripPartition` (lines 15–18) is the integral, over a time circle of leaves and of threads, of $\exp(-\beta\cdot\mathrm{stripEnergy})$ read as a complex number, against the product measures `threads` and `trans`. There is no hypothesis on $\beta$. `strip_closed` (lines 36–37) equates `stripPartition` at time extent $b$ with `closed` applied to `trans n G a` and to the list of $b$ copies of `heat a β`. The name `heat` is not defined in the file. `strip_cube` (lines 47–48) quantifies over $\beta\in\mathbb R$ and uses the file variables `G : Gauge`, `n : Side`, and `a : Axis`. The statement displays no seed and no sign hypothesis on $\beta$. It equates `stripPartition` at time extent `n.val` with `(partition G n β : ℂ)`, by `strip_closed` at $b=n.\mathrm{val}$ and by `partition_seen`. The file opens `Wilson` and does not define `partition`. The structure `Side` is not defined in this clone, so a field it may carry is not unfolded.

`original_cube` rewrites by `strip_cube` and writes its right-hand side as `Wilson.partition`. The definition of `Wilson.partition` is not in this clone, so the equality is not unfolded past that name. `evenPart` occurs in `strip_integrand` (line 22) as an argument of `unfold`, and it is not defined in the file. `weight_second` does not occur in the file. Its only occurrence in the Lean files of this clone is the rewrite at `GraphTorus.lean:53`. `GraphHeat.lean` line 1 imports `YM.Slice.Ordered`, the same absent module. The search for a definition of `Gauge` stops at that import.

`run.Realizes` (`GapForm.lean:157`) is likewise not defined in this clone. `ledger/evidence/YM-O10/ExistenceBand.lean` line 2 imports `YangMills.Existence`, and this clone has no file of that module. The same decision applies: the name stays unfolded.

`ledger/evidence/YM-R55/lean-audit.txt` lines 18–20 name `strip_integrand`, `strip_closed`, and `strip_cube`, and lines 55–57 name `uniform_potential`, `uniform_graph`, and `original_cube`, with the three axioms and without a source hash. The audit does not identify the bytes of `YM.Slice.Ordered`.

### The $\pm 1$ layer

The header of `formal/YMFormal/Layer.lean` (lines 6–8) says that a configuration assigns spatial links in $\mathbb Z^\times$ and temporal links in $\mathbb Z^\times$, and that the spatial energy `Es` is an arbitrary real function. The theorems below keep that generality. They do not mention `Gauge`.

`sgn` (line 21) reads a unit as a real number. `sgn_one` and `sgn_mul` (lines 23–24) say that the reading of $1$ is $1$ and that the reading preserves products. `sgn_cases` (line 25) says that the value is $1$ or $-1$. `sgn_mul_self` (line 27) says that the square is $1$. `sgn_prod` (line 29) passes the reading through a finite product.

`walk_sum` (lines 40–42) is an identity for an arbitrary real matrix: a sum over walks of length $n$, closed by an arbitrary weight $g$, equals the sum of the entries of $W^n$ against $g$. The case $n=0$ is included. `closed_walk_sum` (lines 71–72) assumes $t\ge 1$ and concludes that the sum over closed walks of length $t$ equals the trace of $W^t$.

`tempE` (lines 96–97) sums, over sites and transverse directions, one minus the sign of the four-link product $\sigma\, \tau(\mathrm{shift})\, \sigma'\, \tau$. Each summand is $0$ or $2$, by `sgn_cases`. `layerCard` (lines 100–101) is the number of spatial configurations times the number of temporal configurations. `layerCard_pos` (line 103) says that this product is positive.

`transfer` (lines 110–113) is the matrix on spatial configurations whose entry is $\mathrm{layerCard}^{-1}\exp(-\beta E(\sigma)/2)\exp(-\beta E(\sigma')/2)$ times the sum over temporal fields of $\exp(-\beta\cdot\mathrm{tempE})$. `layerZ` (lines 116–118) is $\mathrm{layerCard}^{-t}$ times the sum of the Boltzmann weights of $t$ slices. The time circle uses `finRotate`. There is no hypothesis on $\beta$.

`layerZ_eq_trace` (lines 120–121) assumes $t\ge 1$ and concludes that `layerZ` equals the trace of `transfer` to the power $t$. It does not assume $\beta\ge 0$.

`chi` (line 143) is the product of the link signs over a finite set of links. `exp_sgn` (line 146) says that $e^{\beta u}=\cosh\beta+u\sinh\beta$ for $u=\pm 1$. `psi` (lines 152–153) is the product, over the links in a set, of the two temporal signs at the ends of the shifted bond. `psi_mul` (lines 155–156) says that this product is a homomorphism in the temporal field. `sum_psi_nonneg` (lines 164–165) says that the sum of `sgn (psi τ)` over all temporal fields is nonnegative. The proof splits into the constant value $+1$ and the case with a value $-1$, and in the second case the translation identity forces the sum to equal its negative.

`coeff` (lines 177–179) packages $\mathrm{layerCard}^{-1}\exp(-\beta\cdot|\Lambda\times D|)\,\sinh\beta^{|A|}\,\cosh\beta^{N-|A|}$ times that character sum. `coeff_nonneg` (lines 181–182) assumes $\beta\ge 0$ and concludes that the coefficient is nonnegative. The proof uses $\sinh\beta\ge 0$. `exp_tempE` (lines 190–193) expands the temporal Boltzmann weight as the sum of these character terms, with no sign hypothesis on $\beta$. `transfer_eq_sum` (lines 214–217) writes `transfer` as the sum over link sets of `coeff` times a rank-one matrix built from $\exp(-\beta E/2)\,\mathrm{chi}$. `transfer_posSemidef` (lines 225–226) assumes $\beta\ge 0$ and concludes that this sum is positive semidefinite.

`transfer_trace_pos` (lines 231–232) says that the trace is positive, for every real $\beta$. Each diagonal entry contains a sum of exponentials. The sign hypothesis is not used. `layerSpec` (lines 241–242) is `specSeq` of the positive-semidefinite transfer, so it requires $\beta\ge 0$. `layerSpec_spectrum` (lines 244–246) concludes that this sequence is a `Spectrum`, using `transfer_trace_pos` for the positive-trace field. `layerZ_eq_partition` (lines 249–251) assumes $\beta\ge 0$ and $t\ge 1$ and equates `layerZ` with `partition` of that sequence.

`ledger/evidence/YM-R29/lean-audit.txt` line 10 records the module `YMFormal.Layer`. That line does not name these declarations and does not hash the source. This session did not rebuild.

## Evidence

The plateau check is `ledger/evidence/YM-A05/plateau_costs.rs`, compiled with `rustc -O` and run under `nice -n 19`. Its output is `ledger/evidence/YM-A05/plateau_costs.txt`, which ends with `ALL CHECKS PASSED`. The edge check `ledger/evidence/YM-A05/declaration_edges.rs` was compiled the same way and its output `declaration_edges.txt` ends with `ALL CHECKS PASSED`. It checks $1/(2\cdot 2)=1/4$, the bound $\exp(1/4)<113/88$, the reading $\max(1,0)=1$, the identity $2\cdot 22=44$ together with the inequality of $2/45$ and $4/2025$, the transverse product $2\cdot(2^k n)$, and the displayed product of a length with a denominator. It does not evaluate a Wilson integral. The plateau program was not rerun. The three printed failure counts are $32$, $108$, and $256$. The witness lines are `cost_u=10`, `cost_du=20` for $t=2$; `cost_u=7`, `cost_du=14` for $t=3$; and `cost_u=2`, `cost_du=4` for $t=4$. The constant-$5$ control has every cost equal to $5$, so the sharp estimate is not invoked on that control. The zero control does invoke it.

The comparisons of hashes are the SHA-256 of the present `SeedAllWidths.lean` and `CostGrowth.lean` against the first content line of `ledger/evidence/YM-R112/SeedAllWidths.check.txt` and `CostGrowth.check.txt`. They match. The axiom lines of those two transcripts, and of `ledger/evidence/YM-R56/lean-audit.txt` at the `native_costs` line, were read. The module lists in the YM-R11, YM-R21, YM-R28, and YM-R29 audit files were read, as were the single-module reports named in the inventory. `formal/check.sh` lines 1–14 were read. The products $192\cdot 360=69120$ and $(12/4)\cdot 24=72$, and the equality $7/360+1/360=1/45$, were checked by direct arithmetic in this session. They are readings of the proofs, not kernel checks. The SHA-256 of the present `TwoDirection.lean` and `TwoDirectionAt.lean` equals the hash on line 5 of the corresponding `.check.txt`. The integer products $17\cdot 24=408$, $60\cdot 5=300$, and $2\cdot 19=38$ were checked in this session; they are the constant reading of `area_law_seed`, not a separate kernel check. The comparisons $4529/2250<2013/1000$, $(2013/1000)/45\le 1/9$, $(408/100)/45=34/375\le 1/9$, $(838/100)/45=419/2250$, $419/2250>1/9$, $419/2250\le 3/16$, and $(5/8)(838/100)^2=175561/4000\le 44$ were checked with exact rational arithmetic in this session. They read the printed constants in `wide_short_side_recurrence`. They are not a kernel check. `AxisEnergy.lean`, `GraphHeat.lean`, and `BoxRules.lean` were read through their last lines, and the statement of `wide_box_short_recurrence` was compared with `CollisionSeed.lean:151–171`. `AxisCut.lean`, `GraphTrace.lean`, `GraphCollision.lean` at the definition of `Z`, `WilsonRecursion.lean`, `WilsonDyadic.lean`, and `AxisOriginal.lean` were read through their last lines. The identities $(44/45)/44=1/45$, $44\big((44/45)^{2^j}/44\big)^2=(44/45)^{2^{j+1}}/44$, $44/2025<45/2025$, and $10578/10000\le 2$ were checked by expanding the products. `Layer.lean` was read through its last line. `ledger/evidence/YM-R29/lean-audit.txt` line 10 names the module and does not name the declarations. The SHA-256 fingerprints of the present files, which no opened audit prints, are `6a50220251e06e17edf48ea38ae26c403f88ce7ee01a64db591d5252023f0cb2` for `formal/YMFormal/ShortSide.lean`, `3187813a53742c6de5ded860254b82fdcf8f7eb7b1ef764c5639010479c78525` for `formal/YMFormal/Z2.lean`, `422422c511b4820a2f0ca156777f4d27423ee4ed8f34b891191d1185b2af6375` for `ledger/evidence/YM-R56/WilsonRecursion.lean`, `75ed61ea66bf691d582ba7ad0cb7b3e815be0fcd6e9ea810d8b5ee4812311353` for `ledger/evidence/YM-R37/Rectangular.lean`, and `a68cf8c4755fe98bd24b8bdd65f2ad550d512353d62a7fda035d289ecbc49881` for `ledger/evidence/YM-R35/DriveTrace.lean`. They are not kernel matches.

## Findings about existing notes

`notes/YM-F02-z2-end-to-end.md`, lines 7–9, matches `z2_gap` as read at `Z2.lean:299–308`, including the absence of any hypothesis outside $n\ge 1$ and the stated range of $\beta$. It does not mention `z2_gap_short`.

`notes/YM-R112-seed-area-law-all-sides.md`, in the paragraph that points to `native_costs`, says that declaration gives a nonnegative cost and the $29/50$ estimate on every axis with positive side, and that the note had not audited the file. The declaration also gives the $5/8$ bound at $3/16$, and its hypothesis is that the doubled side is positive, with other zero coordinates lifted by `natDims`. The note’s sentence about $29/50$ matches one conjunct.

`notes/YM-R69-tuned-volume-rows.md` iterates `native_costs` to a limit zero. The declaration is one step, as recorded under strength item 6.

`formal/MAP.md` line 41 says that `YMFormal.ReplicaSwap` derives the negative-log-purity bound in terms of twice the relative entropy to a positive normalized product law. The declaration `replica_purity_le_twice_information` (`ReplicaSwap.lean:104–111`) bounds the negative logarithm of a Gram sum of squares. That quantity is not `purity` (`Purity.lean:33`). The relative-entropy bound itself is what the declaration states.

## Not done, not checked

The modules named in the inventory, the short-side chain, the bridge, the two-direction area law, the YM-O10 conditional band, the Wilson cut and trace, the dyadic cost, the layer, and the file named by `import Rectangular` are written above. Lean was not rebuilt. The bridge was not formalized. The Wilson seed was not discharged.

`Gauge`, `Side`, `potential`, `transition`, `heat`, `evenPart`, `weight_second`, `Wilson.partition`, and `Realizes` are not defined in this clone. Their imports leave at `YM.Slice.Ordered` and at `YangMills.Existence`. Those modules were not sought further inside this clone. `strip_matrix_limit`, `strip_sample_positive`, and `strip_half_ratio` were not copied statement by statement; the audit lines that name them were. The fingerprints above were not found in an opened transcript, so they were not read as kernel matches. The plateau scan uses integer heights. The case split covers a real height $c>1/9$; the program does not substitute a non-integer height. The constant-$5$ control does not exercise the sharp estimate.

## Questions for a reviewer

Is the zero extension the intended reading of the comment at `SeedAllWidths.lean:25–27`, or should `Hyp` be restated on positive integers only? Is `eigenvalues₀` in the Mathlib used by `spectrum_specSeq` decreasing, with index $0$ largest? The type `Gauge` is not defined in this clone; which element of the external module `YM.Slice.Ordered`, at the revision named by `PIN` in `ledger/evidence/YM-R42/verify.py` line 11, is the $SU(2)$ Wilson measure?

## Self-review

The Result names $n\ge 1$, nonnegativity, the $1/9$ estimate, the seed $\le 1/80$ in every direction, and the exponential bound on $r(k)$. Each of those is a hypothesis of `conditional_gap_short`. The $\mathbb Z_2$ window $1/(80\cdot 192\cdot n^4)$ is the one in `z2_gap_short`, and it was not replaced by the $1/7480$ window of `z2_gap`. The factor $40$ belongs to $1/80$; the factor $44$ belongs to $1/45$. They were not combined.

The bridge was tested against a zero first side: the cost collapses to the value of $F$, so a negative value is a counterexample to “`Hyp` follows from positive-side hypotheses alone.” The zero extension blocks that counterexample. The argument was also checked for a positive box: doubling stays inside the positive-side region, so (E) applies. Symmetry was not claimed for a box that the extension sends to zero unless both sides of the swap are zero.

The hash comparison uses the hash printed in the transcript and the hash of the file now in the tree. It does not re-run the kernel. A module record without a hash was not promoted to a hash match. `toy_false` was not treated as a theorem of the chain. The Wilson seed was not marked discharged.

The later inventory was checked against the declarations by line. The theorem counts printed in the single-module reports were compared with the number of `theorem` lines now in those files. The one-theorem `TransverseSign` report was not read as a check of the four present declarations. `QuadratureGap`, `Influence`, `InfluenceFloor`, `SmoothStar`, and `BulkDiameter` were not labeled kernel-checked. The factor $2$ and the threshold $1/45$ in `seed_half_impurity` were not replaced by the factor $40$ and the threshold $1/80$. The denominator $22$ in `full_period_excited_bound` was not replaced by the denominator $44$ in `quadrature_ratio_thermal`. `Spectrum.le_top` was re-read before describing the stored-entry bound. The products $192\cdot 360$ and $(12/4)\cdot 24$ were multiplied in this session. No Wilson integral was marked evaluated. The name `jointExistence_mass_gap_from_seed` was not read as a discharged mass gap: the seed $\le 1/45$ remains inside the implication, and `Realizes` was not unfolded. The SHA-256 comparison for the two direction files uses the hash printed in the transcript and the hash of the file now in the tree. The rejected control that carries `sorryAx` was not treated as the accepted proof. The products $17\cdot 24$ and $60\cdot 5$ were multiplied in this session. The thresholds $1/19$ and $1/38$ were not replaced by $1/80$ or $1/45$.

`AxisEnergy.lean`, `GraphHeat.lean`, and `BoxRules.lean` were read through their last lines. `box_axis` was not given a hypothesis $\beta\ge 0`. `wide_box_short_recurrence` was not read as a discharge of the seed: $\kappa\le 1/45$ and the short-cost bound stay in the statement. The factor $44$ was not replaced by $40$, and $1/45$ was not replaced by $1/80$, $1/19$, or $1/7480$. The audit names shared by `BoxRules.lean` and `formal/YMFormal/` were not treated as a hash of either file. The majorant $419/2250$ was not described as a lower bound on the cost. The private lemma `overlap` was not listed as a public theorem.

The cut, the graph trace, and the Wilson recursion were read after that pass. `realBox_pos` was not given a hypothesis $\beta\ge 0$. `rectangular_cycle` was not given a hypothesis $t>0`. `dyadic_cost` was not read as a discharge of the seed: the bound $1/45$ at the first scale stays in the statement, and each later step passes its inductive bound to `wilson_short_recurrence` as that theorem’s seed. The factor $2$ in `seed_original_ratio` was not replaced by $10578/10000$, and $10578/10000$ was not replaced by $2$ inside `exp_sub_one_le_ninth`. The imported names `Wilson.partition`, `stripPartition`, `heat`, and `evenPart` were not given definitions from an unread file. `weight_second` was not unfolded. The `Layer` file was then read through its last line. `Es` was not specialized to a plaquette energy, and the codomain $\mathbb Z^\times$ was not replaced by a non-abelian group. `transfer_trace_pos` was not given a hypothesis $\beta\ge 0$. `closed_walk_sum` was not applied at $t=0$. The character sum was not claimed to be a Wilson integral. A later name search did not find `Gauge` or `Wilson.partition` among the Lean declarations in this repository. The `stripPartition` in `ledger/evidence/YM-R37/Rectangular.lean` was not treated as the function used by `uniform_graph`, because the import `Rectangular` was not tied to a module root.

That import was then read from `ledger/evidence/YM-R55/verify.py` lines 7–10 and from `ledger/evidence/YM-R42/verify.py` lines 29–30. The copied file is `ledger/evidence/YM-R37/Rectangular.lean`, so the `stripPartition` in that file is the name `uniform_graph` rewrites to. The integrand still calls `potential` and `transition`, and `strip_cube` still calls `partition`. Those three names were not given definitions from this clone. `DriveTrace.lean` was read through line 50. Its theorem was not shortened to the lines before the proof. The audit citations for `strip_cube` were taken from lines 18–20, not from the following three names. The case split was checked at $c\le 1/9$: the doubled cost $2c$ then exceeds $(29/50)c^2$, so that range was not claimed. A negative height makes a cost negative and was not claimed. The products $4\cdot 8$, $4\cdot 27$, and $4\cdot 64$ were compared with the printed counts $32$, $108$, and $256$. The constant-$5$ control was not described as a test of the sharp estimate. The Wilson seed was not marked discharged. The thresholds were not mixed.

## Corrections after self-review

2026-12-10. The task stays DONE. This section does not mark it again. No Lean file was edited, and Lean was not rebuilt. The Wilson seed stays inside the implications that already carry it.

The Result now records four readings that its earlier sentences dropped. `shortCost` in `jointExistence_mass_gap_from_seed` is applied at lattice side $L\cdot(\mathrm{denominator}\, N).\mathrm{val}$; the docstring calls that product the physical length $L$. `GapAbove` is the conjunction of the limit theory and every vacuum sector of one phase reconstruction. `native_costs` reads every coordinate through `natDims`, so a zero other than the doubled side becomes side $1$, while the doubled side stays positive. `z2_gap_short` bounds `z2Ratio` at transverse side $2\cdot(2^k n)$, raised to the power $n$, inside $0\le\beta\le 1/(80\cdot 192\cdot n^4)$.

The chain section now records why $n=0$ is not a counterexample to `conditional_gap_ratio`. The declaration still does not take $n\ge 1$ as a hypothesis. At $n=0$ the printed conclusion is $1\le 1/2$, but $\delta(0)\le 1/4$ and $\exp(1/4)-1<25/88<1$, so the defect hypothesis fails. The integer check is `ledger/evidence/YM-A05/declaration_edges.rs`. Its transcript ends with `ALL CHECKS PASSED`. The same transcript checks $\max(1,0)=1$, the product $2\cdot(2^k n)$, the displayed product of a length with a denominator, and the identity $2\cdot 22=44$. That identity is why `seed_half_impurity` (`QuadratureGap.lean`, line 120) can carry the coefficient $2$ and the denominator $44$ while `full_period_excited_bound` (`SlabComparison.lean`, line 127) carries the denominator $22$ before the square. The two printed forms, $2/45$ and $4/2025$ at the first scale, are different quantities. They were not rewritten into each other.

The rest of the body was left. Strength item 4 already named `natDims`. The chain already separated the transverse side $2\cdot(2^k n)$ from the side $2^k n$ of `z2_gap`. The inventory of the conditional band already wrote the product $L$ times the denominator. The plateau scan was not rerun. The thresholds $1/80$, $1/45$, $1/19$, and $1/7480$ were not combined. The factor $40$ was not replaced by $44$. The docstring constant $10577/10000$ was not substituted for the theorem constant $10578/10000$.
