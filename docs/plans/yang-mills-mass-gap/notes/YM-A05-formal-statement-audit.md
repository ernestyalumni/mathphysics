# YM-A05 — What the formal library states

Grok 4.7 (unattended session), 2026-12-10. Unreviewed draft. The packet for this audit is `tasks/YM-A05b.md`. The file `tasks/YM-A05.md` is a different task and was not edited. No Lean build was run. Existing Lean files were not edited.

## Result

Conditional on a short-side seed, the library contains abstract ratio bounds. It does not contain a mass gap for the Wilson theory, and this note does not claim one.

The declaration `conditional_gap_short` (`formal/YMFormal/ShortSide.lean`, lines 268–274) says the following. Let $F$ be a real function of four natural-number sides, let $n\ge 1$, and let $r$ be a sequence of nonnegative reals. Assume that every directional doubling cost is nonnegative on every box with all sides positive, and that a cost at most $1/9$ on such a box doubles to at most $(29/50)$ times its square. Assume that every directional short-side cost at scale $n$ is at most $1/80$. Assume that, in one fixed direction $i$ and at every dyadic scale, $r(k)$ raised to the power $2^k n$ is at most $e^{\kappa_i(2^k n)}-1$. Then $r(k)^n\le 1/2$ for every $k$. The exponent on the conclusion is the seed length $n$, so the bound does not deteriorate as $k$ grows. The sequence $r$ is not identified with a Wilson eigenvalue inside this declaration.

For the elementary $\mathbb Z_2$ gauge theory, `z2_gap_short` (lines 332–333) discharges every hypothesis of that statement when $0\le\beta\le 1/(80\cdot 192\cdot n^4)$ and $n\ge 1$. The conclusion is the same ratio bound for `z2Ratio`, which is entry $1$ divided by entry $0$ of `z2Spec`. That spectrum is the sorted spectrum of the $\mathbb Z_2$ transfer matrix (`layerSpec`, `specSeq`). This is a strong-coupling statement about $\mathbb Z_2$. It is not a statement about $SU(2)$.

For a value `G : Gauge` and $\beta\ge 0$, `YM.GraphWilson.native_costs` (`ledger/evidence/YM-R56/WilsonRecursion.lean`, lines 96–99) gives nonnegativity of the side cost of `logBox G β`, the $1/9\to 29/50$ bound, and the $3/16\to 5/8$ bound, on a box whose side in the doubled direction is positive. `wilson_short_recurrence` (lines 103–105) still takes the seed $\kappa\le 1/45$ as a hypothesis and concludes only the next short-side cost, $\kappa(2n)\le 44\kappa^2$. The seed, the identification of a ratio $r$ with an eigenvalue, permutation symmetry of $\log Z$, and monotonicity of an arbitrary cost are not conclusions of these two declarations. The type `Gauge` is used and is not defined in the files read for this section.

The structure `Hyp` of `ledger/evidence/YM-R112/SeedAllWidths.lean` (lines 69–76) is not a consequence of the hypotheses of `box_short_recurrence` alone. A paper bridge is stated below. It adds permutation symmetry, monotonicity of each directional cost on positive-side boxes, and the extension by zero on any box with a zero side. That bridge is a paper argument. Its label is **conjectured**.

## Labels

| Statement | Label |
|---|---|
| `conditional_gap_short`, as read at `ShortSide.lean:268–294` | kernel-checked only as a module record: `ledger/evidence/YM-R29/lean-audit.txt` line 13 names `YMFormal.ShortSide`, and line 24 lists the axioms `propext`, `Classical.choice`, `Quot.sound`. The record has no source hash. This session did not rebuild. |
| `z2_gap` and `z2_gap_short` | same module record for `YMFormal.Z2` and `YMFormal.ShortSide` (`YM-R29/lean-audit.txt` lines 12–13). No source hash. |
| `YMR112W.recurrence_step`, `frozen_recurrence`, `seed_all_widths`, `tube_seed_all` | kernel-checked. `SeedAllWidths.check.txt` names each declaration and the same three axioms. The SHA-256 recorded there equals the hash of the present `SeedAllWidths.lean`. |
| `YMR112.cost_growth`, `tube_seed` | kernel-checked, by the same test against `CostGrowth.check.txt`. |
| `YM.GraphWilson.native_costs`, `wilson_short_recurrence` | the names and the three axioms appear in `ledger/evidence/YM-R56/lean-audit.txt` lines 174–175. That file does not hash the source and does not print the statements. |
| The bridge from positive-side costs, symmetry, and monotonicity to `Hyp` | conjectured. Paper argument in this note. Not formalized. |
| The four-dimensional seed, and a mass gap for the Wilson theory | open. No declaration read here discharges them. |

## How a report is read

`formal/MAP.md` says the check is `formal/check.sh --strict`, with no `sorry`, and with only the axioms `propext`, `Classical.choice`, and `Quot.sound`. This session did not run that script. A declaration is called kernel-checked here only in the sense of the table above. A module line that does not hash the source does not, by itself, identify the bytes now on disk with the bytes that were compiled.

The opened module records are `ledger/evidence/YM-R11/autoimplicit/check-strict-final-2026-11-29.txt` (125 theorems, through `Mesh`, and `ShortSide`), the sibling file with `autoImplicit` off (123 theorems, through `ShortSide`, without `Mesh`), `ledger/evidence/YM-R28/lean-audit.txt` (180 theorems, through `BoundaryCovariance`), `ledger/evidence/YM-R29/lean-audit.txt` (182 theorems, through `ColorObserver`), and `ledger/evidence/YM-R21/lean-audit.txt` (`CollisionSeed`, 16 theorems). Each of these ends with the same three axioms.

`formal/check.sh` line 14 also names `YMFormal.Influence`, `InfluenceFloor`, `QuadratureGap`, `SmoothStar`, and `BulkDiameter`. No opened report names those five modules. They are not labeled kernel-checked in this note.

`formal/Audit/Toy.lean` is not in that module list. Its six theorems end in `sorry` (lines 10–15). `toy_false` (line 11) omits $0\le a$. Those statements are not theorems of the chain.

## The chain, after one unfolding

Indices: in `Purity.lean` lines 9–11 the comment says `lam 0` is $\lambda_1$ and `lam 1` is $\lambda_2$. The structure `Spectrum` (lines 36–40) requires $0<\mathrm{lam}(0)$, $0\le\mathrm{lam}(j)\le\mathrm{lam}(0)$, and summability. It does not require the tail to be decreasing. `specSeq` (`MatrixSpectrum.lean`, lines 29–30) pads `eigenvalues₀` with zeros, and `spectrum_specSeq` (lines 62–64) uses `eigenvalues₀_antitone`, so index $0$ is a largest eigenvalue and index $1$ is a second largest, with multiplicity. `z2Spec` is `layerSpec`, which is `specSeq` of the transfer matrix (`Layer.lean`, lines 240–242; `Z2.lean`, lines 222–224). An abstract `Spectrum` supplied by a caller need not be sorted. A bound on `lam 1 / lam 0` is then a bound on those two entries.

Purity, one unfolding (`Purity.lean`): $\mathrm{partition}(\lambda,n)=\sum_j\lambda_j^n$, and $\mathrm{purity}(\lambda,n)=\mathrm{partition}(\lambda,2n)/\mathrm{partition}(\lambda,n)^2$. `purity_bounds` (line 101) assumes `Spectrum` and $n\ge 1$, and concludes that the purity equals $(1+q)/(1+s)^2$, is at most $1$, that the excited sum $s$ is at most $1/\mathrm{purity}-1$, that this quantity is at most $2s+s^2$, and that the excited sum at $2n$ is at most $s^2$. The comment at lines 12–13 says that $Z(n)=\operatorname{Tr} T^n$ is not formalized in that file.

`doublingCost` ( `Doubling.lean`, line 36) is $2\log\mathrm{partition}(t)-\log\mathrm{partition}(2t)$. For a `Spectrum` and $t\ge 1$ it equals $-\log\mathrm{purity}$ (line 39), it is nonnegative (line 49), and if it is at most $1/4$ then the cost at $2t$ is at most $4$ times its square (line 63). `doubling_cost_sharp` (`ShortSide.lean`, line 49) replaces $1/4$ and $4$ by $1/9$ and $29/50$. The docstring on line 37 says the constant $10577/10000$; the theorem on line 39 says $10578/10000$. The declaration is the larger constant.

`sideCost F i x` (`Rectangle.lean`, lines 346–347) is $2F(x)-F(x\text{ with side }i\text{ doubled})$. `shortBox n i` has side $n$ in direction $i$ and side $2n$ in the other three (`ShortSide.lean`, line 207). `shortCost` is the side cost of that box (line 210). The comment on line 209 and `shortCost_eq` (line 212) agree: the short cost is $2F(\mathrm{shortBox})-F(2n,2n,2n,2n)$. When $F=\log Z$, that is $2\log Z(n;2n,2n,2n)-\log Z(2n,2n,2n,2n)$.

`box_short_recurrence` (lines 239–244) assumes $n\ge 1$, nonnegativity of every directional side cost on positive-side boxes, the $1/9\to 29/50$ estimate on those boxes, $\kappa\le 1/80$, and $\mathrm{shortCost}(F,n,i)\le\kappa$ in every direction. It concludes $\mathrm{shortCost}(F,2n,i)\le 40\kappa^2$. The proof reduces to `short_side_recurrence` on the exponent picture `atScale F n`.

`conditional_gap_ratio` (`RankOne.lean`, lines 44–49) assumes $c_1\ge 2$, nonnegative $\delta$ and $r$, the recurrence $\delta(k)\le 1/(2c_1)\Rightarrow\delta(k+1)\le c_1\delta(k)^2$, the start $\delta(0)\le 1/(2c_1)$, and $r(k)^{2^k n}\le e^{\delta(k)}-1$. It concludes $r(k)^n\le 1/2$. It does not require $n\ge 1$ or $\delta(k)>0$. The logarithmic `conditional_gap` (`ConditionalGap.lean`, lines 56–61) does require $\delta(k)>0$ for every $k$, and concludes $(\log 2)/n\le\mathrm{gap}(k)$. A zero defect makes that logarithmic statement inapplicable. The ratio statement remains applicable and gives $r(k)^n\le 1/2$.

`conditional_gap_short` sets $\delta(k)$ to the supremum of the four short-side costs at scale $2^k n$, takes $c_1=40$, and uses $1/80=1/(2\cdot 40)$. The seed hypothesis is the closed inequality $\le 1/80$, not equality with $1/80$. A smaller seed still satisfies it.

The cube-defect chain is a different constant. `conditional_gap_of_boxes` (`Rectangle.lean`, lines 402–409) uses the estimate at $1/4$ with factor $4$, the seed $\Delta(n)\le 1/7480$, and $c_1=3740$. `conditional_gap_strong_coupling` (`Seed.lean`, lines 164–175) adds $0\le$ the upper bound on $\beta$ written as $\beta\le 1/(7480\cdot 192\cdot n^4)$ and the plaquette bound $-2\beta\cdot 6\prod x_k\le F(x)\le 0$. `z2_gap` (`Z2.lean`, lines 302–304) discharges that package for `z2F` and concludes `z2Ratio` at side $2^k n$, raised to the $n$, is at most $1/2$. The transverse side in `z2_gap` is $2^k n$. The transverse side in `z2_gap_short` is $2\cdot(2^k n)$. The two theorems are not the same statement.

The $1/45$ chain is also different. `wide_box_short_recurrence` (`CollisionSeed.lean`, lines 151–158) assumes the $1/9\to 29/50$ estimate and a terminal estimate $p\le 3/16\Rightarrow p(2)\le(5/8)p^2$, takes $\kappa\le 1/45$, and concludes the next short cost is at most $44\kappa^2$. `conditional_gap_wide_short` (lines 198–209) reduces a $1/45$ seed to `conditional_gap_short` at scale $32n$, and the conclusion is $r(k)^{32n}\le 1/2$. `transfer_gap_of_wide_seed` (lines 237–242) still assumes the seed $\le 1/45$. It assumes a `Spectrum` and a trace identity in every direction, and concludes the same power $32n$ for every excited index. `z2_all_ratios_of_wide_seed` (lines 318–321) discharges the trace identity for $\mathbb Z_2$ and still assumes the seed.

## Premises of “seed implies gap”

The sentence read from the library is the conclusion of `conditional_gap_short`: under the hypotheses of that declaration, $r(k)^n\le 1/2$. Each premise:

| Premise | Where it is discharged | Where it stays open |
|---|---|---|
| $n\ge 1$ and $r(k)\ge 0$ | $\mathbb Z_2$: `z2Ratio_nonneg` (`Z2.lean:278`), used at `ShortSide.lean:328` | Wilson: `wilson_short_recurrence` has no ratio $r$ |
| Side costs nonnegative on positive-side boxes | $\mathbb Z_2$: `z2_nonneg` (`Z2.lean:260`). A `Gauge` value: `native_costs`, first conjunct, when the doubled side is positive | Not a theorem for a named $SU(2)$ element, because `Gauge` is not defined in the files read here |
| $1/9\to 29/50$ | $\mathbb Z_2$: `z2_estimate_sharp` (`ShortSide.lean:298`). A `Gauge` value: `native_costs`, second conjunct | Same remark on `Gauge` |
| Short cost $\le 1/80$ in every direction | $\mathbb Z_2$: `z2_gap_short`, from `shortCost_le_boxDefect`, `seed_of_wilson_bound`, and `z2F_bounds`, when $0\le\beta\le 1/(80\cdot 192\cdot n^4)$ | Open for Wilson. `wilson_short_recurrence` and `dyadic_cost` (`WilsonDyadic.lean:30–32`) take a seed $\le 1/45$ as a hypothesis. `seed_original_ratio` (line 45) takes the same hypothesis |
| $r(k)^{2^k n}\le e^{\kappa_i(2^k n)}-1$ | $\mathbb Z_2$: `z2_from_shortCost` (`ShortSide.lean:308`), using `ratio_pow_le_defect` and `z2Spec` | Open for Wilson. `transfer_gap_of_wide_seed` discharges the corresponding bound from an explicit trace identity, which `z2_all_ratios_of_wide_seed` supplies for $\mathbb Z_2$ and which is not supplied for Wilson in the declarations read here |
| Monotonicity of a cost under doubling its own side, at every size | Not a hypothesis of `conditional_gap_short` | Not a theorem of `Doubling.lean`. It is a field of `YMR112W.Hyp` |
| Permutation symmetry of $F$ | Not a hypothesis of `conditional_gap_short`. The short-side proof quantifies costs in every direction separately | Stated as a paper lemma in the comment at `SeedAllWidths.lean` lines 22–23, and not formalized there |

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

## The bridge to `Hyp`

`box_short_recurrence` assumes, on boxes with all four sides positive: every directional side cost is nonnegative, and a cost at most $1/9$ doubles to at most $(29/50)$ times its square. `YMR112W.Hyp` (`SeedAllWidths.lean:69–76`) asks for three permutation identities, nonnegativity of the first-side cost, monotonicity of that cost under doubling the first side, and the same $1/9\to 29/50$ bound, and it quantifies over every natural number, including zero. The comment on lines 25–27 says that extending a positive-side function by zero meets the zero-side cases. That sentence is a comment, not a theorem.

Monotonicity does not appear among the hypotheses of `box_short_recurrence`. This audit did not derive it from nonnegativity and the $1/9$ estimate, and it did not finish a counter-model. The bridge takes it as an extra assumption, which is the extra assumption named in the queue.

**Paper statement.** Let $F$ be a real function of four natural-number sides. Assume:

- (N) and (E). On every box with all sides positive, and in every direction, the side cost is nonnegative, and a side cost at most $1/9$ doubles, in its own direction, to at most $(29/50)$ times its square.
- (M). On every such box, and in every direction, doubling the side does not increase that directional cost.
- (S). On every box with all sides positive, $F$ is unchanged by permuting the four coordinates.

Define $G$ by $G=F$ on boxes with all sides positive, and $G=0$ if any side is zero. Then $G$, read as a function of four separate natural numbers in the coordinate order $(0,1,2,3)$, satisfies `YMR112W.Hyp`. On every box with all sides positive, the first-side cost of $G$ equals the side cost of $F$ in direction $0$.

**Paper argument.** A transposition of two coordinates preserves the property of having a zero coordinate, so both sides of each identity `symm12`, `symm13`, and `symm14` are zero when any coordinate is zero. When all four are positive, (S) gives the identity. If any coordinate is zero, doubling the first coordinate cannot remove that zero, and doubling zero stays zero, so both terms in the first-side cost are zero. If all four are positive, the first-side cost of $G$ is the side cost of $F$ in direction $0$, and (N) gives nonnegativity. The same split gives monotonicity from (M), and the sharp bound from (E). The doubled box of a positive-side box still has positive sides. This is a paper argument. It is **conjectured** until it is formalized or a reviewer accepts it.

**What the argument does not give.** If $F$ itself is negative on a box with a zero side, the first-side cost at a zero first side equals that value of $F$, because doubling zero does not change the box. Positive-side hypotheses do not constrain that face. `Hyp` can fail for $F$ while (N), (E), (M), and (S) hold. The theorems `frozen_recurrence` and `seed_all_widths` evaluate positive lengths once $t\ge 1$. For those conclusions it is enough to apply them to $G$ and transfer the values back to $F$ on positive boxes. The seed inequality is an input of `frozen_recurrence` (line 261), not a field of `Hyp`.

A formalization would need the definition of $G$, the six fields of `Hyp`, and the equality of costs on positive boxes. It would still have to receive (M) and (S) from somewhere. `native_costs` supplies (N) and (E) for `logBox`, in the form recorded above. It does not supply (M) or (S). The comment at `SeedAllWidths.lean:22–23` already says that the trace representation and the permutation symmetry of the Wilson partition function are paper lemmas and are not formalized in that file. This reading agrees with that comment.

## Evidence

No program was run. The comparisons of hashes are the SHA-256 of the present `SeedAllWidths.lean` and `CostGrowth.lean` against the first content line of `ledger/evidence/YM-R112/SeedAllWidths.check.txt` and `CostGrowth.check.txt`. They match. The axiom lines of those two transcripts, and of `ledger/evidence/YM-R56/lean-audit.txt` at the `native_costs` line, were read. The module lists in the YM-R11, YM-R21, YM-R28, and YM-R29 audit files were read. `formal/check.sh` lines 1–14 were read.

## Findings about existing notes

`notes/YM-F02-z2-end-to-end.md`, lines 7–9, matches `z2_gap` as read at `Z2.lean:299–308`, including the absence of any hypothesis outside $n\ge 1$ and the stated range of $\beta$. It does not mention `z2_gap_short`.

`notes/YM-R112-seed-area-law-all-sides.md`, in the paragraph that points to `native_costs`, says that declaration gives a nonnegative cost and the $29/50$ estimate on every axis with positive side, and that the note had not audited the file. The declaration also gives the $5/8$ bound at $3/16$, and its hypothesis is that the doubled side is positive, with other zero coordinates lifted by `natDims`. The note’s sentence about $29/50$ matches one conjunct.

`notes/YM-R69-tuned-volume-rows.md` iterates `native_costs` to a limit zero. The declaration is one step, as recorded under strength item 6.

## Not done, not checked

The modules named in the queue and not unfolded in the tables above: `BoundaryCovariance`, `BulkDiameter`, `Casimir`, `ColorObserver`, `DiskMoments`, `Influence`, `InfluenceFloor`, `Mesh`, `PhaseFilter`, `QuadratureGap`, `ReplicaSwap`, `SlabComparison`, `SmoothStar`, `TransverseSign`, `VacuumLimit`, `WeightApproximation`, and the rest of `Rectangle.lean` past `conditional_gap_of_boxes`. `formal/Audit/Export.lean` was not unfolded. The Lean files under `ledger/evidence/YM-O10/`, `YM-R54/`, `YM-R55/`, and `TwoDirection.lean` and `TwoDirectionAt.lean` were not unfolded, except for the imports needed to see that `Gauge` is not defined in the files opened. No source hash was computed for `ShortSide.lean`, `Z2.lean`, or `WilsonRecursion.lean`. No counter-model for monotonicity was finished. The bridge was not formalized.

## Questions for a reviewer

Is the zero extension the intended reading of the comment at `SeedAllWidths.lean:25–27`, or should `Hyp` be restated on positive integers only? Is `eigenvalues₀` in the Mathlib used by `spectrum_specSeq` decreasing, with index $0$ largest? Where is `Gauge` defined, and which element is the $SU(2)$ Wilson measure?

## Self-review

The Result names $n\ge 1$, nonnegativity, the $1/9$ estimate, the seed $\le 1/80$ in every direction, and the exponential bound on $r(k)$. Each of those is a hypothesis of `conditional_gap_short`. The $\mathbb Z_2$ window $1/(80\cdot 192\cdot n^4)$ is the one in `z2_gap_short`, and it was not replaced by the $1/7480$ window of `z2_gap`. The factor $40$ belongs to $1/80$; the factor $44$ belongs to $1/45$. They were not combined.

The bridge was tested against a zero first side: the cost collapses to the value of $F$, so a negative value is a counterexample to “`Hyp` follows from positive-side hypotheses alone.” The zero extension blocks that counterexample. The argument was also checked for a positive box: doubling stays inside the positive-side region, so (E) applies. Symmetry was not claimed for a box that the extension sends to zero unless both sides of the swap are zero.

The hash comparison uses the hash printed in the transcript and the hash of the file now in the tree. It does not re-run the kernel. A module record without a hash was not promoted to a hash match. `toy_false` was not treated as a theorem of the chain. The Wilson seed was not marked discharged.
