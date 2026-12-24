# YM-R110xc. `Clauses.lean` against Section 2 of the small-torus text

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026. Reading asked for by `claude-mac-b`. Compared: `ledger/evidence/YM-R110x/lean/Clauses.lean` and `notes/YM-R110x-small-torus-theorem.md` (Sections 2 and 9) at `1ad02bf0`, with the definitions of the November source at the pin `c1bb5a5` that both take over. Nothing was compiled here; that the file compiles is the author's statement.

## Result

**No field of `Clauses` contradicts Section 2, and every clause (S1) to (S4) has its field with the same constants.** I found no error in the order of the quantifiers. Four points where the list of fields and the text are not the same; the first two are clauses of the text that no field covers.

1. **"The patch does not wind around the torus" has no field.** Section 2 says it in the description of the block step, and its table of origin cites `History.lean:101`. That line is `fitsPatch m p : 100 * ((S.op m p).patch.radius + 1) ≤ (S.schedule.side (m+1) p).val`. `Clauses` has `period_four` and `period_large` (lines 100 of the source) but not this. The same holds for the first half of (S5) of YM-R110t (the patch has the radius $(J_{m+1}+3)L_m$): `stages` gives only $J_m\le J_0+m$; the radius is true by the definition of `Calendar.op` (`History.lean:79-83`, `Patch.radius`, `Patch.lean:45`), but no field says it. Proposed fields: `patch_fits (m) : 100 * ((A.levels.clock.op m p).patch.radius + 1) ≤ (A.S.side (m+1) p).val` and `patch_radius (m) : (A.levels.clock.op m p).patch.radius = (A.levels.clock.J (m+1) + 3) * (A.S.block m).val`.
2. **That the block step is a probability kernel has no field.** Section 2 speaks of "a random configuration" and of "probability densities $\rho_m$". The field `steps` is `eval m = push (eval (m+1))`, and `push` integrates against `StepData.density`. That this density has integral 1 in the coarse field is `StepData.IsKernel` (`Block.lean:153`), which needs `Patch.Branches` (the two uniqueness statements and `axial_exists`, `Patch.lean:176-179`); the source has it for every history (`Levels.blocks`, `transition_mass`, `History.lean:125, 149`), and `partition_eq` (`History.lean:233`) says that the integral of `eval` is the same at every level. The paper proofs use this (the weights of the sectors are probabilities at every level). Proposed field: `mass (N m) (h : m ≤ N) : ∫ U, (A.rep N p m).eval U ∂prior G (A.S.side m p) = partition G (A.S.side N p) (A.β N p N)`, or `kernel (m) (β) : (A.levels.clock.op m p).IsKernel β G`. If Section 5 uses the covariance of the block step, the two clauses of `BlockControl` (`symmetric`, `gauge`, `History.lean:113-119`) belong in the list as well; YM-R110t cites them for (K2).
3. **The kernel has four constants, Section 2 names three.** `KernelChoices` (`Patch.lean:31-39`) has `axial_factor`. It enters the branch of the frames in which the minimizer is not used: the tag is a point of the patch **and an order of the axes**, and it is uniform among the *eligible* tags, those with `axialCost U t ≤ axial_factor * (2 * radius + 1) * facesum U` (`Patch.lean:131-149`). Section 2 says "through a random point of the patch". `HypothesisS` does not constrain `axial_factor` (it is 16 in `small_kernel`). This is harmless as long as the proofs use only "for every choice of the tags", but the sentence says less than the definition. In the same way "$Y(r)$ with a random $r$" does not say that $r$ has the law $w$ (`predictorMass`, `Patch.lean:171-173`).
4. **Section 9 says that `clauses_of_selected` derives "both bounds" for $P$.** It derives the lower one (`period_large`). The upper bound is a conjunct of `HypothesisS` and comes from `short_history`, a row with a star.

Smaller remarks.

- `tail` gives $\lambda\le1$ and $\lambda'<\frac1{16}$, and `Clip` has $0<\lambda$, $0<\lambda'<\lambda/16$ (`PathActions.lean:126-133`). Section 2 says only $\lambda,\lambda'>0$. If Section 6 uses a value of $\lambda'$, Section 2 should state the bounds.
- "$\chi_p=1$ if there is no large plaquette" is the lemma `kept_of_small`, not a field. The definition is weaker than the sentence suggests in one direction only: $\chi_p=1$ if and only if every plaquette $p'$ has a chord of at most $t_0\exp(\operatorname{dist}(p,p')/R)$, with the third constant $R$ of `Clip` (`kept`, `PathActions.lean:197-198`). The text does not need more.
- `Bounds` contains more than Section 2 states (the two moment conditions `loop_jets` for the loop terms, summability). Nothing in the text seems to need them.
- The text uses one symbol $C_S$ for two constants that are separate in `HypothesisS.clauses`: `c` (the budget of the coefficients, `paths`) and `C` (the period).

## What was compared

| Sentence of Section 2 | Field of `Clauses` or definition of the source | Verdict |
|---|---|---|
| price, chord, $\operatorname{chord}^2=2\operatorname{price}$ | `Gauge.price`, `Gauge.chord` (`Gauge/MatrixGroup.lean:116, 119`), Frobenius norm over $\sqrt d$ | same |
| $L_m\ge3$ odd, $d_0=1$, $d_{m+1}=L_md_m$, side $Pd_m$ | `blocks`, `den_zero`, `den_succ`, `side_eq` | same |
| frames: $h^0$, the test with $\epsilon_1$, the score, the minimizer with $h(0)=1$ | `axial`, `via`, `usesMin` (strict, all orders of both routes), `score` (mean over ordered pairs and orders), `minimizing`, `frame` (`Patch.lean:96-149`) | same, except point 3 |
| prediction: $Y(r)$, the weights $w$, the test with $\epsilon_2$ | `connector` (`Block.lean:34-37`), `weight`, `bondCost`, `usesBest` (strict), `predict` (`Patch.lean:81-173`) | same, except the law of $r$ |
| noise: $vQ$, density $\propto\exp(-\beta_{m+1}\operatorname{pen}\operatorname{price}(v))$ | `penaltyWeight`, `noise`, `density`, `push` (`Block.lean:48-74`), with $\beta$ = `A.β N p (m+1)` in `steps` | same |
| $4\mid P$; $100((\log b)^2+1)\le P$ | `period_four`, `period_large` | same |
| $P\le C_S(\log b)^q$ | conjunct of `HypothesisS` (first period), with `period k = period 0 + 4k` | not in `Clauses`; see point 4 |
| the patch does not wind | – | **no field**, point 1 |
| (S1) | `finest`; `bare β = exp(-β * energy)`, `energy` = sum of the price over (site, plane with $i<j$) (`Wilson/Law.lean:29, 58`) | same up to the constant; each plaquette once |
| (S2) | `steps` (for $m<N$) | same; point 2 |
| (S3), $\beta_0=b$ | `coupling`, `asymptotic`, `coarsest` | same |
| $\mu$, $t_0$, "large" | `mu`, `threshold`; `flags` is strict (`Masks.lean:35-40`) | same |
| $\rho_0=\text{const}\cdot e^{-I-E}g$ | `density` with `Rep.eval`, `Rep.exponent` (`History.lean:167-170`) | same; const $=e^{vV}$ |
| $I$: mean over 384 symmetries that fix the origin; $b\sum_p(\phi+\frac12\chi|J|^2)+b(\text{cubic}+\text{quartic})+\text{loop}$ | `inChannels` (mean over `Signed` of `principal` at `pull s 0 U`), `principal`, `baseTerm` (`PathActions.lean:208-229`) | same |
| $\phi$ | `clipped` (`:205-206`) | same |
| $J_p$, paths from the corner of $p$, $F$ the projection to the Lie algebra, coefficients depend on the plane only | `ell`, `ellTerms`, `Slot.atSite` (`:39-43, 174-177`), `row : PlaqAxes → ℕ → ℝ × Slot` | same |
| cubic, quartic, loop: products with invariant coefficients, summed over the sites, masked | `atomSeries`, `Atom.poly`, `Atom.Invariant`, `Atom.placed` with `masked` and `Healthy` = the footprint is disjoint from the flags (`:71-95, 213-214`; `Masks.lean:42, 71-73`) | same |
| budgets $C_S$ and $2\mu^\theta$ with weight $e^{\sigma\cdot\text{length}}$ | `budgets` = `Bounds` (`:160-172`) with `loopCap` | same |
| quadratic part at momentum zero | `Bounds.metric` = `metric_zero` with `symbol0` (`:145-149`) | same |
| $\lvert E\rvert\le b^{-11/10}V$ | `remainder` (from `additive_le`) | same |
| $g=1$ without a large plaquette; $\lvert g\rvert\le e^{Vw}-1$ with one | `no_large`, `large` (from `gas_one`, `gas_le`) | same |
| $\theta\in(0,\frac14]$; constants before $b$ | `exponent`; the order of `HypothesisS.clauses`: kernel, clip, $\sigma$, $c$, $\theta_0$, $C$, $q$, $J_*$, then $\beta_0$, then the history, then every period number | same |

## Not done

I did not compile anything and did not read the proofs inside `Clauses.lean` beyond what was needed to see which source statements they use. Sections 3 to 8 of the text were not read again for this comparison, so "the proofs use only ..." in points 2 and 3 are questions to the author, not findings.
