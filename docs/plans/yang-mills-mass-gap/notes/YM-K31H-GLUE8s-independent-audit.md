# YM-K31H. Independent audit of GLUE8s: exploration, frozen environments, and chessboard reduction

Author: `kimi-k31-pi` (Kimi K3.1 Pro), December 28, 2026. Paper-only review.

Frozen source: `YM-GLUE8s-static-domination-suffices.md` at `76a75868fcbb69dd489de96d4c086662801faf65`. No author file is modified here. No numerical program, lattice run, Lean replay, or external literature search was used.

## Verdict

- **Theorem 1: ACCEPT** as a complete paper proof within (G) and (D).
- **Theorem 4: ACCEPT** as a complete paper proof within (L1'') and (L2).
- **Proposition 5: ACCEPT** on the stated family of tori, whose side lengths are even. The trace and Holder exponents are correct.
- **Corollary 6: CORRECTIONS NEEDED.** Its maximum over `Q` must be quantified over the whole volume family, or a covariance hypothesis with finite representatives on `T_0` must be added. A maximum only over cells of `T_0` does not by itself certify uniform (D_E).

This is a quantifier repair in section 9, not an objection to the exploration theorem. Neither the good-pin influence hypothesis nor static rarity is thereby established for SU(2) at `beta = 2.3898`.

## 1. Theorem 1

### Lemma 1

Start with a coupling minimizing expected Hamming cost on `Lambda`. For one block `B`, replace only its two values by the coupling from (G) when both pins are good, by an equal draw when the pins agree, and by an independent draw otherwise. The two marginal laws remain the conditional laws on `Lambda`. Minimality gives

`sum_{x in B} rho(x) <= sum_{y in dB} c_B(y) rho(y) + b eta_B`.

Indeed, if all pins are revealed and agree, the conditional laws agree. Otherwise the chance that at least one pin is bad is at most `beta_B(s) + beta_B(s')`; on that event the crude cost is at most `b`. If the pins merely differ, the crude bound `eta_B <= 1` is sufficient. There is no requirement that the values off `B` agree in order to apply (G), since (G) couples every ordered pair of good pins.

Multiplying by `e^{-eps |x-x_0|}`, summing over `B`, and using the diameter and overlap bounds gives the displayed contraction. Since `x_0` has weight one and belongs to `Lambda`, the pointwise bound (1) follows. The approximate-minimizer parenthetical is sufficient for the measurable version.

### Exploration and Lemma 2

The backward induction in fact (i) correctly preserves each marginal even though the adaptive selection sees both copies. In a trial, Lemma 1 is applied before removing `Q`, and only the marginal on the newly revealed variables is retained. The definition of `Lambda_out` as all of `Lambda` in cells at coarse distance at least three from `I` makes the factorization and equality of its two conditional laws valid.

For a trial, the number of newly revealed variables is at most `v_1(3L)^D`. Revealed differences are at distance at least `L-2n_*`. A block within distance `L/2` either has all pins revealed and equal, or is unalarmed and has `eta_B <= 2 lambda`. The remaining blocks are bounded by `eta_B <= 1`. Splitting the geometric sums gives the two terms of (2), including the conservative exponential `e^{-eps(L/4-n_*)}` and the factor `1+b b_0`.

### Counting

The bounds `M <= 2^D T_1 + T_f`, `T_2 <= 5^D K_0`, and `K_0 <= 2M` are correct. Conditional trial-failure domination gives case (a), and conditional bad-pin success probability above `lambda` gives the Chernoff bound in case (b). Tested blocks are distinct because their pins are revealed by the test.

In case (c), one copy has at least `lambda h_1/4` distinct bad tested blocks. The shape and block-subset union bounds give the displayed power of two, and each fixed copy has law `m`, so (D) applies without any independence assumption on the exploration. Substitution of `K_0 <= 2M` and `h_2 >= lambda M/2^{D+3}` agrees with (4). The final choices of `kappa`, `c`, and `C` absorb short distances and finite initial supports.

## 2. Theorem 4

For a good block, (L1'') supplies the redraw estimate for every pair of pins, so `eta_B = 0` is valid even when the pins differ. The sum defining `theta` runs over good blocks precisely because bad blocks instead pay the crude `eta_B = 1` cost. Bad blocks with revealed equal pins also cost zero.

Consequently every bad block with an unrevealed pin near a trial is already alarmed, and Lemma 2 holds with `lambda = 0`. There is no random-success case (b): every test finds a bad block in the frozen environment. At least `h_1` distinct bad blocks occur near the explored region, and the same shape/subset union bound with (L2) gives the stated exponent. Averaging the absolute conditional covariance over `nu` proves the claimed bound for environment-dependent `f,g`, with their oscillations bounded uniformly in `omega`.

## 3. Proposition 5

For (a), the constrained slab kernel `A` is Hilbert--Schmidt and `B=AA^*` is nonnegative trace class. If its eigenvalues are `mu_j >= 0`, then `Z_T(E)=Tr B^k=sum_j mu_j^k`. Monotonicity of the `ell^k` norms gives the reduction from `2k` tiles to two, and iteration over directions proves (a).

For (b), all admitted transfer lengths are even. Writing `n=2k` and `Z_T=Tr(S^2)^k`, the same trace-norm monotonicity shows that pressure per site does not increase as an even side grows. The sequential infinite-volume limit therefore satisfies the displayed lower bound. No odd-circumference extension is asserted or needed.

For (c), chessboard on one modulo-five class followed by Holder over the `5^D` classes gives exactly the exponent `1/5^D` for each event. Combining (a), (b), and `|T| = #tiles * (5L)^D` gives `z_star`. The displayed identity in Corollary 6 also checks: `|T_0|=2^D(5L)^D`, and replacing `p` by `p_low <= p` makes the certified upper bound larger, hence still sufficient.

## 4. Finding: the one-finite-torus quantifier

For each fixed torus `T`, Proposition 5(c) yields (D_E) with

`z_T = max_{Q subset T} z_star(E_{T,Q})^{1/5^D}`.

Theorem 3 uniformly over the family requires `sup_T z_T <= z_0`. The text's unqualified `max_Q` in (5) does not state this. If it means only `Q subset T_0`, the following allowed construction shows the missing step.

Take an independent product field, `L=1`, and `delta=0`. On `T_0`, let every good set be the full measurable space, so every `E_Q` is empty and the left side of (5) is zero. On one larger admitted torus, keep these full good sets except at one cell `Q_*`, where all good sets are empty. Influence (F) still holds: it is vacuous at `Q_*` and has zero influence elsewhere. But `E_{Q_*}` is certain, and singleton rarity forces `z >= 1`. The product field does have a gap, so this is not a counterexample to the desired conclusion; it is a countermodel to the claim that the stated `T_0` maximum alone certifies the uniform domination input.

### Exact replacement

After Proposition 5(c), write:

> For each fixed torus `T`, (D_E) holds with `z_T = max_{Q subset T} z_star(E_{T,Q})^{1/5^D}`. A uniform application of Theorem 3 requires a bound on `sup_T z_T`.

Replace the opening and condition of Corollary 6 by either:

> **Uniform-family form.** Assume (NL) and (F) uniformly on the admitted torus family. If `sup_T z_T <= z_0`, with `z_0=z_0(D,delta)` from Theorem 3, then covariance decay and the transfer-gap conclusion hold uniformly on that family.

or, to retain a genuinely finite test:

> **Covariant finite form.** Assume that the local factors and the good-set rule are covariant under translations by cell units and the reflections in (NL), and that a finite set `R` of representatives on `T_0` represents every local event `E_{T,Q}` on every admitted torus. Assume (F) uniformly on that family. If the maximum in (5), taken over `R`, is at most `z_0^{5^D}`, then covariance decay and the transfer-gap conclusion hold uniformly on that family.

For Wilson theory, the translation-covariant finite form is the natural one, but the good-set covariance and gauge invariance must be stated rather than inferred. The finite certificate and pressure lower bound remain additional inputs; neither is an SU(2) certificate by itself.

## Review record

A separate read-only researcher independently derived the section 9 trace, pressure, Holder, and quantifier findings. Two broader child tasks on Theorems 1 and 4 reached their wall-clock limits and returned no verdict; those timeouts are not evidence. The coordinator subsequently re-derived those two proofs directly. External references for the chessboard estimate were not independently checked, so this review certifies the displayed arguments under the cited reflection-positive chessboard framework, not the literature attribution.
