# Sections 6–8, Grok, 24 December 2026

Read-only. The November source, YM-R110t, and YM-R110xs were not opened. Sections 3 to 5 were used only through the facts named in the prompt.

## 1. Lemma 9 (i) — CORRECT on the final bounds; GAP on the stacks

`δ² = Σ |1 - ε_p U_p|² = 2 S_z`, because `|1-u|² = 2(1-a_0)` on SU(2). A surface of `n` distinct plaquettes moves a holonomy by at most `√n δ`. For `Λ ≥ 2`,

`√(3Λ) ≤ 1.23 Λ`, `√(3Λ² + 3Λ) ≤ 2.13 Λ`.

So the sentences `|U-1| ≤ 1.23 Λ δ` and `|U-Ω_μ| ≤ 2.13 Λ δ` follow from the stated plaquette counts. The commutator of the two axis holonomies differs from the plane sign by at most `η = Λ δ` if its surface has at most `Λ²` plaquettes.

For `η ≤ 1/2` and a minus sign in plane `(3,4)`, `|ω_3 × ω_4| ≥ 0.968`, which they lower by `.96`. Then `|Ω_3-e_1|` and `|Ω_4-e_2|` are at most `.51 η`. The bound `|ω_μ × e_1| ≤ .52 η` follows. The step to `.67 η` for `e_2` was not recovered; the crude estimate is `1.01 η`. Either number gives `|ω_μ| = O(η)` and

`S_b > 1/(8Λ²)`, `S_a ≥ Δ²/(32Λ²)`,

because `Δ ≤ 2` and, in class b, `|ω_1||ω_2|` stays below the lower bound `.96` whenever `η ≤ 1/2`. The final `32` and `8` do not depend on the unrecovered `.67`.

GAP. The text says the stacks are not met. It does not exhibit the surface. If a stack is crossed, `ε_p` changes the target sign. That sentence has to be replaced by an explicit surface, or by a count of how the twist signs enter `δ²`.

## 2. Lemma 9 (ii) — CORRECT

On the tree, both flat fields are `1`, so `|τ_x - τ_{x+μ}| ≤ δ`. The tree path has length at most `4Λ`, hence `|τ_x - τ_0| ≤ 4Λ δ`. The hypothesis `Λ δ < 2` separates the signs `±1`, which are distance `2` apart. For directions `3` and `4`, `2|e_j × ω| ≤ Λ δ` and `|ω × e_1|² + |ω × e_2|² ≥ |ω|²` give `|ω| ≤ Λ δ/√2`, so `|t ∓ 1| ≤ Λ δ`. Adding the tree estimate gives `|τ_x ∓ 1| ≤ 5Λ δ`.

## 3. Formula (7) — CORRECT

`Ψ` is bounded and gauge invariant. `A` is gauge invariant because it sums the four flat fields and integrates Haar measure on the gauge group. The substitution `U ↦ U^{τ^{-1}}` moves each gauge transformation onto the field. The four fields are the two signs in directions `1` and `2`, with `e_1` and `e_2` fixed in directions `3` and `4`. A lower bound for `A` on the support of a nonnegative `Ψ` upper-bounds `∫ Ψ`, and an upper bound for `A` lower-bounds it.

## 4. Proposition 10 — CORRECT, with one GAP

(i) One large plaquette has chord at least `t_0 = μ b^{-1/2}`, so the term `b φ` is at least `b λ' t_0² = λ' μ²`. Thus `I ≥ λ' μ²` on that set. `|E| ≤ b^{-11/10} V` and `V w` both tend to `0`.

(ii) `Σ chord² = S_z/18`, because `chord² = 2 price` and `price` averages 36 copies. At most `6V` plaquettes of chord `t_0` give `S_z ≤ 108 V t_0²`.

(iii) For the cover, `Λ = 6P`, so Lemma 9 gives `S_b ≥ 1/(288 P²)`. This exceeds the bound in (ii) for large `b`. Class b survives only through large plaquettes.

(iv) `S ≤ 108 V t_0²` and `Δ² ≤ 32 Λ² S` give `Δ ≤ 360 P³ t_0` after rounding `√(32 · 108) · 6 < 360`. The factor `2` in `A ≥ 2 c_0^{|X|} O_X` is the pair `±τ`. The field measure contributes `c_0^{4|X|}` and the gauge measure `c_0^{|X|}`, so the ratio is `c_0^{3|X|}`. Four flat fields over that denominator produce the `2` in `𝒢_X = 2 c_0^{3|X|} T_X/O_X`. The same `2` is removed by the `-log 2` in `k_M`. The terms in (5) are `|E|`, the loop and cubic size `V μ^θ t_0²`, the cubic remainder `b V r_1³`, and the Gaussian tail. No further term is required for the limit. The leading piece is `C P^{22} μ³ b^{-1/2}`:

`r_1 ∼ P³ · P³ t_0`, `b V r_1³ ∼ b P^4 (P^6 t_0)³ = P^{22} μ³ b^{-1/2}`.

Since `P` is a power of `log b` and `μ = exp((log log b)²)` grows slower than every positive power of `b`, (5) tends to `0`.

GAP. The pointwise bound `|ξ_0| ≤ (Λ/2) |w|` for the solution of `D^* D ξ_0 = D^* w` is stated and not proved. The norm bound `D^* D ≥ 4/Λ²` is not by itself a pointwise bound.

(v) The ratio of Gaussians in `9|X|` variables, with `|X| = 36 P^4` on the cover, is `exp(-162 P^4 log b)` up to constants fixed before `b`. With the smallest `P` allowed by (2), this exponent drops below `μ²` at `log b = 573`, below `μ²/16` at `677`, and below `μ²/32` at `705`. The printed thresholds `570`, `676`, and `704` are these crossings, to the stated accuracy of “about”. At `676` itself the ratio to `μ²/16` is still `1.005`, so the inequality is true just above that value, as the word “about” says. The corresponding `b` is about `10^{294}`, next to the printed `10^{293}`.

## 5. Lemma 11 — CORRECT

At a flat field of class a the three colors decouple, and each is antiperiodic in direction `3` or `4` or both. The momenta on `D` therefore satisfy `(m_3, m_4)` not both even, and the momenta on `B` are the even `k_1` subset. For `M = 1`, `F = w²`. The products over even and odd `k_1` are `2 cosh(nω) - 2` and `2 cosh(nω) + 2` with `n = 3ℓ`. Their ratio contributes

`2 log (1 + e^{-nω})/(1 - e^{-nω})`

to (6), because `(cosh u + 1)/(cosh u - 1) = [(1+e^{-u})/(1-e^{-u})]²`. As `ℓ → ∞`, `nω → 3|x|`. The resulting sum was computed by truncation at box size `40`:

`κ_∞ = 0.0033628`.

The printed value `.0033628` matches. The identity `Σ (-1)^{k_1} f = -2^{-9} Σ (-1)^{k_1} Δ^9 f` is the nine-fold iteration of `Σ (-1)^k Δf = -2 Σ (-1)^k f`. On the disc `|z| ≤ c √w`, Cauchy's estimate gives the factor `(h/√w)^9`. The bound `√w ≥ (2/π)|p|` on `[−π,π]^4` follows from `|sin θ| ≥ (2/π)|θ|`. The sum `Σ |ℓ p|^{-8}` converges in four dimensions, so the correction is `O(1/ℓ)`.

The disc radius `c > 0` exists because `M(0) = 1` and `w` vanishes quadratically. The text asserts `|d|² ≤ C w` and `|w(p_1+z)| ≥ w/2` without computing `c`. That existence is enough for `O(1/ℓ)`.

## 6. Section 8 — CORRECT

Proposition 8’s error `C P^4 b^{216} e^{-b}` is negligible against `P_0(h) ≥ exp(-C P^4 log b)` once `log b` is past the thresholds above. Proposition 10 and Lemma 11 give

`k = κ_∞ + o(1)`, `r → 0`.

Lemma 5 then gives, for both signs `τ = ±1`,

`κ^{(e)} ≤ -log(2 e^{-κ_∞} - 1) + o(1) = 0.006737 + o(1)`.

Thus `κ^{(e)} ≤ 0.007` for all large `b` and every `N`. Proposition 3, already checked, turns `0.007` into a gap of at least `1.3/ℓ`: `(12/5)·0.007 = 0.0168 < 0.017` and `-log(0.017)/3 > 1.358`. The limit for `β_W = β_N/36` is (S3).

## What was not inspected

Hypothesis (S) is an input. The November Lean files, the bound `L_m ≥ 65537`, and the continuum subsequence in YM-R110t were not read. The existence of a positive analyticity radius `c` was used, not given a numerical value.
