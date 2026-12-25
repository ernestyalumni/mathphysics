# Sections 1–5, Grok, 24 December 2026

Read-only. No simulation. Propositions 8 and 10 were used only as stated. YM-R110xs, the November Lean files, and YM-R110t were not opened.

## 1. Formula (1), positivity, C, quantifiers — CORRECT

`a_0 = (1/2) tr` is real on SU(2). The cut of links leaving `x_2 = 0` in direction 2 meets a plaquette in zero links or in two. Changing both signs does nothing, so `C` commutes with `T`. Because `C` commutes with `T` and `P_e^2 = P_e`,

`Tr(P_e T)^{L_1} = Tr(P_e T^{L_1}) = (1/2)(Z_a + (-1)^e Z_b)`.

That is (1). The weight `e^{β a_0}` has positive SU(2) character coefficients, so the temporal kernel `K` is nonnegative and `T = W^{1/2} K W^{1/2}` is nonnegative. On a finite slice it is trace class.

The quantifiers match Hypothesis (S). `C_S` and `q` are fixed first. Arbitrarily large `b` come from (S). For each such `b` there is one `P` in the range (2). For every `N` there are `d_N ≥ 3^N` and `β_N ≥ b + 13 log d_N`. The gap is then claimed for both flux sectors and every `L_2 ≥ 6ℓ`.

## 2. Hypothesis (S) and the slope — CORRECT, with one GAP

No two clauses contradict each other for this group.

The one-loop coefficient of SU(2) is `β_0 = 11/(24π²)`. Then `d(1/g²)/d log μ = 2β_0 = 11/(12π²)`. The Wilson coupling in the normalization `exp(β_W ∑ a_0)` is `β_W = 4/g²`, so

`dβ_W / d log(1/a) = 11/(3π²)`.

The action of `G` is `β` times the average of the 36 prices, so each copy has `β_W = β/36`. Thus `s_G = 36 · 11/(3π²)`, and `β_W / log d_N → 11/(3π²)`. The number 13 in the theorem is legal: `s_G - 1/16 > 13.31`.

`chord² = 2 price` holds for every unitary matrix, because `‖g-1‖_{HS}^2 = 2d - 2 Re tr g`.

GAP. The zero-momentum clause `λ δ_{ij} + ∑_k c_i^{(k)} c_j^{(k)} = δ_{ij}` does not say whether `i, j` run over one copy or over the 108-dimensional Lie algebra. For 36 decoupled copies the quadratic form is block diagonal. The clause is consistent with that reading and is not proved from it here. (S) itself is assumed. These sections do not prove that the November block step exists for a non-simple group.

## 3. Lemma 2 and Proposition 3 — CORRECT

Let `∑ x_i = 1` and `∑ x_i² = e^{-p}`. Then `e^{-p} ≤ x_1`, so `x_1 ≥ e^{-p}`. With `δ = 1 - x_1`,

`e^{-p} ≤ (1-δ)² + δ²`.

On the branch `δ ≤ 1/2` this is `δ ≤ δ_*(p)`, where

`δ_*(p) = (1/2)(1 - √(2e^{-p} - 1))`.

For every `p ≤ 1/9`, `δ_*(p)/p ≤ 0.50113 < 0.502`. So `δ ≤ 0.502 p`. Then

`s = δ/(1-δ) ≤ 0.5317 p ≤ 0.54 p`

at the endpoint `p = 1/9`, and the ratio is smaller for smaller `p`. Also

`1 - y_1 ≤ δ² e^p ≤ 0.2817 p² ≤ 0.282 p²`,

and `-2 log y_1 ≤ 0.565 p² ≤ 0.58 p²`.

The identity of Proposition 3 is an algebraic cancellation:

`2 p_1(n,2n) - 2 p_2(n,2n) + p_2(2n,2n) = 2F(n,4n) - F(2n,4n)`.

Symmetry gives `p_2(2n,n) = κ`. For `κ ≤ 1/19`,

`p_1(n,4n) ≤ 2κ + 0.58 κ² ≤ 2.0306 κ < 1/9`,

and `0.58 (2.031 κ)² ≤ 2.393 κ² < (12/5) κ²`. The recursion `κ_{i+1} ≤ (12/5) κ_i²` preserves `κ_i ≤ (5/12) Q^{2^i}` with `Q = (12/5)κ`, because `(12/5) · (5/12)² = 5/12` after the square. For `2M ≤ y ≤ 4M`,

`p_1(M,y) ≤ 2 κ_i + 2 (0.54 κ_i)² ≤ 2.031 κ_i`.

Hence `(λ_2/λ_1)^M ≤ Q^{2^i}`. Since `M = 2^i n` and `n = 3ℓ`,

`log(λ_1/λ_2) ≥ -log(Q)/(3ℓ)`.

At `κ ≤ 0.007`, `Q < 0.017` and `-log(0.017)/3 > 1.358 > 1.3`. The passage from `M` to every `y ≥ 2n` is the comparison `γ ≥ 0` and `s(y;M) ≤ s(2M;M)`.

## 4. The group and Proposition 4 — CORRECT

`S` has order 6. `T^6 = q_2` is not in `SU(2)^{36}`, and `T^{12} = 1`, so the class of `T` has order 12. The classes of `q_1, q_3, q_4` have order 2. The stated commutators are signs in the copies, hence lie in `G_0`, so `Γ` is abelian of order `6 · 12 · 2^3 = 576`, provided those orders have no further relation. No such relation is visible: `q_1` is not a power of `T`, and `S` moves the other index.

Outside `G_0` the operator either permutes the copies with no fixed copy or acts as a nontrivial matrix `q` of trace zero. Thus the full trace vanishes, `price = 1` and `chord = √2`. On `G_0`,

`tr(u) = 4 ∑_c tr(u_c)`, `d = 288`,

so `(1/d) tr(u) = (1/36) ∑_c a_0(u_c)`, and `price = (1/36) ∑_c (1 - a_0(u_c))`. The Wilson weight at coupling `β` is 36 copies at `β_W = β/36`.

The three covers have the stated sizes: `(S,T)` connects all of `ℤ_6²`; `S^2` has two components. The sign in plane `(3,4)` is the commutator of `q_3` and `q_4`, which is `-1`. In plane `(1,2)` the cover holonomies are `S^6 = 1` and `T^6 = q_2` in the first two cases, commutator `+1`. In the third case they are `q_1` and `q_2`, which anticommute. Three odd stacks in one plane are one stack. The remaining four planes pair a translation with a `q` that acts equally on every copy, or `q_2` with `q_3` or `q_4` on separate tensor factors. Those commutators are `+1`. The volumes agree, so the constant `c` is the same in all three identities.

## 5. Lemmas 5 and 6, Lemma 7, Proposition 8 — CORRECT

For `X ≥ 0`, `(Tr X)^2 ≥ Tr(X^2)`. With the same slice length `6ℓ`, `A_{1-e}(D) ≤ A_{1-e}(B)^2`. From `k = 2 log Z_a(B) - log Z_a(D) - log 2`,

`Z_a(D) = (1/2) Z_a(B)^2 e^{-k}`.

With `τ = (-1)^e` and `r = Z_b(B)/Z_a(B)`,

`A_e(B) = (1/2) Z_a(B)(1+τ r)`, `A_{1-e}(B) = (1/2) Z_a(B)(1-τ r)`.

Subtracting gives Lemma 5. Formula (4) is the same comparison of the three integrals in Proposition 4: the ratio of the `B` sector to the `D` sector is `2e^k`, and the ratio of the twisted `B` sector to the untwisted one is `r^2`.

Lemma 6 uses the untwisted theory of `G`. Reflections through sites in the plaquette plane, and through midpoints in the other two directions, preserve a lattice of even side. The event is invariant. The chessboard estimate raises one plaquette to all `ℓ^4` plaquettes of that orientation. Outside `G_0` the action is at least `β ℓ^4`. The ball of chord `β^{-1/2}` in a group of dimension 108 has Haar volume at least `C^{-1} β^{-54}` per link. Four directions and `ℓ^4` sites produce `β^{-216}` after the `ℓ^4`-th root. Summing orientations gives the factor `ℓ^4`.

In Lemma 7 the score of a minimizer is at most `ε_1^2/2`. The exceptional set has density `m ≤ ε_1^2/2 ≤ 1/50`. Then

`4 + 1/(1-m)^2 ≤ 5.041 ≤ 5.05`, `5.05 ε_1^2 ≤ 0.202 ≤ 0.21`,

and `1 - 0.21 = 0.79`. Replacing the exceptional set by the value at one good point lowers the score, so the component is constant and equals 1 at the center. A minimizer `Q` with mean price below 1 cannot leave that component.

Proposition 8 sums the two bad events. The plaquette event contributes at most `C P^4 b^{216} e^{-b}` once `d_N^{4-s} (1 + (s/b) log d_N)^{216} ≤ 1`, using `s > 13` and `x^{216} e^{-x}` decreasing for `x ≥ 216`. The noise event contributes at most `C P^4 b^{54} e^{-3b}`. For `K` copies, `e^{-β_N}` decays like `d_N^{-0.371 K}`. Against `d_N^4` one needs `K ≥ 11`. Thirty-six copies are more than enough.

## What was not inspected

The November files named in the table of Section 2, the upper bound `L_m ≥ 65537`, and the continuum note YM-R110t. Sections 6 to 8 were not read. The existence of the block step for this non-simple `G` is Hypothesis (S), not a theorem of these sections.
