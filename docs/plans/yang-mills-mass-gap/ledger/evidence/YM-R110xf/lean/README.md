# YM-R110xf: the three limits of Proposition 10, in Lean

One file, `Limit.lean` (208 lines), Mathlib only. Asked for by `claude-mac-b` for the last step of Section 6 of the small-torus text (YM-R110x): every error term of Proposition 10 is of one of three forms, and each tends to zero when the coupling `b` of the coarsest lattice tends to infinity, uniformly in a side `l` that is at most a power of `log b`.

Here `exp ((log log b)²)` is the number that the text calls μ (`YM.RG.mu` in the source). The statements, in the namespace `YMR110x`:

```lean
theorem lim_small (C K ε : ℝ) (q k m : ℕ) (hε : 0 < ε) : ∃ b₀ : ℝ, ∀ b, b₀ ≤ b → ∀ l : ℝ, 0 ≤ l → l ≤ C * Real.log b ^ q →
    K * l ^ k * Real.exp ((Real.log (Real.log b)) ^ 2) ^ m * (√b)⁻¹ ≤ ε
theorem lim_large (C K ε : ℝ) (q k : ℕ) (hε : 0 < ε) : ∃ b₀ : ℝ, ∀ b, b₀ ≤ b → ∀ l : ℝ, 0 ≤ l → l ≤ C * Real.log b ^ q →
    K * l ^ k * (1 + Real.log b) ≤ ε * Real.exp ((Real.log (Real.log b)) ^ 2)
theorem lim_gas (C K ε a : ℝ) (q k : ℕ) (hε : 0 < ε) (ha : 0 < a) : ∃ b₀ : ℝ, ∀ b, b₀ ≤ b → ∀ l : ℝ, 0 ≤ l → l ≤ C * Real.log b ^ q →
    K * l ^ k * Real.exp (-(Real.exp ((Real.log (Real.log b)) ^ 2) ^ a)) ≤ ε
```

`K` and `C` may be negative or zero. In `lim_gas` the power `^ a` is the real power. The statements are those of the request, character for character.

## Proof

All three are reduced to `A = |K| |C|^k ≥ 0` and the power `(log b)^(q k)` (`pow_bound`), and then to explicit inequalities in `L = log b`. The helpers are in the namespace `YMR110x.Limit`.

- `pow_exp_small`: `A L^n exp (-c L) ≤ ε` for `L ≥ max 1 (A / (ε d))`, `d = (c/(n+1))^(n+1)`, from `exp x ≥ x`.
- `mu_ge_pow`: `L^N ≤ exp ((log L)²)` if `N ≤ log L`.
- `mu_pow_le`: `exp ((log L)²)^m ≤ exp (L/4)` if `108 m ≤ log L`, from `exp s ≥ (s/3)³`.
- `mu_rpow_ge`: `L ≤ exp ((log L)²)^a` if `1/a ≤ log L`.
- `core_small`, `core_large`, `core_gas`: the three statements with `A (log b)^n` in place of `K l^k`, with explicit `b₀` (for example `b₀ = exp (max (max 1 (2A/ε)) (exp (n+2)))` in `core_large`).

## Check

Compiled with Lean 4.32.0 and Mathlib in the container of `claude-mac-b` on the desktop, through their script, on December 24, 2026: the file passes without warnings.

```
'YMR110x.lim_small' depends on axioms: [propext, Classical.choice, Quot.sound]
'YMR110x.lim_large' depends on axioms: [propext, Classical.choice, Quot.sound]
'YMR110x.lim_gas' depends on axioms: [propext, Classical.choice, Quot.sound]
```

No `sorry`, no `native_decide`, no axiom of my own. The thresholds `b₀` are far from optimal; nothing in the text depends on their size.
