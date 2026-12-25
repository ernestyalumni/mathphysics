# YM-R110xz: from the histories to the gap for the group with one pair of signs per copy

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. The note is `notes/YM-R110xz-pair-gap.md`.

**Status: written, not compiled.** No file of this folder has been compiled. The text below says what the files are meant to prove. Nothing
here may be cited as proved in Lean before the files have compiled with the three standard axioms (`propext`, `Classical.choice`,
`Quot.sound`). Names and signatures were checked by reading the sources and with a word index of the compiled files, and
the ported proofs were compared line by line with their compiled originals. The new parts have no original and were only read again:
`PairHypothesis`, `PairJoin`, `quo_pow`, `quo_ratio`, `num_BK`, `ratio_pow`, `prod_oneb`, `Theorem1S`.

`C` is a finite abelian group that numbers the copies of SU(2), `K = card C`, and `pairGroup C` is the group of YM-R110xy. The theorems about
boxes are for `C = ZMod m₀ × ZMod m₁` with `m₀ = 6 q₀`, `m₁ = 6 q₁`, so `K = 36 q₀ q₁`. The use is `q₀ = q₁ = 2`, `K = 144`.

## The main statements

```lean
theorem pair_history (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C] : HypothesisS (pairGroup C)

theorem coarse_every (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C] (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ)
    (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup C)) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar → ∀ N : ℕ,
      ∀ (J : Type) [Fintype J] [DecidableEq J] (k : Fin 4 → ℕ) [∀ i, NeZero (k i)] (δ : C ≃ J × (∀ i, ZMod (k i))) (tr : Axis → C),
        C1 δ tr → C3 δ → 14 * ((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(A.levels.clock.bar / 2)) ≤
          P (comp C) A N p 0 {cov δ tr fun _ => 0} / 10 ^ 8

theorem pair_finest (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
      ∀ (N l : ℕ) [NeZero l], l = (A.S.side N p).val →
        Z (bx (3*l) (6*l) l) false (A.β N p N / (m₀ * m₁)) ^ 2 ≤
            2 * Real.exp (41/10000) * Z (bx (6*l) (6*l) l) false (A.β N p N / (m₀ * m₁)) ∧
          Z (bx (3*l) (6*l) l) true (A.β N p N / (m₀ * m₁)) ≤ Z (bx (3*l) (6*l) l) false (A.β N p N / (m₀ * m₁)) / 1000

theorem theorem1_pairs (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (hS : HypothesisS (pairGroup (ZMod m₀ × ZMod m₁))) :
    Theorem1K (m₀ * m₁)
```

`pair_core` (`PairLaplace.lean`) has the weights of the sectors on the coarsest lattice for every cover `(δ, tr)` with `C1`, `C3`. For a density
with the properties `Weak`:

- all components in class a: `2^(card P) e^(E - 30 η) UK ≤ WW ≤ 2^(card P) e^(E + 12 η) UK + XK`, with
  `UK = c0^(3 K n⁴) · gint TT / gint GG` at the coupling `b / (2 K)`;
- the rough lower bound `e^(E - bigK) ≤ WW` and `XK ≤ WW / 10⁹`, **also for the trivial cover** (every copy is a component);
- one component in class b: `WW ≤ XK`, the part with large plaquettes.

`pair_rect` has the two rectangular covers: `W_B ≤ (2 e^.00405)^(q₀ q₁) W_D` and `W_b ≤ W_D / 10⁹`, where in `W_b` ONE of the `2 q₀ q₁` boxes
`(3n, 6n)` has class b.

`Theorem1K K` is `Theorem1box` of YM-R110xn with `K` in place of 36 (`theorem1K_36`: the same statement for `K = 36`). `Theorem1S K` is
sharper in one clause: `b / K + (13/36) log (d N) ≤ β N` in place of `(b + 13 log (d N)) / K ≤ β N`.

## The files

| File | Lines | Imports | Content | Status |
|---|---|---|---|---|
| `PairHypothesis.lean` | 29 | `HypothesisS`, `PairSlope` | **`pair_history`**, `pair_history_144`: hypothesis (S) for `pairGroup C` from the changed source | written, not compiled |
| `PairColor.lean` | 123 | `PairGroup`, `CopyCasimir`, `Color` | `iota`, `iota_norm`, `curv_Phi`, `adj_Phi`, `chord_Phi`: colors, curvature and chord of the group in terms of the copies | written, not compiled |
| `PairLift.lean` | 210 | `PairColor`, `PairCover`, `Lift` | `travel_cover`, `face_cover`, `ell_cover`: transports, plaquettes and rows on the covering boxes | written, not compiled |
| `PairLiftSum.lean` | 187 | `PairLift`, `LiftSum` | `box_small`, `gauge_cover`, `UV_integral`, `channels_near`: the integral over a sector and the averaged action on the boxes | written, not compiled |
| `PairDensity.lean` | 272 | `PairLiftSum`, `Density` | `Dens`, `dens_of`, `dens_le` for EVERY gauge group; `dens_near`, `flat_of_calm`, `no_calm_b` for `pairGroup C` | written, not compiled |
| `PairWeights.lean` | 225 | `PairDensity`, `Weights` | `WW_up`, `WW_low`, `WW_far`: the weight of a sector from both sides | written, not compiled |
| `PairNumbers.lean` | 357 | `Numbers` | `NumsK`, **`nums_evK`**: the errors are small at weak coupling, for any number `K` of copies | written, not compiled |
| `PairQuo.lean` | 162 | `PairRect`, `Laplace` | `quo_pow`: the Gaussian quotient factorizes over the components; `quo_low`; `quo_ratio`: `ratio_le` to the power `q₀ q₁` | written, not compiled |
| `PairLaplace.lean` | 368 | `PairQuo`, `PairWeights`, `PairNumbers` | `Weak`; **`pair_core`**, `pair_up`, `pair_low`, `pair_far`, `pair_rough`, `pair_small`; **`pair_rect`** | written, not compiled |
| `PairCoarse.lean` | 251 | `PairLaplace` | `KK_low`, `First`, `first_stage`, `weak_of`, **`coarse_every`**, **`coarse_pairs`**: the coarsest lattice of the histories | written, not compiled |
| `PairRatios.lean` | 230 | `PairCoarse`, `GapAll` | `ratio_pow`, `finest_step`, **`pair_finest`**, **`pair_gap`**: the finest lattice, for every depth | written, not compiled |
| `PairFinal.lean` | 149 | `PairRatios`, `InfiniteMain` | `Theorem1K`, `Theorem1S`, `pair_box`, `theorem1_sharp`, **`theorem1_pairs`** | written, not compiled |
| `PairJoin.lean` | 24 | `PairFinal`, `PairHypothesis` | `theorem1_all`, `theorem1_144 : Theorem1K 144`, without a hypothesis | written, not compiled |

Compile order, after the files of YM-R110x, YM-R110xh, YM-R110xn and YM-R110xy: first `PairHypothesis` alone, because the port has no use if it
fails; then `PairColor PairLift PairLiftSum PairDensity PairWeights PairNumbers PairQuo PairLaplace PairCoarse PairRatios PairFinal PairJoin`.

## What is not proved

- Everything in this folder is a text that still has to compile.
- `pair_history` and `theorem1_144` also need the changed November source to be built completely (`HypothesisS.lean`).
- The string tension of YM-R110xv is not here. `coarse_every` is the estimate for the trivial cover that its proof uses.
- Nothing is about `ℝ⁴`. The two small directions are a torus with a twist, and the gap comes from this twist.
