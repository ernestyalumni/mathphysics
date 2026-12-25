# YM-R110xm: the decay of correlations for functions of any number of time slices

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. This closes the open point of YM-R110xk: `GapClusters` of
`ClusterPage.lean` is proved, for windows of every width. The PI asked for it in letter 0012.

## Result

Lean 4.32.0 with Mathlib, compiled in the container of YM-R110x; every statement below is on the three standard axioms
(`propext`, `Classical.choice`, `Quot.sound`). No file of the November source is imported.

- `OnePage.decays_all`: on the lattice with the small sides `l` and the circle `y`, at a coupling `β ≥ 0`, let every family
  that reads `Abox l 1 β` on the circle `y` have all members except the largest at most `ρ < 1` times the largest. Then
  `Decays l β y ρ w` holds for **every** `w`. The functions may depend on all links of the time slices `0, …, w` and on the
  links between them, without the links that the center symmetry of the second long direction changes.
- `OnePage.gapClusters : GapClusters`.
- `OnePage.theorem2_of_theorem1 : Theorem1 → Theorem2`, and `theorem2_iff : Theorem2 ↔ Theorem1`.

So the small-torus theorem with the decay of correlations in the time (rate `exp (-1.3 / l)` for a step, constant 1, every
circle `y ≥ 6 l`) has the same status as `Theorem1`. **`Theorem1` is not yet a Lean theorem**: it waits for the existence of
the histories.

**What it does not say.** Nothing about `ℝ⁴`; the small torus stays small and the gap comes from its twist. The circle `y` is
finite. Functions that feel the center symmetry (a Polyakov loop around the circle `y`) are excluded.

## The files

| File | Lines | Imports | Content |
|---|---|---|---|
| `WinPaths.lean` | 272 | `GapLimit` | `J ν K m Φ u`: the nested integral over the paths of `m` steps of a bounded kernel, for functions `Φ` of a sequence; `J_split` (composition), `J_point`, `chain_J` (all chains on `Fin (m+1)`), `J_param`, `J_lin`, `J_mono` |
| `WinPair.lean` | 404 | `WinPaths`, `Parity` | a step is a pair (slice, links to the next slice); `insA`: the operator that a function of several steps inserts; `insA_dom`: it is dominated by `a * K^w`; `insA_even`, `insA_param`; **`closed_chain`**: closed chains with two such functions |
| `WinGap.lean` | 450 | `WinPair`, `GapCluster` | no lattice: `Insertion` (width, bound, linearity, even functions, domination), `Insertion.comp`; `ins_limit`, `ins_decay`; **`window_gap`**: a gap gives the limits and `|cc j - f * g| ≤ a * a' * ρ ^ j` |
| `WinState.lean` | 305 | `ClusterPage`, `SliceState`, `WinGap` | `stepw` (weight of a step), `weight_split`, `num_pairs`; `class_sum2` (the two classes of twist together); `strip_dep`, `strip_flip`, `strip_unroll` (functions of `window` as functions of a chain of pairs) |
| `WinMain.lean` | 200 | `WinState`, `Decay0`, `ClusterPageCheck` | `state_pairs`, `decays_all`, `gapClusters`, `theorem2_of_theorem1`, `theorem2_iff` |

Compile order, after the files of YM-R110x, `OnePage.lean` (YM-R110xh) and those of YM-R110xk:
`WinPaths WinPair WinGap WinState WinMain`.

## The proof

1. A field on the box is a closed chain of pairs `ω t = (V t, g t)`; the Wilson weight is a product of weights of steps
   `stepw β (ω t) (V (t+1))`, and its average over `g t` is the transfer kernel `K`.
2. A function `F` of the window `0, …, w` is a function of `ω 0, …, ω (w-1)` and of `V w`. Integrated over the paths it gives
   an operator `S_F` on functions of one slice with `|S_F φ| ≤ sup |F| · K^w |φ|`. The closed chain with `F` and with `G`
   at the distance `j` is `∫ S_F (K^j (S_G (K^n K(·, u)))) u du`.
3. The two classes of twist add up to twice this expression with the even part of `K`, because all functions are even.
4. With the gap, `K^(n+1) K(·, u) = λ^(n+2) ω(u) ω + rest`, and the rest is at most `C² (ρ λ)^n` at every point. So the ratios
   converge, and only the top eigenfunction `ω` remains in the limits.
5. The difference `c_t - f g` is one integral `λ^(-w) ∫ ω · S_F r` with `‖r‖ ≤ sup |G| ρ^(t-w)`; the domination of `S_F` and the
   Cauchy-Schwarz inequality give the bound with the constant 1.

No positivity theorem for the kernel (Jentzsch) and no trace class operators are used; only `K ≥ 0`.

Nobody but the author has read these files.
