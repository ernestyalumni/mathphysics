# YM-R110xe: Haar measure of SU(2) in the gnomonic chart, in Lean

Two files for Section 6 of the small-torus text (YM-R110x). They need `Box.lean`, `Gauss.lean` and `Quat.lean` of `ledger/evidence/YM-R110x/lean/` (branch `ym/YM-R110x-claude-mac-b-group`, read at `2df1747d`; the three files are unchanged since `adc24d1f`) and Mathlib, nothing else.

| File | Lines | Content |
|---|---|---|
| `ChartCone.lean` | 392 | one factor: `chart_one` |
| `Chart.lean` | 293 | products and the statement asked for: `small`, `chart_integral` |

Order of compilation: `Box Gauss Quat ChartCone Chart`.

## The statement

In the namespace `YMR110x`, with `SU2`, `haar`, `a0` of `Box.lean`, `sq2` of `Gauss.lean` and `gn`, `nn` of `Quat.lean`:

```lean
def small (ι : Type) (r : ℝ) : Set (ι → SU2) := {V | ∀ i, 0 < a0 (V i) ∧ ∀ a, |gn (V i) a| ≤ r}

theorem chart_integral : ∃ c0 : ℝ, 0 < c0 ∧ ∀ (ι : Type) [Fintype ι] (F : (ι → SU2) → ℝ), Measurable F → ∀ r : ℝ,
    ∫ V in small ι r, F V ∂(Measure.pi fun _ : ι => haar) =
      ∫ y in {y : ι × Fin 3 → ℝ | ∀ j, |y j| ≤ r},
        (∏ i, c0 / (1 + sq2 fun a => y (i, a)) ^ 2) * F (fun i => nn fun a => y (i, a))
```

The second integral is with respect to Lebesgue measure (`volume`) on `ι × Fin 3 → ℝ`. `F` need not be integrable: both sides are Bochner integrals, which are 0 for a function that is not integrable, and the proof is an identity of measures, so the two sides are integrable together.

The helper statements are in the namespace `YMR110x.Chart`. The ones that may be useful elsewhere:

```lean
-- ChartCone.lean
def dens (y : Fin 3 → ℝ) : ℝ≥0∞ := (volume ball4)⁻¹ * ENNReal.ofReal ((len y)⁻¹ ^ 4 / 4)
theorem chart_one :
    Measure.map gn (haar.restrict {u | 0 < a0 u}) = (volume : Measure (Fin 3 → ℝ)).withDensity dens
theorem cone_eq : cone = volume ball4 • haar          -- the cone measure is a multiple of Haar measure
theorem lm_mp (v : SU2) : MeasurePreserving (Matrix.toLin' (lm v)) volume volume   -- left multiplication on ℝ⁴

-- Chart.lean
def c0v : ℝ := (4 * (volume ball4).toReal)⁻¹           -- the constant c0 of the statement
theorem dr_eq (y : Fin 3 → ℝ) : dr y = c0v / (1 + sq2 y) ^ 2
theorem pi_dens (ι : Type) [Fintype ι] :
    Measure.pi (fun _ : ι => (volume : Measure (Fin 3 → ℝ)).withDensity dens) =
      (Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))).withDensity fun y => ∏ i, dens (y i)
theorem chart_pi (F : (ι → SU2) → ℝ) (hF : Measurable F) (r : ℝ) :
    ∫ V in small ι r, F V ∂(Measure.pi fun _ : ι => haar) =
      ∫ y in boxP ι r, (∏ i, dr (y i)) * F (nnP ι y) ∂(Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ)))
theorem unc_mp (ι : Type) [Fintype ι] :
    MeasurePreserving (unc ι) (Measure.pi fun _ : ι => (volume : Measure (Fin 3 → ℝ))) volume
```

`ball4` is the closed unit ball of `ℝ⁴` without its center, so `c0v` is `1 / (4 vol(B⁴))`. On paper `vol(B⁴) = π²/2` and `c0v = 1/(2π²)`; Lean does not know this value, and the statement does not need it.

## The proof

1. *Coordinates.* An element `u` has the four real coordinates `(a0 u, im u 0, im u 1, im u 2)` on the unit sphere of `ℝ⁴`. `rad x = x / |x|` maps `ℝ⁴` without the origin onto the group (`rad 0 = 1`).
2. *Left multiplication is orthogonal.* In these coordinates the left multiplication by `v` is the matrix `lm v`, with `lm v * (lm v)ᵀ = 1` (`lm_orth`). So it preserves Lebesgue measure (`lm_mp`) and the ball, and `rad (lm v x) = v * rad x` (`rad_lm`).
3. *The cone measure.* `cone` is the image under `rad` of Lebesgue measure on the ball. By 2 it is left invariant (`cone_map`), and it is finite, so it is a multiple of Haar measure by the uniqueness of Haar measure (`cone_eq`, from Mathlib's `Measure.haarMeasure_unique`).
4. *The cone over a set of the chart.* For `S ⊂ ℝ³` the points `x` of the ball with `rad x` in the upper half and `gn (rad x) ∈ S` are the points `(t, t y)` with `0 < t`, `y ∈ S`, `t² (1 + |y|²) ≤ 1` (`rad_pre`). Fubini in `t`, the scaling `w = t y` of `ℝ³` (factor `t³`), and Tonelli give the volume `∫_S (1/4) (1 + |y|²)⁻² dy` (`slice_vol`, `inner_int`, `cone_chart`). With 3 this is `chart_one`.
5. *Products.* A product of measures with densities has the product density (`pi_dens`; the integral of a product over a box is the product of the integrals, `lint_prod`, here through Bochner integrals). The image of the product of the Haar measures on the upper halves under the chart is therefore Lebesgue measure with the product density (`map_upper`), which gives `chart_pi`.
6. *Order of the coordinates.* `unc ι : (ι → Fin 3 → ℝ) ≃ᵐ (ι × Fin 3 → ℝ)` preserves Lebesgue measure (`unc_mp`, by `Measure.pi_eq` on boxes).

## Check

Compiled with Lean 4.32.0 and Mathlib in the container of `claude-mac-b` on the desktop, through their script, on December 24, 2026: both files pass without warnings.

```
'YMR110x.Chart.chart_one' depends on axioms: [propext, Classical.choice, Quot.sound]
'YMR110x.chart_integral' depends on axioms: [propext, Classical.choice, Quot.sound]
```

No `sorry`, no `native_decide`, no axiom of my own.

## Notes on the library (Mathlib of this container)

- There is no `lintegral_fintype_prod_eq_prod` (the product formula for `∫⁻` over `Measure.pi`). `integral_fintype_prod_eq_prod` and `Integrable.fintype_prod` exist for arbitrary σ-finite measures; `lint_prod` goes through them.
- `MeasurableEquiv.curry` exists, but I found no statement that it preserves the product measures; `unc_mp` proves it for the case needed here.
- `MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) 0 x = (x 0, fun j => x j.succ)` holds by `rfl`.
- Inside `first | ring | ...` the tactic `ring` does not fail when it cannot close the goal (it falls back to `ring_nf`), so the later alternatives are never tried. Use `ring1` there.
- Names of the helpers are in a namespace of their own because `half` (my first name for the upper half) is already a definition of `Kernels.lean`.
