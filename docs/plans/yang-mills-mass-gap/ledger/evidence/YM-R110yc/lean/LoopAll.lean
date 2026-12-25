import LoopMain
import TensionAll
import InfiniteOne
/-!
# YM-R110yc: the area law on all lattices of a sequence, and checks of the definitions

* **`area_of_tension`**: `TheoremStringTensionAll` (YM-R110yb) implies `TheoremAreaLaw`, with the same sequences and the same `s`;
* `wloop_unit`: the loop with one link on each side is half the trace of the plaquette;  `wloop_left`, `wloop_right`: a loop without area is 1;
* `area_unique`: `TensionBox` fixes `σ`, so the `σ` of the area law is the string tension of the energy of the flux and not another number;
* `plaquette_le`: the case of one plaquette.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology

/-- **The string tension on all lattices of a sequence gives the area law on the same lattices.** -/
theorem area_of_tension (h : TheoremStringTensionAll) : TheoremAreaLaw := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨P, d, β, ⟨h1, h2, h3, h4, h5, h6, h7⟩, h8, s, hs, h9⟩ := H (max β₀ 0)
  refine ⟨P, d, β, ⟨(le_max_left _ _).trans h1, h2, h3, h4, h5, h6, h7⟩, h8, s, hs, fun N => ?_⟩
  obtain ⟨σ, s1, s2, s3⟩ := h9 N
  have hl : P * d N ≠ 0 := Nat.one_le_iff_ne_zero.1 (tensionBox_side s3)
  have hβ : 0 ≤ β N := by
    have p : (0:ℝ) ≤ Real.log (d N) := Real.log_natCast_nonneg _
    have p2 := (le_max_right β₀ 0).trans h1
    have p3 := h6 N
    linarith
  obtain ⟨μ, hμ, -⟩ := box_plane (P * d N) (β N) hl hβ (h8 N)
  exact ⟨σ, μ, s1, s2, s3, hμ, area_law hl hβ (h8 N) s3 hμ⟩

theorem go_zero (z : Fin 4 → ℤ) (i : Fin 4) : go z i 0 = z := by
  funext j
  unfold go
  split_ifs <;> simp

theorem segment_one (U : ZField) (z : Fin 4 → ℤ) (i : Fin 4) : segment U z i 1 = U (z, i) := by
  change 1 * U (go z i 0, i) = U (z, i)
  rw [one_mul, go_zero]

/-- The loop with one link on each side is half the trace of the product around the plaquette. -/
theorem wloop_unit (z : Fin 4 → ℤ) (U : ZField) :
    wloop z 1 1 U = a0 (U (z, 0) * U (go z 0 1, 1) * (U (go z 1 1, 0))⁻¹ * (U (z, 1))⁻¹) := by
  unfold wloop
  rw [segment_one, segment_one, segment_one, segment_one]

theorem a0_id : a0 (1 : SU2) = 1 := YMR110x.Loop.a0_one'

theorem wloop_left (z : Fin 4 → ℤ) (T : ℕ) (U : ZField) : wloop z 0 T U = 1 := by
  unfold wloop
  rw [go_zero]
  change a0 (1 * segment U z 1 T * (1 : SU2)⁻¹ * (segment U z 1 T)⁻¹) = 1
  rw [one_mul, inv_one, mul_one, mul_inv_cancel, a0_id]

theorem wloop_right (z : Fin 4 → ℤ) (R : ℕ) (U : ZField) : wloop z R 0 U = 1 := by
  unfold wloop
  rw [go_zero]
  change a0 (segment U z 0 R * 1 * (segment U z 0 R)⁻¹ * (1 : SU2)⁻¹) = 1
  rw [mul_one, mul_inv_cancel, inv_one, mul_one, a0_id]

/-- `TensionBox` fixes the number in the area law. -/
theorem area_unique {l : ℕ} {β σ σ' : ℝ} (h : TensionBox l β σ) (h' : TensionBox l β σ') : σ = σ' :=
  tensionBox_unique (tensionBox_side h) h h'

/-- One plaquette of the long plane. -/
theorem plaquette_le {μ : Measure ZField} {σ : ℝ} (h : AreaLaw μ σ) (z : Fin 4 → ℤ) :
    |∫ U, a0 (U (z, 0) * U (go z 0 1, 1) * (U (go z 1 1, 0))⁻¹ * (U (z, 1))⁻¹) ∂μ| ≤ Real.exp (-σ) := by
  have h1 := h z 1 1
  simp only [wloop_unit] at h1
  rwa [Nat.cast_one, mul_one, mul_one] at h1
end OnePage
#print axioms OnePage.area_of_tension
#print axioms OnePage.wloop_unit
#print axioms OnePage.plaquette_le
