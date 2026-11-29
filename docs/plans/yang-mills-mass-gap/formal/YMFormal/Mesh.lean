import Mathlib

/-!
# A mesh lemma for a difference of convex functions (YM-R11)

The short-side cost at coupling `β` is `κ(β) = 2 log Z_A(β) - log Z_B(β)`, a difference of two
convex functions of `β`. If the second derivative of the subtracted function is at most `M` on an
interval `[u, v]`, then on the whole interval `κ` exceeds the larger of its two endpoint values by
at most `M (v - u)² / 8`. So a bound on `κ` at the points of a mesh in `β` extends to every
coupling between them, with an explicit loss.

The lemma is stated for abstract functions. The bound on the second derivative is the hypothesis
that `x ↦ M / 2 * x ^ 2 - g x` is convex. Nothing here identifies `f` and `g` with partition
functions, and the lemma holds for every gauge group.
-/

namespace YMFormal

open Set

/-- If `f` is convex on `[u, v]` and `x ↦ M / 2 * x ^ 2 - g x` is convex there, then `f - g` is at
most `max (f u - g u) (f v - g v) + M * (v - u) ^ 2 / 8` on `[u, v]`. -/
theorem mesh_bound {f g : ℝ → ℝ} {u v M : ℝ} (huv : u ≤ v) (hM : 0 ≤ M)
    (hf : ConvexOn ℝ (Icc u v) f)
    (hg : ConvexOn ℝ (Icc u v) fun x => M / 2 * x ^ 2 - g x)
    {x : ℝ} (hx : x ∈ Icc u v) :
    f x - g x ≤ max (f u - g u) (f v - g v) + M * (v - u) ^ 2 / 8 := by
  obtain ⟨a, b, ha, hb, hab, rfl⟩ := (Convex.mem_Icc huv).1 hx
  have hu : u ∈ Icc u v := left_mem_Icc.2 huv
  have hv : v ∈ Icc u v := right_mem_Icc.2 huv
  have h1 := hf.2 hu hv ha hb hab
  have h2 := hg.2 hu hv ha hb hab
  simp only [smul_eq_mul] at h1 h2
  have hKu : a * (f u - g u) ≤ a * max (f u - g u) (f v - g v) :=
    mul_le_mul_of_nonneg_left (le_max_left _ _) ha
  have hKv : b * (f v - g v) ≤ b * max (f u - g u) (f v - g v) :=
    mul_le_mul_of_nonneg_left (le_max_right _ _) hb
  have hK : a * max (f u - g u) (f v - g v) + b * max (f u - g u) (f v - g v) =
      max (f u - g u) (f v - g v) := by rw [← add_mul, hab, one_mul]
  have hab4 : a * b ≤ 1 / 4 := by nlinarith [sq_nonneg (a - b)]
  have hw : 0 ≤ M * (v - u) ^ 2 := mul_nonneg hM (sq_nonneg _)
  have hquad : M / 2 * (a * u ^ 2 + b * v ^ 2 - (a * u + b * v) ^ 2) ≤ M * (v - u) ^ 2 / 8 := by
    have hid : a * u ^ 2 + b * v ^ 2 - (a * u + b * v) ^ 2 = a * b * (v - u) ^ 2 := by
      have hb' : b = 1 - a := by linarith
      subst hb'; ring
    rw [hid]
    nlinarith [mul_le_mul_of_nonneg_right hab4 hw]
  linarith

/-- The same bound for a function already known at the two ends: if `f u - g u ≤ c` and
`f v - g v ≤ c`, then `f x - g x ≤ c + M * (v - u) ^ 2 / 8` on `[u, v]`. -/
theorem mesh_bound_of_le {f g : ℝ → ℝ} {u v M c : ℝ} (huv : u ≤ v) (hM : 0 ≤ M)
    (hf : ConvexOn ℝ (Icc u v) f)
    (hg : ConvexOn ℝ (Icc u v) fun x => M / 2 * x ^ 2 - g x)
    (hcu : f u - g u ≤ c) (hcv : f v - g v ≤ c) {x : ℝ} (hx : x ∈ Icc u v) :
    f x - g x ≤ c + M * (v - u) ^ 2 / 8 :=
  (mesh_bound huv hM hf hg hx).trans (by linarith [max_le hcu hcv])

end YMFormal
