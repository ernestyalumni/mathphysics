import Mathlib
import Box
import Gauss
import Quat
import Flat

/-!
# YM-R110xb, part 1: SU(2) as the unit quaternions of Mathlib; a metric; three lemmas

* `qt u : ℍ[ℝ]`: the quaternion of `u : SU2`, multiplicative, of norm 1, onto the unit quaternions.
* `dq u v = ‖qt u - qt v‖`: a metric on SU(2), invariant under left and right multiplication and
  under inversion; `1 - a0 u = dq u 1 ^ 2 / 2`, `1 + a0 u = dq u mone ^ 2 / 2`.
* `pair_lemma`: two elements `a`, `b` whose commutator is at the distance `θ` from `-1` are
  conjugate, by one element `g`, to within `2θ` and `θ` of `q1`, `q2`.  The element `g` is a mean
  over the quaternion group: `X - e1 X A - e2 X B - e1 e2 X A B`, normalized, for one of the four
  `X = 1, e1, e2, e1 e2`; the squares of the norms of the four add up to 16, so one of them has
  norm at least 2.  No smallness is needed.
* `center_lemma`: an element that almost commutes with `q1` and `q2` is near `1` or `-1`.
* `comm_signs_far`: two elements near `±1` do not almost anticommute.
-/

set_option maxHeartbeats 1000000
set_option autoImplicit false

noncomputable section

namespace YMR110x

open Quaternion

/-! ### The quaternion of an element of SU(2) -/

/-- The unit quaternion of an element of SU(2). -/
def qt (u : SU2) : ℍ[ℝ] := ⟨a0 u, -im u 0, -im u 1, -im u 2⟩

theorem qt_mul (u v : SU2) : qt (u * v) = qt u * qt v := by
  ext <;> simp [qt, re_mul, im_mul0, im_mul1, im_mul2] <;> ring

theorem qt_one : qt 1 = 1 := by
  ext <;> simp [qt, re_one, im_one]

theorem normSq_qt (u : SU2) : Quaternion.normSq (qt u) = 1 := by
  have h := sphere u
  unfold sq2 at h
  rw [Fin.sum_univ_three] at h
  rw [Quaternion.normSq_def']
  simp only [qt]
  linarith

theorem norm_qt (u : SU2) : ‖qt u‖ = 1 := by
  have h := normSq_qt u
  rw [Quaternion.normSq_eq_norm_mul_self] at h
  nlinarith [norm_nonneg (qt u)]

theorem qt_injective {u v : SU2} (h : qt u = qt v) : u = v := by
  have h0 : a0 u = a0 v := congrArg (fun p : ℍ[ℝ] => p.re) h
  have h1 : im u 0 = im v 0 := by simpa [qt] using congrArg (fun p : ℍ[ℝ] => p.imI) h
  have h2 : im u 1 = im v 1 := by simpa [qt] using congrArg (fun p : ℍ[ℝ] => p.imJ) h
  have h3 : im u 2 = im v 2 := by simpa [qt] using congrArg (fun p : ℍ[ℝ] => p.imK) h
  refine ext_q h0 (funext fun a => ?_)
  fin_cases a
  · exact h1
  · exact h2
  · exact h3

theorem qt_surj (p : ℍ[ℝ]) (hp : ‖p‖ = 1) : ∃ u : SU2, qt u = p := by
  have hn : Quaternion.normSq p = 1 := by
    rw [Quaternion.normSq_eq_norm_mul_self, hp]; norm_num
  rw [Quaternion.normSq_def'] at hn
  have hm : p.re ^ 2 + sq2 ![-p.imI, -p.imJ, -p.imK] = 1 := by
    simp [sq2, Fin.sum_univ_three]; linarith
  refine ⟨mkq p.re ![-p.imI, -p.imJ, -p.imK] hm, ?_⟩
  ext
  · simp [qt, re_mkq]
  · simp [qt, im_mkq]
  · simp [qt, im_mkq]
  · simp [qt, im_mkq]

theorem qt_mone : qt mone = -1 := by
  ext <;> simp [qt, re_mone, im_mone]

/-- The quaternion of `q1`. -/
def E1 : ℍ[ℝ] := ⟨0, -1, 0, 0⟩

/-- The quaternion of `q2`. -/
def E2 : ℍ[ℝ] := ⟨0, 0, -1, 0⟩

theorem qt_q1 : qt q1 = E1 := by
  have r1 : a0 q1 = 0 := re_mkq _ _ _
  have i1 : im q1 = ![1, 0, 0] := im_mkq _ _ _
  ext <;> simp [qt, E1, r1, i1]

theorem qt_q2 : qt q2 = E2 := by
  have r1 : a0 q2 = 0 := re_mkq _ _ _
  have i1 : im q2 = ![0, 1, 0] := im_mkq _ _ _
  ext <;> simp [qt, E2, r1, i1]

theorem norm_E1 : ‖E1‖ = 1 := by rw [← qt_q1, norm_qt]
theorem norm_E2 : ‖E2‖ = 1 := by rw [← qt_q2, norm_qt]
theorem norm_E12 : ‖E1 * E2‖ = 1 := by rw [norm_mul, norm_E1, norm_E2, one_mul]

/-! ### The metric -/

/-- The distance of two elements of SU(2): the distance of their quaternions. -/
def dq (u v : SU2) : ℝ := ‖qt u - qt v‖

theorem dq_nonneg (u v : SU2) : 0 ≤ dq u v := norm_nonneg _

theorem dq_self (u : SU2) : dq u u = 0 := by unfold dq; simp

theorem dq_comm (u v : SU2) : dq u v = dq v u := norm_sub_rev _ _

theorem dq_triangle (u v w : SU2) : dq u w ≤ dq u v + dq v w :=
  norm_sub_le_norm_sub_add_norm_sub _ _ _

theorem dq_mul_left (w u v : SU2) : dq (w * u) (w * v) = dq u v := by
  unfold dq; rw [qt_mul, qt_mul, ← mul_sub, norm_mul, norm_qt, one_mul]

theorem dq_mul_right (u v w : SU2) : dq (u * w) (v * w) = dq u v := by
  unfold dq; rw [qt_mul, qt_mul, ← sub_mul, norm_mul, norm_qt, mul_one]

theorem dq_inv (u v : SU2) : dq u⁻¹ v⁻¹ = dq u v := by
  have h1 := dq_mul_left u u⁻¹ v⁻¹
  have h2 := dq_mul_right (u * u⁻¹) (u * v⁻¹) v
  have e1 : u * u⁻¹ * v = v := by group
  have e2 : u * v⁻¹ * v = u := by group
  rw [e1, e2] at h2
  rw [← h1, ← h2, dq_comm]

theorem dq_mul_le (a b a' b' : SU2) : dq (a * b) (a' * b') ≤ dq a a' + dq b b' := by
  have h := dq_triangle (a * b) (a' * b) (a' * b')
  rw [dq_mul_right, dq_mul_left] at h
  exact h

theorem dq_conj (g u v : SU2) : dq (g * u * g⁻¹) (g * v * g⁻¹) = dq u v := by
  rw [dq_mul_right, dq_mul_left]

theorem one_sub_a0 (u : SU2) : 1 - a0 u = dq u 1 ^ 2 / 2 := by
  have h := sphere u
  unfold sq2 at h
  rw [Fin.sum_univ_three] at h
  unfold dq
  rw [qt_one, sq, ← Quaternion.normSq_eq_norm_mul_self, Quaternion.normSq_def']
  simp [qt]
  nlinarith [h]

theorem one_add_a0 (u : SU2) : 1 + a0 u = dq u mone ^ 2 / 2 := by
  have h := sphere u
  unfold sq2 at h
  rw [Fin.sum_univ_three] at h
  unfold dq
  rw [qt_mone, sq, ← Quaternion.normSq_eq_norm_mul_self, Quaternion.normSq_def']
  simp [qt]
  nlinarith [h]

theorem dq_le_of_a0 {u : SU2} {δ : ℝ} (hδ : 0 ≤ δ) (h : 1 - a0 u ≤ δ ^ 2) :
    dq u 1 ≤ √2 * δ := by
  rw [one_sub_a0] at h
  have h1 : dq u 1 ^ 2 ≤ (√2 * δ) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt (by norm_num)]; linarith
  exact (le_abs_self _).trans (abs_le_of_sq_le_sq h1 (by positivity))

theorem dq_mone_le_of_a0 {u : SU2} {δ : ℝ} (hδ : 0 ≤ δ) (h : 1 + a0 u ≤ δ ^ 2) :
    dq u mone ≤ √2 * δ := by
  rw [one_add_a0] at h
  have h1 : dq u mone ^ 2 ≤ (√2 * δ) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt (by norm_num)]; linarith
  exact (le_abs_self _).trans (abs_le_of_sq_le_sq h1 (by positivity))

theorem a0_of_dq {u : SU2} {r : ℝ} (h : dq u 1 ≤ r) : 1 - a0 u ≤ r ^ 2 / 2 := by
  rw [one_sub_a0]
  have h1 := pow_le_pow_left₀ (dq_nonneg u 1) h 2
  linarith

theorem a0_of_dq_mone {u : SU2} {r : ℝ} (h : dq u mone ≤ r) : 1 + a0 u ≤ r ^ 2 / 2 := by
  rw [one_add_a0]
  have h1 := pow_le_pow_left₀ (dq_nonneg u mone) h 2
  linarith

/-- The triangle inequality in the form of the square roots of `1 - a0`. -/
theorem sqrt_one_sub_a0_mul (u v : SU2) :
    √(1 - a0 (u * v)) ≤ √(1 - a0 u) + √(1 - a0 v) := by
  have key : ∀ w : SU2, √(1 - a0 w) = dq w 1 / √2 := by
    intro w
    rw [one_sub_a0, Real.sqrt_div (sq_nonneg _), Real.sqrt_sq (dq_nonneg w 1)]
  rw [key, key, key, ← add_div]
  apply div_le_div_of_nonneg_right _ (Real.sqrt_nonneg 2)
  have h := dq_triangle (u * v) (1 * v) 1
  rw [dq_mul_right, one_mul] at h
  exact h

theorem dq_one_mone : dq 1 mone = 2 := by
  unfold dq
  rw [qt_one, qt_mone]
  have e : (1 : ℍ[ℝ]) - -1 = ((2 : ℝ) : ℍ[ℝ]) := by
    ext <;> simp
    norm_num
  rw [e, Quaternion.norm_coe]
  norm_num

/-! ### Algebra of quaternions -/

theorem anti_sq (A B : ℍ[ℝ]) :
    Quaternion.normSq (A * B + B * A)
      = 4 * (A.re ^ 2 * Quaternion.normSq B + B.re ^ 2 * (A.imI ^ 2 + A.imJ ^ 2 + A.imK ^ 2)
        + (A.imI * B.imI + A.imJ * B.imJ + A.imK * B.imK) ^ 2) := by
  simp only [Quaternion.normSq_def']
  simp
  ring

theorem re_le_anti (a b : SU2) : 2 * |a0 a| ≤ ‖qt a * qt b + qt b * qt a‖ := by
  have h := anti_sq (qt a) (qt b)
  rw [normSq_qt, Quaternion.normSq_eq_norm_mul_self] at h
  have e : (qt a).re = a0 a := rfl
  rw [e] at h
  have h1 : (2 * |a0 a|) ^ 2 ≤ ‖qt a * qt b + qt b * qt a‖ ^ 2 := by
    rw [mul_pow, sq_abs]
    nlinarith [mul_nonneg (sq_nonneg (qt b).re)
        (add_nonneg (add_nonneg (sq_nonneg (qt a).imI) (sq_nonneg (qt a).imJ))
          (sq_nonneg (qt a).imK)),
      sq_nonneg ((qt a).imI * (qt b).imI + (qt a).imJ * (qt b).imJ + (qt a).imK * (qt b).imK)]
  exact (le_abs_self _).trans (abs_le_of_sq_le_sq h1 (norm_nonneg _))

theorem norm_one_add_sq (a : SU2) : ‖1 + qt a * qt a‖ = 2 * |a0 a| := by
  have hA := normSq_qt a
  have h : Quaternion.normSq (1 + qt a * qt a) = 4 * (qt a).re ^ 2 := by
    rw [Quaternion.normSq_def'] at hA ⊢
    simp
    linear_combination
      ((qt a).re ^ 2 + (qt a).imI ^ 2 + (qt a).imJ ^ 2 + (qt a).imK ^ 2 - 1) * hA
  have e : (qt a).re = a0 a := rfl
  rw [e, Quaternion.normSq_eq_norm_mul_self] at h
  have h2 : ‖1 + qt a * qt a‖ ^ 2 = (2 * |a0 a|) ^ 2 := by
    rw [mul_pow, sq_abs, sq, h]; ring
  exact (sq_eq_sq₀ (norm_nonneg _) (by positivity)).mp h2

/-- The mean over the quaternion group. -/
def hav (X A B : ℍ[ℝ]) : ℍ[ℝ] := X - E1 * X * A - E2 * X * B - E1 * E2 * X * (A * B)

theorem hav_sum (A B : ℍ[ℝ]) :
    Quaternion.normSq (hav 1 A B) + Quaternion.normSq (hav E1 A B)
        + Quaternion.normSq (hav E2 A B) + Quaternion.normSq (hav (E1 * E2) A B)
      = 4 * (1 + Quaternion.normSq A + Quaternion.normSq B
        + Quaternion.normSq A * Quaternion.normSq B) := by
  simp only [Quaternion.normSq_def', hav, E1, E2]
  simp
  ring

theorem hav_e1 (X A B : ℍ[ℝ]) :
    E1 * hav X A B - hav X A B * A
      = E1 * X * (1 + A * A) + E2 * X * (A * B + B * A) + E1 * E2 * X * (A * B * A - B) := by
  unfold hav E1 E2
  ext <;> simp <;> ring

theorem hav_e2 (X A B : ℍ[ℝ]) :
    E2 * hav X A B - hav X A B * B
      = E2 * X * (1 + B * B) + E1 * E2 * X * (A + A * B * B) := by
  unfold hav E1 E2
  ext <;> simp <;> ring

/-- Two elements whose commutator is near `-1` are conjugate to a pair near `q1`, `q2`. -/
theorem pair_lemma (a b : SU2) :
    ∃ g : SU2, dq (g * a * g⁻¹) q1 ≤ 2 * dq (a * b * a⁻¹ * b⁻¹) mone
      ∧ dq (g * b * g⁻¹) q2 ≤ dq (a * b * a⁻¹ * b⁻¹) mone := by
  obtain ⟨θ, hθ⟩ : ∃ θ : ℝ, θ = dq (a * b * a⁻¹ * b⁻¹) mone := ⟨_, rfl⟩
  rw [← hθ]
  have hθ0 : 0 ≤ θ := by rw [hθ]; exact dq_nonneg _ _
  have hAB : ‖qt a * qt b + qt b * qt a‖ = θ := by
    rw [hθ]
    have h1 := dq_mul_right (a * b * a⁻¹ * b⁻¹) mone (b * a)
    have e1 : a * b * a⁻¹ * b⁻¹ * (b * a) = a * b := by group
    rw [e1] at h1
    rw [← h1]
    unfold dq
    rw [qt_mul, qt_mul, qt_mul, qt_mone, neg_one_mul, sub_neg_eq_add]
  have hre_a : 2 * |a0 a| ≤ θ := by rw [← hAB]; exact re_le_anti a b
  have hre_b : 2 * |a0 b| ≤ θ := by
    have h1 := re_le_anti b a
    rw [add_comm] at h1
    rw [← hAB]; exact h1
  have h1A : ‖1 + qt a * qt a‖ ≤ θ := by rw [norm_one_add_sq]; exact hre_a
  have h1B : ‖1 + qt b * qt b‖ ≤ θ := by rw [norm_one_add_sq]; exact hre_b
  have hsum := hav_sum (qt a) (qt b)
  rw [normSq_qt, normSq_qt] at hsum
  simp only [Quaternion.normSq_eq_norm_mul_self] at hsum
  have hX : ∃ X : ℍ[ℝ], ‖X‖ = 1 ∧ 2 ≤ ‖hav X (qt a) (qt b)‖ := by
    by_contra hcon
    simp only [not_exists, not_and, not_le] at hcon
    have b1 := hcon 1 norm_one
    have b2 := hcon E1 norm_E1
    have b3 := hcon E2 norm_E2
    have b4 := hcon (E1 * E2) norm_E12
    nlinarith [norm_nonneg (hav 1 (qt a) (qt b)), norm_nonneg (hav E1 (qt a) (qt b)),
      norm_nonneg (hav E2 (qt a) (qt b)), norm_nonneg (hav (E1 * E2) (qt a) (qt b))]
  obtain ⟨X, hXn, hXh⟩ := hX
  obtain ⟨N, hNdef⟩ : ∃ N : ℝ, N = ‖hav X (qt a) (qt b)‖ := ⟨_, rfl⟩
  rw [← hNdef] at hXh
  have hN : 0 < N := by linarith
  have hNinv : N⁻¹ ≤ 1 / 2 := by
    rw [inv_le_comm₀ hN (by norm_num)]; norm_num; exact hXh
  have hNinv0 : 0 ≤ N⁻¹ := inv_nonneg.mpr hN.le
  have hp : ‖(N⁻¹ : ℝ) • hav X (qt a) (qt b)‖ = 1 := by
    rw [norm_smul, Real.norm_of_nonneg hNinv0, ← hNdef]
    exact inv_mul_cancel₀ hN.ne'
  obtain ⟨g, hg⟩ := qt_surj _ hp
  refine ⟨g, ?_, ?_⟩
  · have e : dq (g * a * g⁻¹) q1 = ‖qt g * qt a - E1 * qt g‖ := by
      have h2 := dq_mul_right (g * a * g⁻¹) q1 g
      have e2 : g * a * g⁻¹ * g = g * a := by group
      rw [e2] at h2
      rw [← h2]; unfold dq; rw [qt_mul, qt_mul, qt_q1]
    have e3 : (N⁻¹ : ℝ) • hav X (qt a) (qt b) * qt a - E1 * ((N⁻¹ : ℝ) • hav X (qt a) (qt b))
        = (N⁻¹ : ℝ) • (-(E1 * hav X (qt a) (qt b) - hav X (qt a) (qt b) * qt a)) := by
      rw [smul_mul_assoc, mul_smul_comm, ← smul_sub, neg_sub]
    rw [e, hg, e3, norm_smul, norm_neg, Real.norm_of_nonneg hNinv0, hav_e1]
    have t1 : ‖E1 * X * (1 + qt a * qt a)‖ ≤ θ := by
      rw [norm_mul, norm_mul, norm_E1, hXn, one_mul, one_mul]; exact h1A
    have t2 : ‖E2 * X * (qt a * qt b + qt b * qt a)‖ ≤ θ := by
      rw [norm_mul, norm_mul, norm_E2, hXn, one_mul, one_mul, hAB]
    have t3 : ‖E1 * E2 * X * (qt a * qt b * qt a - qt b)‖ ≤ 2 * θ := by
      rw [norm_mul, norm_mul, norm_E12, hXn, one_mul, one_mul]
      have e4 : qt a * qt b * qt a - qt b
          = (qt a * qt b + qt b * qt a) * qt a - qt b * (1 + qt a * qt a) := by noncomm_ring
      rw [e4]
      refine (norm_sub_le _ _).trans ?_
      rw [norm_mul, norm_mul, hAB, norm_qt, norm_qt]
      linarith
    have t4 := norm_add₃_le (a := E1 * X * (1 + qt a * qt a))
      (b := E2 * X * (qt a * qt b + qt b * qt a))
      (c := E1 * E2 * X * (qt a * qt b * qt a - qt b))
    have t5 : N⁻¹ * ‖E1 * X * (1 + qt a * qt a) + E2 * X * (qt a * qt b + qt b * qt a)
        + E1 * E2 * X * (qt a * qt b * qt a - qt b)‖ ≤ 1 / 2 * (4 * θ) :=
      mul_le_mul hNinv (by linarith) (norm_nonneg _) (by norm_num)
    linarith
  · have e : dq (g * b * g⁻¹) q2 = ‖qt g * qt b - E2 * qt g‖ := by
      have h2 := dq_mul_right (g * b * g⁻¹) q2 g
      have e2 : g * b * g⁻¹ * g = g * b := by group
      rw [e2] at h2
      rw [← h2]; unfold dq; rw [qt_mul, qt_mul, qt_q2]
    have e3 : (N⁻¹ : ℝ) • hav X (qt a) (qt b) * qt b - E2 * ((N⁻¹ : ℝ) • hav X (qt a) (qt b))
        = (N⁻¹ : ℝ) • (-(E2 * hav X (qt a) (qt b) - hav X (qt a) (qt b) * qt b)) := by
      rw [smul_mul_assoc, mul_smul_comm, ← smul_sub, neg_sub]
    rw [e, hg, e3, norm_smul, norm_neg, Real.norm_of_nonneg hNinv0, hav_e2]
    have t1 : ‖E2 * X * (1 + qt b * qt b)‖ ≤ θ := by
      rw [norm_mul, norm_mul, norm_E2, hXn, one_mul, one_mul]; exact h1B
    have t2 : ‖E1 * E2 * X * (qt a + qt a * qt b * qt b)‖ ≤ θ := by
      rw [norm_mul, norm_mul, norm_E12, hXn, one_mul, one_mul]
      have e4 : qt a + qt a * qt b * qt b = qt a * (1 + qt b * qt b) := by noncomm_ring
      rw [e4, norm_mul, norm_qt, one_mul]; exact h1B
    have t4 := norm_add_le (E2 * X * (1 + qt b * qt b))
      (E1 * E2 * X * (qt a + qt a * qt b * qt b))
    have t5 : N⁻¹ * ‖E2 * X * (1 + qt b * qt b) + E1 * E2 * X * (qt a + qt a * qt b * qt b)‖
        ≤ 1 / 2 * (2 * θ) :=
      mul_le_mul hNinv (by linarith) (norm_nonneg _) (by norm_num)
    linarith

theorem comm_e1 (W : ℍ[ℝ]) :
    Quaternion.normSq (W * E1 - E1 * W) = 4 * (W.imJ ^ 2 + W.imK ^ 2) := by
  simp only [Quaternion.normSq_def', E1]
  simp
  ring

theorem comm_e2 (W : ℍ[ℝ]) :
    Quaternion.normSq (W * E2 - E2 * W) = 4 * (W.imI ^ 2 + W.imK ^ 2) := by
  simp only [Quaternion.normSq_def', E2]
  simp
  ring

/-- The sign `s` as an element of the center. -/
def sgq (s : Bool) : SU2 := if s then mone else 1

/-- An element that almost commutes with `q1` and `q2` is near the center. -/
theorem center_lemma (w : SU2) {ρ1 ρ2 : ℝ} (h1 : dq (w * q1) (q1 * w) ≤ ρ1)
    (h2 : dq (w * q2) (q2 * w) ≤ ρ2) :
    ∃ s : Bool, dq w (sgq s) ^ 2 ≤ (ρ1 ^ 2 + ρ2 ^ 2) / 2 := by
  have c1 := comm_e1 (qt w)
  have c2 := comm_e2 (qt w)
  have d1 : dq (w * q1) (q1 * w) = ‖qt w * E1 - E1 * qt w‖ := by
    unfold dq; rw [qt_mul, qt_mul, qt_q1]
  have d2 : dq (w * q2) (q2 * w) = ‖qt w * E2 - E2 * qt w‖ := by
    unfold dq; rw [qt_mul, qt_mul, qt_q2]
  rw [d1] at h1
  rw [d2] at h2
  rw [Quaternion.normSq_eq_norm_mul_self] at c1 c2
  have n1 := norm_nonneg (qt w * E1 - E1 * qt w)
  have n2 := norm_nonneg (qt w * E2 - E2 * qt w)
  have k1 : 4 * ((qt w).imJ ^ 2 + (qt w).imK ^ 2) ≤ ρ1 ^ 2 := by rw [← c1]; nlinarith
  have k2 : 4 * ((qt w).imI ^ 2 + (qt w).imK ^ 2) ≤ ρ2 ^ 2 := by rw [← c2]; nlinarith
  have hs := normSq_qt w
  rw [Quaternion.normSq_def'] at hs
  have e : (qt w).re = a0 w := rfl
  rw [e] at hs
  have ha := abs_le.mp (abs_a0_le w)
  by_cases hpos : 0 ≤ a0 w
  · refine ⟨false, ?_⟩
    have h3 := one_sub_a0 w
    have h4 : sgq false = 1 := rfl
    rw [h4]
    nlinarith [mul_nonneg hpos (sub_nonneg.mpr ha.2), sq_nonneg (qt w).imK]
  · rw [not_le] at hpos
    refine ⟨true, ?_⟩
    have h3 := one_add_a0 w
    have h4 : sgq true = mone := rfl
    rw [h4]
    nlinarith [mul_nonneg (neg_nonneg.mpr hpos.le) (by linarith [ha.1] : (0 : ℝ) ≤ 1 + a0 w),
      sq_nonneg (qt w).imK]

theorem sgq_comm (s : Bool) (u : SU2) : sgq s * u = u * sgq s := by
  cases s
  · simp [sgq]
  · exact mone_comm u

theorem sgq_inv (s : Bool) : (sgq s)⁻¹ = sgq s := by
  cases s
  · simp [sgq]
  · exact mone_inv

theorem sgq_commutator (s0 s1 : Bool) : sgq s0 * sgq s1 * (sgq s0)⁻¹ * (sgq s1)⁻¹ = 1 := by
  rw [sgq_comm s0 (sgq s1)]; group

/-- Two elements near the center do not almost anticommute. -/
theorem comm_signs_far (w0 w1 : SU2) (s0 s1 : Bool) {ε : ℝ} (h0 : dq w0 (sgq s0) ≤ ε)
    (h1 : dq w1 (sgq s1) ≤ ε) : 2 - 4 * ε ≤ dq (w0 * w1 * w0⁻¹ * w1⁻¹) mone := by
  have h := dq_triangle 1 (w0 * w1 * w0⁻¹ * w1⁻¹) mone
  have h2 : dq (w0 * w1 * w0⁻¹ * w1⁻¹) 1 ≤ 4 * ε := by
    rw [← sgq_commutator s0 s1]
    have a1 := dq_mul_le (w0 * w1 * w0⁻¹) w1⁻¹ (sgq s0 * sgq s1 * (sgq s0)⁻¹) (sgq s1)⁻¹
    have a2 := dq_mul_le (w0 * w1) w0⁻¹ (sgq s0 * sgq s1) (sgq s0)⁻¹
    have a3 := dq_mul_le w0 w1 (sgq s0) (sgq s1)
    rw [dq_inv] at a1 a2
    linarith
  rw [dq_one_mone, dq_comm 1] at h
  linarith

end YMR110x

end
