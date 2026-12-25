import Mathlib
import Box
import Gauss
import Quat
import Flat
import NFQuat
import NFGauge
import VortexAlg
import VortexLines
import VortexProfile
/-!
# YM-R110sd, part 4: the map `Ω` built from the lines of the field, and the links `h`

`Win`: the hypotheses on the window `S`, the field and the numbers.  `PP`: the combination of 1, the two lines and their
product with the coefficients `Fv`; `Om = PP / |PP|`; `hh x i = Ω(x)* U Ω(x + i) U*`.

* `PP_low`, `PP_one`, `PP_two`: the size of `PP`, of its first and of its second differences.
* `hh_near`: `|h - 1| ≤ ε`; `hh_slow`: `h` changes from site to site by at most `δ`.
* `hh_flat`: the plaquette of `h` is that of the field, conjugated by `Ω`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110sd
open Quaternion YMR110x

/-! ### Normalized quotients -/

theorem nz_smul {r : ℝ} (hr : 0 < r) (q : ℍ[ℝ]) : nz (r • q) = nz q := by
  unfold nz
  rw [norm_smul, Real.norm_of_nonneg hr.le, smul_smul, mul_inv_rev, mul_assoc, inv_mul_cancel₀ hr.ne', mul_one]

theorem star_eq {p : ℍ[ℝ]} (hp : p ≠ 0) : star p = (‖p‖ ^ 2) • p⁻¹ := by
  have h1 : star p * p = ((Quaternion.normSq p : ℝ) : ℍ[ℝ]) := Quaternion.star_mul_self p
  have h2 : star p = star p * p * p⁻¹ := by rw [mul_assoc, mul_inv_cancel₀ hp, mul_one]
  rw [h2, h1, Quaternion.coe_mul_eq_smul, Quaternion.normSq_eq_norm_mul_self, sq]

theorem nz_quot {p q : ℍ[ℝ]} (hp : p ≠ 0) (hq : q ≠ 0) : star (nz p) * nz q = nz (p⁻¹ * q) := by
  have np : 0 < ‖p‖ := norm_pos_iff.2 hp
  have nq : 0 < ‖q‖ := norm_pos_iff.2 hq
  have h1 : star (nz p) = ‖p‖ • p⁻¹ := by
    unfold nz
    rw [Quaternion.star_smul, star_eq hp, smul_smul]
    congr 1; field_simp
  rw [h1]
  unfold nz
  rw [smul_mul_smul_comm, norm_mul, norm_inv]
  congr 1
  rw [mul_inv, inv_inv]

theorem nz_near {p q : ℍ[ℝ]} (hp : 1/2 ≤ ‖p‖) (hq : 1/2 ≤ ‖q‖) : ‖nz p - nz q‖ ≤ 4 * ‖p - q‖ := by
  have np : 0 < ‖p‖ := by linarith
  have nq : 0 < ‖q‖ := by linarith
  have e : nz p - nz q = ‖p‖⁻¹ • (p - q) + (‖p‖⁻¹ - ‖q‖⁻¹) • q := by
    unfold nz; rw [smul_sub, sub_smul]; abel
  have ip : ‖p‖⁻¹ ≤ 2 := by rw [inv_le_comm₀ np (by norm_num)]; linarith
  have h1 : ‖(‖p‖⁻¹ - ‖q‖⁻¹) • q‖ ≤ ‖p‖⁻¹ * ‖p - q‖ := by
    rw [norm_smul, Real.norm_eq_abs]
    have h2 : (‖p‖⁻¹ - ‖q‖⁻¹) = ‖p‖⁻¹ * (‖q‖ - ‖p‖) * ‖q‖⁻¹ := by field_simp
    rw [h2, abs_mul, abs_mul, abs_of_pos (inv_pos.2 np), abs_of_pos (inv_pos.2 nq), mul_assoc, inv_mul_cancel₀ nq.ne', mul_one]
    refine mul_le_mul_of_nonneg_left ?_ (inv_pos.2 np).le
    rw [abs_sub_comm]; exact abs_norm_sub_norm_le p q
  rw [e]
  refine (norm_add_le _ _).trans ?_
  rw [norm_smul, Real.norm_of_nonneg (inv_pos.2 np).le]
  have h3 := mul_le_mul_of_nonneg_right ip (norm_nonneg (p - q))
  linarith

theorem nz_one : nz (1:ℍ[ℝ]) = 1 := by unfold nz; simp
theorem nz_neg_one : nz (-1:ℍ[ℝ]) = -1 := by unfold nz; simp

/-! ### The window -/

variable {L : Fin 4 → ℕ}

/-- The coordinates: the first two relative to the core, the last two as angles. -/
def yy (a₀ A b₀ B : ℕ) (x : Box L) : Fin 4 → ℝ :=
  ![(((x 0).val : ℝ) - a₀) / A, (((x 1).val : ℝ) - b₀) / B, Real.pi * (x 2).val / L 2, Real.pi * (x 3).val / L 3]

variable (L) in
/-- One step in the coordinates. -/
def stp (A B : ℕ) (i : Fin 4) : Fin 4 → ℝ :=
  ![if i = 0 then 1 / (A:ℝ) else 0, if i = 1 then 1 / (B:ℝ) else 0, if i = 2 then Real.pi / L 2 else 0,
    if i = 3 then Real.pi / L 3 else 0]

/-- The window, the field on it and the numbers. -/
structure Win (S : Set (Box L)) (U : Field L) (A B : ℕ) (Λ ρ τ : ℝ) : Prop where
  thick : Thick S
  corner : ∀ (x : Box L) (i j : Fin 4), i ≠ j → x ∈ S → x + e i ∈ S → x + e j ∈ S → x + e i + e j ∈ S
  small : Small S U τ
  t0 : 0 ≤ τ
  A0 : 0 < A
  B0 : 0 < B
  edge0 : ∀ x ∈ S, x 0 ≠ -1
  edge1 : ∀ x ∈ S, x 1 ≠ -1
  l2 : (L 2 : ℝ) ≤ Λ
  l3 : (L 3 : ℝ) ≤ Λ
  rA : 1 / (A:ℝ) ≤ ρ
  rB : 1 / (B:ℝ) ≤ ρ
  r2 : Real.pi / L 2 ≤ ρ
  r3 : Real.pi / L 3 ≤ ρ
  lt : Λ ^ 2 * τ ≤ 1/20

variable [∀ i, NeZero (L i)] {S : Set (Box L)} {U : Field L} {a₀ A b₀ B : ℕ} {Λ ρ τ : ℝ}

theorem Win.L0 (_ : Win S U A B Λ ρ τ) (i : Fin 4) : (0:ℝ) < L i := by exact_mod_cast NeZero.pos (L i)
omit [∀ i, NeZero (L i)] in
theorem Win.rho (w : Win S U A B Λ ρ τ) : 0 ≤ ρ := le_trans (by positivity) w.rA
theorem Win.lam (w : Win S U A B Λ ρ τ) : 1 ≤ Λ := le_trans (by exact_mod_cast NeZero.pos (L 2)) w.l2

omit [∀ i, NeZero (L i)] in
theorem add_e_same (x : Box L) (i : Fin 4) : (x + e i : Box L) i = x i + 1 := by simp [e]
omit [∀ i, NeZero (L i)] in
theorem add_e_other (x : Box L) {i k : Fin 4} (h : k ≠ i) : (x + e i : Box L) k = x k := by simp [e, Pi.single_eq_of_ne h]

theorem val_edge {n : ℕ} [NeZero n] {a : ZMod n} (h : a = -1) : ((a.val : ℕ) : ℝ) + 1 = n := by
  have hn : 0 < n := NeZero.pos n
  have h1 : a.val = n - 1 := by
    obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
    rw [h, ZMod.val_neg_one]; rfl
  rw [h1]
  have : ((n - 1 : ℕ) : ℝ) = n - 1 := by push_cast [Nat.cast_sub hn]; ring
  rw [this]; ring

/-- The first coordinate moves with the site. -/
theorem yy0 (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) (i : Fin 4) :
    yy a₀ A b₀ B (x + e i : Box L) 0 = yy a₀ A b₀ B x 0 + stp L A B i 0 := by
  change (((((x + e i : Box L) 0).val : ℕ) : ℝ) - a₀) / A = (((x 0).val : ℝ) - a₀) / A + (if i = 0 then 1 / (A:ℝ) else 0)
  by_cases h : i = 0
  · subst h; rw [add_e_same, val_add_one (w.edge0 x hx), if_pos rfl]; push_cast; ring
  · rw [add_e_other x (Ne.symm h), if_neg h, add_zero]

theorem yy1 (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) (i : Fin 4) :
    yy a₀ A b₀ B (x + e i : Box L) 1 = yy a₀ A b₀ B x 1 + stp L A B i 1 := by
  change (((((x + e i : Box L) 1).val : ℕ) : ℝ) - b₀) / B = (((x 1).val : ℝ) - b₀) / B + (if i = 1 then 1 / (B:ℝ) else 0)
  by_cases h : i = 1
  · subst h; rw [add_e_same, val_add_one (w.edge1 x hx), if_pos rfl]; push_cast; ring
  · rw [add_e_other x (Ne.symm h), if_neg h, add_zero]

/-- An angle moves with the site, up to a jump by `π` at the end of the period. -/
theorem angle (x : Box L) (i k : Fin 4) : Real.pi * (((x + e i : Box L) k).val : ℕ) / L k
    = Real.pi * ((x k).val : ℕ) / L k + (if i = k then Real.pi / L k else 0) - (if i = k ∧ x k = -1 then Real.pi else 0) := by
  have hL : (L k : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne (L k)
  by_cases h : i = k
  · subst h
    rw [add_e_same, if_pos rfl]
    by_cases h1 : x i = -1
    · have h2 := val_edge h1
      have h3 : x i + 1 = 0 := by rw [h1]; ring
      rw [h3, ZMod.val_zero, if_pos ⟨rfl, h1⟩]
      have h4 : (((x i).val : ℕ) : ℝ) = L i - 1 := by linarith
      rw [h4]; field_simp; push_cast; ring
    · rw [val_add_one h1, if_neg (fun h => h1 h.2)]; push_cast; ring
  · rw [add_e_other x (Ne.symm h), if_neg h, if_neg (fun h' => h h'.1)]; ring

/-- The coefficients move with the site; the signs of the lines make up for the jumps by `π`. -/
theorem Fv_shift (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) (i a : Fin 4) (v : Fin 4 → ℝ) :
    sgv x i a * Fv a (yy a₀ A b₀ B (x + e i) + v) = Fv a (yy a₀ A b₀ B x + stp L A B i + v) := by
  have h1 : (yy a₀ A b₀ B (x + e i) + v) 1 = (yy a₀ A b₀ B x + stp L A B i + v) 1 := by
    simp only [Pi.add_apply]; rw [yy1 w hx]
  have h2 : (yy a₀ A b₀ B (x + e i) + v) 2
      = (yy a₀ A b₀ B x + stp L A B i + v) 2 - (if i = 2 ∧ x 2 = -1 then Real.pi else 0) := by
    have := angle x i 2
    have e1 : yy a₀ A b₀ B (x + e i : Box L) 2 = Real.pi * (((x + e i : Box L) 2).val : ℕ) / L 2 := rfl
    have e2 : yy a₀ A b₀ B x 2 = Real.pi * ((x 2).val : ℕ) / L 2 := rfl
    have e3 : stp L A B i 2 = if i = 2 then Real.pi / L 2 else 0 := rfl
    simp only [Pi.add_apply]
    rw [e1, e2, e3, this]; ring
  have h3 : (yy a₀ A b₀ B (x + e i) + v) 3
      = (yy a₀ A b₀ B x + stp L A B i + v) 3 - (if i = 3 ∧ x 3 = -1 then Real.pi else 0) := by
    have := angle x i 3
    have e1 : yy a₀ A b₀ B (x + e i : Box L) 3 = Real.pi * (((x + e i : Box L) 3).val : ℕ) / L 3 := rfl
    have e2 : yy a₀ A b₀ B x 3 = Real.pi * ((x 3).val : ℕ) / L 3 := rfl
    have e3 : stp L A B i 3 = if i = 3 then Real.pi / L 3 else 0 := rfl
    simp only [Pi.add_apply]
    rw [e1, e2, e3, this]; ring
  generalize yy a₀ A b₀ B (x + e i) + v = y' at *
  generalize yy a₀ A b₀ B x + stp L A B i + v = y at *
  have s2 : sg x i 2 = if i = 3 ∧ x 3 = -1 then -1 else 1 := by
    unfold sg; congr 1; apply propext; constructor
    · rintro (⟨-, h, -⟩ | ⟨h, -, h'⟩)
      · exact absurd h (by decide)
      · exact ⟨h, h'⟩
    · rintro ⟨h, h'⟩; exact Or.inr ⟨h, rfl, h'⟩
  have s3 : sg x i 3 = if i = 2 ∧ x 2 = -1 then -1 else 1 := by
    unfold sg; congr 1; apply propext; constructor
    · rintro (⟨h, -, h'⟩ | ⟨-, h, -⟩)
      · exact ⟨h, h'⟩
      · exact absurd h (by decide)
    · rintro ⟨h, h'⟩; exact Or.inl ⟨h, rfl, h'⟩
  have c2 : sg x i 3 * Real.cos (y' 2) = Real.cos (y 2) := by
    rw [s3, h2]; split_ifs
    · rw [Real.cos_sub_pi]; ring
    · rw [sub_zero, one_mul]
  have n2 : sg x i 3 * Real.sin (y' 2) = Real.sin (y 2) := by
    rw [s3, h2]; split_ifs
    · rw [Real.sin_sub_pi]; ring
    · rw [sub_zero, one_mul]
  have c3 : sg x i 2 * Real.cos (y' 3) = Real.cos (y 3) := by
    rw [s2, h3]; split_ifs
    · rw [Real.cos_sub_pi]; ring
    · rw [sub_zero, one_mul]
  have n3 : sg x i 2 * Real.sin (y' 3) = Real.sin (y 3) := by
    rw [s2, h3]; split_ifs
    · rw [Real.sin_sub_pi]; ring
    · rw [sub_zero, one_mul]
  fin_cases a
  · change 1 * kc 1 (y' 1) = kc 1 (y 1); rw [h1, one_mul]
  · change sg x i 2 * (ks (y' 1) * Real.cos (y' 3)) = ks (y 1) * Real.cos (y 3); rw [h1, ← c3]; ring
  · change sg x i 3 * (ks (y' 1) * Real.cos (y' 2)) = ks (y 1) * Real.cos (y 2); rw [h1, ← c2]; ring
  · change sg x i 2 * sg x i 3 * (ks (y' 1) * (Real.sin (y' 2) * Real.sin (y' 3))) = ks (y 1) * (Real.sin (y 2) * Real.sin (y 3))
    rw [h1, ← n2, ← n3]; ring

/-- The coefficients are smooth on the scale of the window. -/
theorem Win.sm (w : Win S U A B Λ ρ τ) (a : Fin 4) : Sm (stp L A B) ρ KF (Fv a) := by
  have hB : (0:ℝ) ≤ 1 / (B:ℝ) := by positivity
  have l2 := w.L0 2; have l3 := w.L0 3
  have pi0 := Real.pi_pos
  refine Sm_Fv hB w.rB (fun i => ?_) (fun i => ?_) (fun i => ?_) a
  · change (if i = 1 then 1 / (B:ℝ) else 0) = 0 ∨ (if i = 1 then 1 / (B:ℝ) else 0) = 1 / (B:ℝ)
    split_ifs
    · exact Or.inr rfl
    · exact Or.inl rfl
  · change |if i = 2 then Real.pi / L 2 else 0| ≤ ρ
    split_ifs
    · rw [abs_of_nonneg (by positivity)]; exact w.r2
    · rw [abs_zero]; exact w.rho
  · change |if i = 3 then Real.pi / L 3 else 0| ≤ ρ
    split_ifs
    · rw [abs_of_nonneg (by positivity)]; exact w.r3
    · rw [abs_zero]; exact w.rho

/-! ### The combination and its differences -/

/-- The map before it is normalized. -/
def PP (U : Field L) (a₀ A b₀ B : ℕ) (x : Box L) : ℍ[ℝ] := comb U (fun a => Fv a (yy a₀ A b₀ B x)) x

theorem PP_low (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) : 1/2 ≤ ‖PP U a₀ A b₀ B x‖ := by
  have h := comb_low w.thick w.t0 w.small hx (f := fun a => Fv a (yy a₀ A b₀ B x)) (fun a => (w.sm a).le _) (Fv_low _)
  have h1 : (L 3 : ℝ) * (L 2 * τ) ≤ Λ ^ 2 * τ := by
    have l2 := w.L0 2; have l3 := w.L0 3; have hl := w.lam
    have := mul_le_mul w.l3 w.l2 l2.le (by linarith)
    calc (L 3 : ℝ) * (L 2 * τ) = L 3 * L 2 * τ := by ring
      _ ≤ Λ * Λ * τ := mul_le_mul_of_nonneg_right this w.t0
      _ = Λ ^ 2 * τ := by ring
  have h2 := w.lt
  unfold PP; linarith

theorem PP_ne (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) : PP U a₀ A b₀ B x ≠ 0 := by
  intro h; have := PP_low (a₀ := a₀) (b₀ := b₀) w hx; rw [h, norm_zero] at this; linarith

/-- The transported value is the value at the shifted coordinates. -/
theorem PP_tr (w : Win S U A B Λ ρ τ) {x : Box L} {i : Fin 4} (hx : x ∈ S) (hi : x + e i ∈ S) (v : Fin 4 → ℝ) :
    ‖tr U x i (comb U (fun a => Fv a (yy a₀ A b₀ B (x + e i) + v)) (x + e i))
      - comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B i + v)) x‖ ≤ 4 * (Λ * τ) := by
  have h := comb_shift w.thick w.t0 w.small w.l2 w.l3 hx hi (f := fun a => Fv a (yy a₀ A b₀ B (x + e i) + v))
    (fun a => (w.sm a).le _)
  have h2 : (fun a => sgv x i a * Fv a (yy a₀ A b₀ B (x + e i) + v)) = fun a => Fv a (yy a₀ A b₀ B x + stp L A B i + v) := by
    funext a; exact Fv_shift w hx i a v
  rwa [h2] at h

theorem PP_tr0 (w : Win S U A B Λ ρ τ) {x : Box L} {i : Fin 4} (hx : x ∈ S) (hi : x + e i ∈ S) :
    ‖tr U x i (PP U a₀ A b₀ B (x + e i)) - comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B i)) x‖ ≤ 4 * (Λ * τ) := by
  have h := PP_tr (a₀ := a₀) (b₀ := b₀) w hx hi 0
  simp only [add_zero] at h
  exact h

/-- First differences. -/
theorem PP_one (w : Win S U A B Λ ρ τ) {x : Box L} {i : Fin 4} (hx : x ∈ S) (hi : x + e i ∈ S) :
    ‖tr U x i (PP U a₀ A b₀ B (x + e i)) - PP U a₀ A b₀ B x‖ ≤ 4 * (Λ * τ) + 4 * (KF * ρ) := by
  have h1 := PP_tr0 (a₀ := a₀) (b₀ := b₀) w hx hi
  have h2 : ‖comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B i)) x - PP U a₀ A b₀ B x‖ ≤ 4 * (KF * ρ) := by
    unfold PP; rw [comb_sub]; exact comb_norm U _ x fun a => (w.sm a).d1 _ i
  have h3 := norm_add_le (tr U x i (PP U a₀ A b₀ B (x + e i)) - comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B i)) x)
    (comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B i)) x - PP U a₀ A b₀ B x)
  rw [sub_add_sub_cancel] at h3
  linarith

/-- Second differences. -/
theorem PP_two (w : Win S U A B Λ ρ τ) {x : Box L} {i j : Fin 4} (hx : x ∈ S) (hi : x + e i ∈ S) (hj : x + e j ∈ S)
    (hji : x + e j + e i ∈ S) :
    ‖(tr U x j (tr U (x + e j : Box L) i (PP U a₀ A b₀ B (x + e j + e i))) - tr U x j (PP U a₀ A b₀ B (x + e j)))
      - (tr U x i (PP U a₀ A b₀ B (x + e i)) - PP U a₀ A b₀ B x)‖ ≤ 16 * (Λ * τ) + 4 * (KF * ρ ^ 2) := by
  have a1 := PP_tr0 (a₀ := a₀) (b₀ := b₀) w hj hji
  have a2 := PP_tr (a₀ := a₀) (b₀ := b₀) w hx hj (stp L A B i)
  have a3 := PP_tr0 (a₀ := a₀) (b₀ := b₀) w hx hj
  have a4 := PP_tr0 (a₀ := a₀) (b₀ := b₀) w hx hi
  rw [← tr_norm U x j, tr_sub] at a1
  have a5 : ‖(comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B j + stp L A B i)) x - comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B j)) x)
      - (comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B i)) x - PP U a₀ A b₀ B x)‖ ≤ 4 * (KF * ρ ^ 2) := by
    unfold PP; rw [comb_sub, comb_sub, comb_sub]
    refine comb_norm U _ x fun a => ?_
    have := (w.sm a).d2 (yy a₀ A b₀ B x) j i
    have e1 : Fv a (yy a₀ A b₀ B x + stp L A B j + stp L A B i) - Fv a (yy a₀ A b₀ B x + stp L A B j)
        - (Fv a (yy a₀ A b₀ B x + stp L A B i) - Fv a (yy a₀ A b₀ B x))
        = Fv a (yy a₀ A b₀ B x + stp L A B j + stp L A B i) - Fv a (yy a₀ A b₀ B x + stp L A B j)
          - Fv a (yy a₀ A b₀ B x + stp L A B i) + Fv a (yy a₀ A b₀ B x) := by ring
    rw [e1]; exact this
  generalize tr U x j (tr U (x + e j : Box L) i (PP U a₀ A b₀ B (x + e j + e i))) = T at *
  generalize tr U x j (comb U (fun a => Fv a (yy a₀ A b₀ B (x + e j) + stp L A B i)) (x + e j)) = T' at *
  generalize comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B j + stp L A B i)) x = T'' at *
  generalize tr U x j (PP U a₀ A b₀ B (x + e j)) = Pj at *
  generalize comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B j)) x = Pj' at *
  generalize tr U x i (PP U a₀ A b₀ B (x + e i)) = Pi at *
  generalize comb U (fun a => Fv a (yy a₀ A b₀ B x + stp L A B i)) x = Pi' at *
  generalize PP U a₀ A b₀ B x = P at *
  have e2 : T - Pj - (Pi - P) = ((T - T') + (T' - T'') + -(Pj - Pj')) + (-(Pi - Pi') + (T'' - Pj' - (Pi' - P))) := by abel
  rw [e2]
  have s1 := norm_add_le ((T - T') + (T' - T'') + -(Pj - Pj')) (-(Pi - Pi') + (T'' - Pj' - (Pi' - P)))
  have s2 := norm_add₃_le (a := T - T') (b := T' - T'') (c := -(Pj - Pj'))
  have s3 := norm_add_le (-(Pi - Pi')) (T'' - Pj' - (Pi' - P))
  rw [norm_neg] at s2 s3
  linarith

/-! ### The links `h` -/

/-- The map into the unit quaternions. -/
def Om (U : Field L) (a₀ A b₀ B : ℕ) (x : Box L) : ℍ[ℝ] := nz (PP U a₀ A b₀ B x)

/-- The pure gauge links, relative to the field. -/
def hh (U : Field L) (a₀ A b₀ B : ℕ) (x : Box L) (i : Fin 4) : ℍ[ℝ] :=
  star (Om U a₀ A b₀ B x) * tr U x i (Om U a₀ A b₀ B (x + e i))

theorem Om_norm (w : Win S U A B Λ ρ τ) {x : Box L} (hx : x ∈ S) : ‖Om U a₀ A b₀ B x‖ = 1 := norm_nz (PP_ne w hx)

theorem star_mul_one {q : ℍ[ℝ]} (h : ‖q‖ = 1) : star q * q = 1 := by
  rw [Quaternion.star_mul_self, Quaternion.normSq_eq_norm_mul_self, h]; simp
theorem mul_star_one {q : ℍ[ℝ]} (h : ‖q‖ = 1) : q * star q = 1 := by
  rw [Quaternion.self_mul_star, Quaternion.normSq_eq_norm_mul_self, h]; simp

theorem hh_norm (w : Win S U A B Λ ρ τ) {x : Box L} {i : Fin 4} (hx : x ∈ S) (hi : x + e i ∈ S) :
    ‖hh U a₀ A b₀ B x i‖ = 1 := by
  unfold hh; rw [norm_mul, Quaternion.norm_star, tr_norm, Om_norm w hx, Om_norm w hi, one_mul]

omit [∀ i, NeZero (L i)] in
theorem tr_nz (U : Field L) (x : Box L) (i : Fin 4) (q : ℍ[ℝ]) : tr U x i (nz q) = nz (tr U x i q) := by
  unfold nz; rw [tr_smul, tr_norm]

theorem inv_low {p : ℍ[ℝ]} (hp : 1/2 ≤ ‖p‖) : ‖p⁻¹‖ ≤ 2 := by
  have np : 0 < ‖p‖ := by linarith
  rw [norm_inv, inv_le_comm₀ np (by norm_num)]; linarith

/-- `p⁻¹ q` is near 1. -/
theorem quot_near {p q : ℍ[ℝ]} {D : ℝ} (hp : 1/2 ≤ ‖p‖) (hd : ‖q - p‖ ≤ D) : ‖p⁻¹ * q - 1‖ ≤ 2 * D := by
  have np : p ≠ 0 := by intro h; rw [h, norm_zero] at hp; linarith
  have e1 : p⁻¹ * q - 1 = p⁻¹ * (q - p) := by rw [mul_sub, inv_mul_cancel₀ np]
  rw [e1, norm_mul]
  exact mul_le_mul (inv_low hp) hd (norm_nonneg _) (by norm_num)

theorem hh_near (w : Win S U A B Λ ρ τ) {D : ℝ} (hD : 4 * (Λ * τ) + 4 * (KF * ρ) ≤ D) (hD1 : D ≤ 1/4) {x : Box L} {i : Fin 4}
    (hx : x ∈ S) (hi : x + e i ∈ S) : ‖hh U a₀ A b₀ B x i - 1‖ ≤ 8 * D := by
  have p1 := PP_low (a₀ := a₀) (b₀ := b₀) w hx
  have q1 := PP_low (a₀ := a₀) (b₀ := b₀) w hi
  have q2 : tr U x i (PP U a₀ A b₀ B (x + e i)) ≠ 0 := by
    intro h; have := tr_norm U x i (PP U a₀ A b₀ B (x + e i)); rw [h, norm_zero] at this; linarith
  have d := (PP_one (a₀ := a₀) (b₀ := b₀) w hx hi).trans hD
  unfold hh Om
  rw [tr_nz, nz_quot (PP_ne w hx) q2]
  have n := quot_near p1 d
  have l : 1/2 ≤ ‖(PP U a₀ A b₀ B x)⁻¹ * tr U x i (PP U a₀ A b₀ B (x + e i))‖ := by
    have := norm_sub_norm_le (1:ℍ[ℝ]) ((PP U a₀ A b₀ B x)⁻¹ * tr U x i (PP U a₀ A b₀ B (x + e i)))
    rw [norm_one, norm_sub_rev] at this; linarith
  have := nz_near l (by rw [norm_one]; norm_num : 1/2 ≤ ‖(1:ℍ[ℝ])‖)
  rw [nz_one] at this
  linarith

/-- `h` changes slowly from site to site. -/
theorem hh_slow (w : Win S U A B Λ ρ τ) {D D' : ℝ} (hD : 4 * (Λ * τ) + 4 * (KF * ρ) ≤ D) (hD1 : D ≤ 1/4)
    (hD' : 16 * (Λ * τ) + 4 * (KF * ρ ^ 2) ≤ D') {x : Box L} {i j : Fin 4}
    (hx : x ∈ S) (hi : x + e i ∈ S) (hj : x + e j ∈ S) (hji : x + e j + e i ∈ S) :
    ‖tr U x j (hh U a₀ A b₀ B (x + e j : Box L) i) - hh U a₀ A b₀ B x i‖ ≤ 8 * D' + 16 * D ^ 2 := by
  have p1 := PP_low (a₀ := a₀) (b₀ := b₀) w hx
  have p2 := PP_low (a₀ := a₀) (b₀ := b₀) w hj
  have q1 := PP_low (a₀ := a₀) (b₀ := b₀) w hi
  have q2 := PP_low (a₀ := a₀) (b₀ := b₀) w hji
  have d1 := (PP_one (a₀ := a₀) (b₀ := b₀) w hx hi).trans hD
  have d2 := (PP_one (a₀ := a₀) (b₀ := b₀) w hx hj).trans hD
  have d3 := (PP_one (a₀ := a₀) (b₀ := b₀) w hj hji).trans hD
  have d4 := (PP_two (a₀ := a₀) (b₀ := b₀) w hx hi hj hji).trans hD'
  rw [← tr_norm U x j, tr_sub] at d3
  rw [← tr_norm U x j] at p2
  rw [← tr_norm U x i] at q1
  rw [← tr_norm U (x + e j : Box L) i, ← tr_norm U x j] at q2
  have ne (q : ℍ[ℝ]) (h : 1/2 ≤ ‖q‖) : q ≠ 0 := by intro h0; rw [h0, norm_zero] at h; linarith
  have h1 : tr U x j (hh U a₀ A b₀ B (x + e j : Box L) i)
      = nz ((tr U x j (PP U a₀ A b₀ B (x + e j)))⁻¹ * tr U x j (tr U (x + e j : Box L) i (PP U a₀ A b₀ B (x + e j + e i)))) := by
    unfold hh Om
    rw [tr_mul, tr_star, tr_nz, tr_nz, tr_nz, nz_quot (ne _ p2) (ne _ q2)]
  have h2 : hh U a₀ A b₀ B x i = nz ((PP U a₀ A b₀ B x)⁻¹ * tr U x i (PP U a₀ A b₀ B (x + e i))) := by
    unfold hh Om; rw [tr_nz, nz_quot (ne _ p1) (ne _ q1)]
  rw [h1, h2]
  generalize PP U a₀ A b₀ B x = p at *
  generalize tr U x i (PP U a₀ A b₀ B (x + e i)) = q at *
  generalize tr U x j (PP U a₀ A b₀ B (x + e j)) = p' at *
  generalize tr U x j (tr U (x + e j : Box L) i (PP U a₀ A b₀ B (x + e j + e i))) = q' at *
  have low (r s : ℍ[ℝ]) (hr : 1/2 ≤ ‖r‖) (hd : ‖s - r‖ ≤ D) : 1/2 ≤ ‖r⁻¹ * s‖ := by
    have n := quot_near hr hd
    have := norm_sub_norm_le (1:ℍ[ℝ]) (r⁻¹ * s)
    rw [norm_one, norm_sub_rev] at this; linarith
  refine (nz_near (low p' q' p2 d3) (low p q p1 d1)).trans ?_
  have np := ne _ p1; have np' := ne _ p2
  have e1 : p'⁻¹ * q' - p⁻¹ * q = p'⁻¹ * ((q' - p') - (q - p)) + p'⁻¹ * (p - p') * (p⁻¹ * (q - p)) := by
    have a1 : p'⁻¹ * p' = 1 := inv_mul_cancel₀ np'
    have a2 : p⁻¹ * p = 1 := inv_mul_cancel₀ np
    have a3 : p * p⁻¹ = 1 := mul_inv_cancel₀ np
    have b1 : p'⁻¹ * ((q' - p') - (q - p)) = p'⁻¹ * q' - 1 - p'⁻¹ * (q - p) := by
      rw [mul_sub, mul_sub, a1]
    have b2 : p'⁻¹ * (p - p') * (p⁻¹ * (q - p)) = p'⁻¹ * (q - p) - p⁻¹ * (q - p) := by
      rw [mul_sub p'⁻¹ p p', a1, sub_mul, one_mul, mul_assoc, ← mul_assoc p, a3, one_mul]
    have b3 : p⁻¹ * (q - p) = p⁻¹ * q - 1 := by rw [mul_sub, a2]
    rw [b1, b2, b3]; abel
  rw [e1]
  have i1 := inv_low p1; have i2 := inv_low p2
  have D0 : 0 ≤ D := (norm_nonneg _).trans d1
  have n1 : ‖p'⁻¹ * ((q' - p') - (q - p))‖ ≤ 2 * D' := by
    rw [norm_mul]; exact mul_le_mul i2 d4 (norm_nonneg _) (by norm_num)
  have n2 : ‖p'⁻¹ * (p - p') * (p⁻¹ * (q - p))‖ ≤ (2 * D) * (2 * D) := by
    rw [norm_mul, norm_mul, norm_mul]
    rw [norm_sub_rev] at d2
    exact mul_le_mul (mul_le_mul i2 d2 (norm_nonneg _) (by norm_num)) (mul_le_mul i1 d1 (norm_nonneg _) (by norm_num))
      (by positivity) (by positivity)
  have n3 := norm_add_le (p'⁻¹ * ((q' - p') - (q - p))) (p'⁻¹ * (p - p') * (p⁻¹ * (q - p)))
  nlinarith

/-- The plaquette of `h` is that of the field, conjugated by `Ω`. -/
theorem hh_flat (w : Win S U A B Λ ρ τ) {x : Box L} {i j : Fin 4} (hi : x + e i ∈ S) (hj : x + e j ∈ S)
    (hij : x + e i + e j ∈ S) (t : ℝ) :
    hh U a₀ A b₀ B x i * tr U x i (hh U a₀ A b₀ B (x + e i : Box L) j) * (t • qt (plaq U x i j))
      * star (tr U x j (hh U a₀ A b₀ B (x + e j : Box L) i)) * star (hh U a₀ A b₀ B x j)
      = star (Om U a₀ A b₀ B x) * (t • qt (plaq U x i j)) * Om U a₀ A b₀ B x := by
  have hc : x + e j + e i = x + e i + e j := add_right_comm x (e j) (e i)
  have o1 := mul_star_one (Om_norm (a₀ := a₀) (b₀ := b₀) w hi)
  have o2 := mul_star_one (Om_norm (a₀ := a₀) (b₀ := b₀) w hj)
  have o3 := mul_star_one (Om_norm (a₀ := a₀) (b₀ := b₀) w hij)
  have u1 (u : SU2) : star (qt u) * qt u = 1 := star_mul_one (norm_qt u)
  have u2 (u : SU2) : qt u * star (qt u) = 1 := mul_star_one (norm_qt u)
  unfold hh plaq tr
  rw [hc]
  simp only [qt_mul, qt_inv, star_mul, star_star, mul_smul_comm, smul_mul_assoc]
  congr 1
  generalize Om U a₀ A b₀ B x = o at *
  generalize Om U a₀ A b₀ B (x + e i) = oi at *
  generalize Om U a₀ A b₀ B (x + e j) = oj at *
  generalize Om U a₀ A b₀ B (x + e i + e j) = oij at *
  have h1 := u1 (U (x, i)); have h2 := u1 (U (x + e i, j)); have h3 := u1 (U (x, j)); have h4 := u1 (U (x + e j, i))
  generalize qt (U (x, i)) = a at *
  generalize qt (U (x + e i, j)) = b at *
  generalize qt (U (x, j)) = c at *
  generalize qt (U (x + e j, i)) = d at *
  calc star o * (a * oi * star a) * (a * (star oi * (b * oij * star b)) * star a) * (a * b * star d * star c)
        * (c * (d * (star oij * star d) * oj * star c)) * (c * (star oj * star c) * o)
      = star o * a * oi * (star a * a) * star oi * b * oij * star b * (star a * a) * b * star d * (star c * c) * d
          * star oij * star d * oj * (star c * c) * star oj * star c * o := by noncomm_ring
    _ = star o * a * (oi * star oi) * b * oij * (star b * b) * (star d * d) * star oij * star d * (oj * star oj) * star c * o := by
        rw [h1, h3]; noncomm_ring
    _ = star o * a * b * (oij * star oij) * star d * star c * o := by rw [o1, h2, h4, o2]; noncomm_ring
    _ = star o * (a * b * star d * star c) * o := by rw [o3]; noncomm_ring

end YMR110sd
#print axioms YMR110sd.hh_slow
#print axioms YMR110sd.hh_flat
