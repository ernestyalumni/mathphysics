import Flat
import SheetCover
/-!
# YM-R110x, for Section 6: covariant shifts on the boxes, plane waves, determinants

`Vx P L`: the sites of a finite family `P` of boxes with the sides `L`.  A function with three colours on the sites is
moved by one step `d` of the lattice with `sft d`; when the step crosses a last layer, the colours get the signs of the
twisted background (`tsgn`).

* `psi κ`: the plane waves, `κ` = (box, colour, momentum); `sft_psi`: they are eigenfunctions of all steps;
* `ip_psi`: they are orthogonal;
* `det_modes`: the determinant of `Mᵀ M` for a real matrix `M` that is diagonal on the plane waves.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open Matrix
open YM (Signed)
open YM.Lattice (Step Walk posDir negDir PlaqAxes square)
open scoped BigOperators ComplexConjugate

section Operators
/-- The sites of a family of boxes. -/
abbrev Vx (P : Type) (L : Fin 4 → ℕ) := P × Box L
/-- The links. -/
abbrev Lk (P : Type) (L : Fin 4 → ℕ) := Vx P L × Fin 4
/-- Functions with three colours on the sites. -/
abbrev Fn (P : Type) (L : Fin 4 → ℕ) (𝕜 : Type) := Vx P L × Fin 3 → 𝕜
/-- Functions with three colours on the links. -/
abbrev Gf (P : Type) (L : Fin 4 → ℕ) (𝕜 : Type) := Lk P L × Fin 3 → 𝕜

variable {P : Type} {L : Fin 4 → ℕ} {𝕜 : Type} [RCLike 𝕜]

/-- The displacement of a step. -/
def dv (d : Step) : Box L := if d.neg then -e d.dir else e d.dir
/-- The signs of the colours for a step that starts at `x`. -/
def ds (d : Step) (x : Box L) (a : Fin 3) : ℝ := if d.neg then tsgn (x - e d.dir) d.dir a else tsgn x d.dir a

theorem ds_sq (d : Step) (x : Box L) (a : Fin 3) : ds d x a * ds d x a = 1 := by
  unfold ds; split_ifs <;> exact tsgn_sq _ _ _
theorem abs_ds (d : Step) (x : Box L) (a : Fin 3) : |ds d x a| = 1 := by
  unfold ds; split_ifs <;> exact abs_tsgn _ _ _

/-- The covariant shift by one step. -/
def sft (d : Step) : Fn P L 𝕜 →ₗ[𝕜] Fn P L 𝕜 where
  toFun v q := ((ds d q.1.2 q.2 : ℝ) : 𝕜) * v ((q.1.1, q.1.2 + dv d), q.2)
  map_add' u v := by funext q; simp [mul_add]
  map_smul' c v := by funext q; simp [mul_left_comm]

theorem sft_apply (d : Step) (v : Fn P L 𝕜) (q) :
    sft d v q = ((ds d q.1.2 q.2 : ℝ) : 𝕜) * v ((q.1.1, q.1.2 + dv d), q.2) := rfl

theorem sft_rev (d : Step) (v : Fn P L 𝕜) : sft d.rev (sft d v) = v := by
  funext ⟨⟨p, x⟩, a⟩
  rw [sft_apply, sft_apply]
  obtain ⟨i, b⟩ := d
  have h : x + dv (Step.rev ⟨i, b⟩) + dv ⟨i, b⟩ = x := by cases b <;> simp [dv, Step.rev]
  have h2 : ds (Step.rev ⟨i, b⟩) x a = ds ⟨i, b⟩ (x + dv (Step.rev ⟨i, b⟩)) a := by
    cases b <;> simp [ds, dv, Step.rev, sub_eq_add_neg]
  simp only [h]
  rw [h2, ← mul_assoc, ← RCLike.ofReal_mul, ds_sq, RCLike.ofReal_one, one_mul]

/-- The shift along a walk. -/
def sfw : Walk → (Fn P L 𝕜 →ₗ[𝕜] Fn P L 𝕜)
  | [] => LinearMap.id
  | d :: w => (sft d).comp (sfw w)

/-- The component in one direction. -/
def cmp (j : Fin 4) : Gf P L 𝕜 →ₗ[𝕜] Fn P L 𝕜 where
  toFun y q := y ((q.1, j), q.2)
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

/-- The linear coordinate of one step of a walk. -/
def lin1 (d : Step) : Gf P L 𝕜 →ₗ[𝕜] Fn P L 𝕜 := if d.neg then -(sft d).comp (cmp d.dir) else cmp d.dir

/-- The linear part of the transport along a walk. -/
def linw : Walk → (Gf P L 𝕜 →ₗ[𝕜] Fn P L 𝕜)
  | [] => 0
  | d :: w => lin1 d + (sft d).comp (linw w)

/-- The covariant gradient and minus its adjoint. -/
def grd : Fn P L 𝕜 →ₗ[𝕜] Gf P L 𝕜 where
  toFun v i := sft (posDir i.1.2) v (i.1.1, i.2) - v (i.1.1, i.2)
  map_add' u v := by funext i; simp only [map_add, Pi.add_apply]; ring
  map_smul' c v := by funext i; simp only [map_smul, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; ring
def dst : Gf P L 𝕜 →ₗ[𝕜] Fn P L 𝕜 := ∑ j, ((sft (negDir j) : Fn P L 𝕜 →ₗ[𝕜] Fn P L 𝕜) - LinearMap.id).comp (cmp j)

theorem cmp_grd (j : Fin 4) (v : Fn P L 𝕜) : cmp j (grd v) = sft (posDir j) v - v := rfl
theorem dst_apply (y : Gf P L 𝕜) (q) : dst y q = ∑ j, (sft (negDir j) (cmp j y) q - cmp j y q) := by
  unfold dst; simp

/-! Real functions as complex functions -/

def cx {ι : Type} (v : ι → ℝ) : ι → ℂ := fun i => (v i : ℂ)

theorem sft_cx (d : Step) (v : Fn P L ℝ) : sft d (cx v) = cx (sft d v) := by
  funext q; simp only [sft_apply, cx]; push_cast; rfl
theorem sfw_cx (w : Walk) (v : Fn P L ℝ) : sfw w (cx v) = cx (sfw w v) := by
  induction w with
  | nil => rfl
  | cons d w ih =>
    change sft d (sfw w (cx v)) = cx (sft d (sfw w v))
    rw [ih, sft_cx]
theorem cmp_cx (j : Fin 4) (y : Gf P L ℝ) : cmp j (cx y) = cx (cmp j y) := rfl
theorem cx_add {ι : Type} (u v : ι → ℝ) : cx (u + v) = cx u + cx v := by funext i; simp [cx]
theorem cx_neg {ι : Type} (u : ι → ℝ) : cx (-u) = -cx u := by funext i; simp [cx]
theorem cx_sub {ι : Type} (u v : ι → ℝ) : cx (u - v) = cx u - cx v := by funext i; simp [cx]
theorem lin1_cx (d : Step) (y : Gf P L ℝ) : lin1 d (cx y) = cx (lin1 d y) := by
  unfold lin1
  split_ifs
  · change -(sft d (cmp d.dir (cx y))) = cx (-(sft d (cmp d.dir y)))
    rw [cmp_cx, sft_cx, cx_neg]
  · rfl
theorem linw_cx (w : Walk) (y : Gf P L ℝ) : linw w (cx y) = cx (linw w y) := by
  induction w with
  | nil => funext q; simp [linw, cx]
  | cons d w ih =>
    change lin1 d (cx y) + sft d (linw w (cx y)) = cx (lin1 d y + sft d (linw w y))
    rw [ih, sft_cx, lin1_cx, cx_add]
theorem dst_cx (y : Gf P L ℝ) : dst (cx y) = cx (dst y) := by
  funext q
  rw [dst_apply]
  change _ = ((dst y q : ℝ) : ℂ)
  rw [dst_apply, Complex.ofReal_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [cmp_cx, sft_cx, Complex.ofReal_sub]; rfl
theorem grd_cx (v : Fn P L ℝ) : grd (cx v) = cx (grd v) := by
  funext i
  change sft _ (cx v) _ - cx v _ = ((_ : ℝ) : ℂ)
  rw [sft_cx]
  exact (Complex.ofReal_sub _ _).symm
end Operators

/-! ### Plane waves -/
section Waves
variable {P : Type} {L : Fin 4 → ℕ}

/-- The parity of the momentum in the direction `j` for the colour `a`. -/
def hs : Fin 4 → Fin 3 → ℕ := ![fun _ => 0, fun _ => 0, ![0, 1, 1], ![1, 0, 1]]
theorem wsgn_hs (j : Fin 4) (a : Fin 3) : wsgn j a = (-1) ^ hs j a := by
  fin_cases j <;> fin_cases a <;> simp [wsgn, hs]

/-- Box, colour, momentum. -/
abbrev Mo (P : Type) (L : Fin 4 → ℕ) := P × Fin 3 × Box L

def mom (κ : Mo P L) (j : Fin 4) : ℝ := Real.pi * (2 * ((κ.2.2 j).val : ℝ) + hs j κ.2.1) / L j

/-- The eigenvalue of a step. -/
def ch (κ : Mo P L) (d : Step) : ℂ := Complex.exp (Complex.I * ((if d.neg then -mom κ d.dir else mom κ d.dir : ℝ) : ℂ))

theorem ch_ne (κ : Mo P L) (d : Step) : ch κ d ≠ 0 := Complex.exp_ne_zero _
theorem ch_rev (κ : Mo P L) (d : Step) : ch κ d.rev = (ch κ d)⁻¹ := by
  unfold ch
  rw [← Complex.exp_neg]
  obtain ⟨i, b⟩ := d
  cases b <;> simp [Step.rev]
theorem conj_ch (κ : Mo P L) (d : Step) : conj (ch κ d) = (ch κ d)⁻¹ := by
  unfold ch
  rw [← Complex.exp_conj, ← Complex.exp_neg]
  congr 1
  rw [map_mul, Complex.conj_I, Complex.conj_ofReal]; ring

variable [DecidableEq P] [∀ i, NeZero (L i)]

/-- The plane wave. -/
def psi (κ : Mo P L) : Fn P L ℂ := fun q =>
  if q.1.1 = κ.1 ∧ q.2 = κ.2.1 then Complex.exp (Complex.I * ∑ j, (mom κ j : ℂ) * ((q.1.2 j).val : ℂ)) else 0

omit [DecidableEq P] in
theorem wall_phase (κ : Mo P L) (j : Fin 4) :
    Complex.exp (Complex.I * ((mom κ j : ℂ) * (L j : ℂ))) = ((wsgn j κ.2.1 : ℝ) : ℂ) := by
  have hL : ((L j : ℕ) : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne (L j)
  have h : Complex.I * ((mom κ j : ℂ) * (L j : ℂ)) =
      ((κ.2.2 j).val : ℕ) * (2 * Real.pi * Complex.I) + (hs j κ.2.1 : ℕ) * (Real.pi * Complex.I) := by
    unfold mom; push_cast; field_simp
  rw [h, Complex.exp_add, Complex.exp_nat_mul, Complex.exp_two_pi_mul_I, one_pow, one_mul, Complex.exp_nat_mul,
    Complex.exp_pi_mul_I, wsgn_hs]
  push_cast; rfl

omit [DecidableEq P] in
theorem step_phase (κ : Mo P L) (j : Fin 4) (z : ZMod (L j)) (t : ℝ) (ht : t = if z = -1 then wsgn j κ.2.1 else 1) :
    (t : ℂ) * Complex.exp (Complex.I * ((mom κ j : ℂ) * (((z + 1).val : ℕ) : ℂ))) =
      Complex.exp (Complex.I * (mom κ j : ℂ)) * Complex.exp (Complex.I * ((mom κ j : ℂ) * ((z.val : ℕ) : ℂ))) := by
  rcases YM.Sheets.zval' z with ⟨a1, a2, a3⟩ | ⟨a1, a2⟩
  · rw [ht, if_pos a1, a2, ← wall_phase, ← Complex.exp_add, ← Complex.exp_add]
    congr 1
    have h3 : ((z.val : ℕ) : ℂ) + 1 = (L j : ℂ) := by exact_mod_cast a3
    rw [← h3]; push_cast; ring
  · rw [ht, if_neg a1, a2, ← Complex.exp_add]
    push_cast
    rw [one_mul]; congr 1; ring

theorem sft_pos (κ : Mo P L) (j : Fin 4) : sft (posDir j) (psi κ) = ch κ (posDir j) • psi κ := by
  funext ⟨⟨p, x⟩, a⟩
  rw [sft_apply, Pi.smul_apply, smul_eq_mul]
  have hx : (x + dv (posDir j) : Box L) = x + e j := by simp [dv, posDir]
  have hd : ds (posDir j) x a = tsgn x j a := by simp [ds, posDir]
  have hc : ch κ (posDir j) = Complex.exp (Complex.I * (mom κ j : ℂ)) := by simp [ch, posDir]
  rw [hd, hc]
  simp only [hx]
  unfold psi
  by_cases h : p = κ.1 ∧ a = κ.2.1
  · obtain ⟨hp, ha⟩ := h
    subst hp ha
    simp only [and_self, if_true]
    rw [Finset.mul_sum, Finset.mul_sum, Complex.exp_sum, Complex.exp_sum, Fintype.prod_eq_mul_prod_compl j,
      Fintype.prod_eq_mul_prod_compl j (fun i => Complex.exp (Complex.I * ((mom κ i : ℂ) * ((x i).val : ℂ))))]
    have h1 : ∏ i ∈ ({j} : Finset (Fin 4))ᶜ, Complex.exp (Complex.I * ((mom κ i : ℂ) * (((x + e j : Box L) i).val : ℂ))) =
        ∏ i ∈ ({j} : Finset (Fin 4))ᶜ, Complex.exp (Complex.I * ((mom κ i : ℂ) * ((x i).val : ℂ))) := by
      refine Finset.prod_congr rfl fun i hi => ?_
      rw [Finset.mem_compl, Finset.mem_singleton] at hi
      rw [shift_ne hi]
    have h2 : (x + e j : Box L) j = x j + 1 := by simp [e]
    rw [h1, h2]
    have k := step_phase κ j (x j) (tsgn x j κ.2.1) rfl
    linear_combination (∏ i ∈ ({j} : Finset (Fin 4))ᶜ, Complex.exp (Complex.I * ((mom κ i : ℂ) * ((x i).val : ℂ)))) * k
  · simp only [h, if_false, mul_zero]

theorem sft_psi (κ : Mo P L) (d : Step) : sft d (psi κ) = ch κ d • psi κ := by
  obtain ⟨j, b⟩ := d
  cases b
  · exact sft_pos κ j
  · have h1 := sft_rev (posDir j) (psi κ)
    rw [sft_pos, map_smul] at h1
    have h2 : (posDir j).rev = ⟨j, true⟩ := rfl
    have h3 := ch_rev κ (posDir j)
    rw [h2] at h1 h3
    rw [h3, ← h1, smul_smul]
    simp only [h1]
    rw [inv_mul_cancel₀ (ch_ne _ _), one_smul]

theorem sfw_psi (κ : Mo P L) (w : Walk) : sfw w (psi κ) = (w.map (ch κ)).prod • psi κ := by
  induction w with
  | nil => simp [sfw]
  | cons d w ih =>
    change sft d (sfw w (psi κ)) = _
    rw [ih, map_smul, sft_psi, smul_smul, List.map_cons, List.prod_cons, mul_comm]

/-! ### Orthogonality -/
variable [Fintype P]

def ip (u v : Fn P L ℂ) : ℂ := ∑ q, conj (u q) * v q

omit [DecidableEq P] in
theorem ip_smul (a b : ℂ) (u v : Fn P L ℂ) : ip (a • u) (b • v) = conj a * b * ip u v := by
  unfold ip; rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun q _ => ?_
  simp only [Pi.smul_apply, smul_eq_mul, map_mul]; ring

omit [DecidableEq P] in
theorem ip_sft (d : Step) (u v : Fn P L ℂ) : ip (sft d u) (sft d v) = ip u v := by
  let E : Vx P L × Fin 3 ≃ Vx P L × Fin 3 :=
    Equiv.prodCongr (Equiv.prodCongr (Equiv.refl P) (Equiv.addRight (dv d))) (Equiv.refl _)
  have h := E.sum_comp fun q => conj (u q) * v q
  unfold ip
  rw [← h]
  refine Finset.sum_congr rfl fun q _ => ?_
  rw [sft_apply, sft_apply, map_mul]
  have h1 : conj (((ds d q.1.2 q.2 : ℝ) : ℂ)) = ((ds d q.1.2 q.2 : ℝ) : ℂ) := Complex.conj_ofReal _
  have h2 : ((ds d q.1.2 q.2 : ℝ) : ℂ) * ((ds d q.1.2 q.2 : ℝ) : ℂ) = 1 := by rw [← Complex.ofReal_mul, ds_sq, Complex.ofReal_one]
  change conj (((ds d q.1.2 q.2 : ℝ) : ℂ)) * conj (u (E q)) * (((ds d q.1.2 q.2 : ℝ) : ℂ) * v (E q)) = _
  rw [h1]
  linear_combination (conj (u (E q)) * v (E q)) * h2

omit [DecidableEq P] [Fintype P] in
theorem ch_sep {κ κ' : Mo P L} (ha : κ.2.1 = κ'.2.1) {j : Fin 4} (hj : κ.2.2 j ≠ κ'.2.2 j) :
    conj (ch κ (posDir j)) * ch κ' (posDir j) ≠ 1 := by
  rw [conj_ch, ← ch_rev]
  unfold ch
  rw [← Complex.exp_add]
  intro h
  obtain ⟨m, hm⟩ := Complex.exp_eq_one_iff.1 h
  have hL : ((L j : ℕ) : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne (L j)
  have h1 : Complex.I * (((mom κ' j - mom κ j : ℝ)) : ℂ) = Complex.I * ((m * (2 * Real.pi) : ℝ) : ℂ) := by
    have h3 : Complex.I * (((mom κ' j - mom κ j : ℝ)) : ℂ) = (m : ℂ) * (2 * Real.pi * Complex.I) := by
      rw [← hm]; simp [posDir, Step.rev]; ring
    rw [h3]; push_cast; ring
  have h2 : mom κ' j - mom κ j = m * (2 * Real.pi) := by exact_mod_cast mul_left_cancel₀ Complex.I_ne_zero h1
  unfold mom at h2
  rw [ha] at h2
  have hpi := Real.pi_pos.ne'
  have h3 : ((κ'.2.2 j).val : ℝ) - ((κ.2.2 j).val : ℝ) = m * (L j : ℝ) := by
    field_simp at h2; linarith
  have h4 : ((κ'.2.2 j).val : ℤ) - ((κ.2.2 j).val : ℤ) = m * (L j : ℤ) := by exact_mod_cast h3
  have b1 := ZMod.val_lt (κ.2.2 j)
  have b2 := ZMod.val_lt (κ'.2.2 j)
  have h5 : m = 0 := by
    by_contra hne
    have h6 : 1 ≤ |m| := Int.one_le_abs hne
    have h7 : |((κ'.2.2 j).val : ℤ) - ((κ.2.2 j).val : ℤ)| = |m| * (L j : ℤ) := by rw [h4, abs_mul, Nat.abs_cast]
    have h8 : |((κ'.2.2 j).val : ℤ) - ((κ.2.2 j).val : ℤ)| < (L j : ℤ) := by rw [abs_lt]; constructor <;> omega
    nlinarith
  apply hj
  apply ZMod.val_injective
  rw [h5] at h4; omega

theorem ip_psi (κ κ' : Mo P L) : ip (psi κ) (psi κ') = if κ = κ' then (Fintype.card (Box L) : ℂ) else 0 := by
  by_cases h1 : κ.1 = κ'.1 ∧ κ.2.1 = κ'.2.1
  · by_cases h2 : κ.2.2 = κ'.2.2
    · have h3 : κ = κ' := Prod.ext h1.1 (Prod.ext h1.2 h2)
      subst h3
      rw [if_pos rfl]
      have e1 : ∀ q : Vx P L × Fin 3, conj (psi κ q) * psi κ q = if q.1.1 = κ.1 then (if q.2 = κ.2.1 then 1 else 0) else 0 := by
        intro q
        unfold psi
        by_cases h : q.1.1 = κ.1 ∧ q.2 = κ.2.1
        · simp only [h, and_self, if_true]
          rw [← Complex.exp_conj, ← Complex.exp_add, map_mul, Complex.conj_I, map_sum]
          simp only [map_mul, Complex.conj_ofReal, Complex.conj_natCast]
          rw [neg_mul, neg_add_cancel, Complex.exp_zero]
        · rw [if_neg h]
          simp only [mul_zero]
          split_ifs with a b
          · exact absurd ⟨a, b⟩ h
          · rfl
          · rfl
      unfold ip
      rw [Finset.sum_congr rfl fun q _ => e1 q, Fintype.sum_prod_type, Fintype.sum_prod_type]
      simp
    · obtain ⟨j, hj⟩ := Function.ne_iff.1 h2
      have h4 : ip (psi κ) (psi κ') = conj (ch κ (posDir j)) * ch κ' (posDir j) * ip (psi κ) (psi κ') := by
        conv_lhs => rw [← ip_sft (posDir j), sft_psi, sft_psi, ip_smul]
      have h5 : (1 - conj (ch κ (posDir j)) * ch κ' (posDir j)) * ip (psi κ) (psi κ') = 0 := by linear_combination h4
      rw [if_neg (fun h => h2 (by rw [h]))]
      exact (mul_eq_zero.1 h5).resolve_left (sub_ne_zero.2 (ch_sep h1.2 hj).symm)
  · rw [if_neg (fun h => h1 (by rw [h]; exact ⟨rfl, rfl⟩))]
    unfold ip
    refine Finset.sum_eq_zero fun q _ => ?_
    unfold psi
    by_cases a : q.1.1 = κ.1 ∧ q.2 = κ.2.1
    · have b : ¬(q.1.1 = κ'.1 ∧ q.2 = κ'.2.1) := fun b => h1 ⟨a.1.symm.trans b.1, a.2.symm.trans b.2⟩
      rw [if_neg b, mul_zero]
    · rw [if_neg a, map_zero, zero_mul]

/-! ### Determinants -/

/-- The plane waves as a square matrix `W`: it diagonalizes `Mᵀ M`. -/
theorem modes_key {I D Rw : Type} [Fintype I] [DecidableEq I] [Fintype D] [DecidableEq D] [Fintype Rw]
    (ε : I ≃ (Vx P L × Fin 3) × D) (M : Matrix (Rw × (Vx P L × Fin 3)) I ℝ) (t : Mo P L → Matrix Rw D ℂ)
    (h : ∀ κ d ρ q, ∑ i, (M (ρ, q) i : ℂ) * (if (ε i).2 = d then psi κ (ε i).1 else 0) = t κ ρ d * psi κ q) :
    ∃ (E : I ≃ D × Mo P L) (W : Matrix I I ℂ), Wᴴ * W = (Fintype.card (Box L) : ℂ) • (1 : Matrix I I ℂ) ∧
      Wᴴ * (Mᵀ * M).map (Complex.ofRealHom : ℝ →+* ℂ) * W =
        ((Fintype.card (Box L) : ℂ) • Matrix.blockDiagonal fun κ => (t κ)ᴴ * t κ).submatrix E E := by
  classical
  set V : ℂ := (Fintype.card (Box L) : ℂ) with hV
  have hV0 : V ≠ 0 := by rw [hV]; exact_mod_cast Fintype.card_ne_zero
  let W : Matrix I (D × Mo P L) ℂ := fun i k => if (ε i).2 = k.1 then psi k.2 (ε i).1 else 0
  let Mc : Matrix (Rw × (Vx P L × Fin 3)) I ℂ := fun r i => (M r i : ℂ)
  have h1 : Wᴴ * W = V • (1 : Matrix (D × Mo P L) (D × Mo P L) ℂ) := by
    ext ⟨d, κ⟩ ⟨d', κ'⟩
    rw [Matrix.mul_apply]
    have e1 : ∑ i, Wᴴ (d, κ) i * W i (d', κ') =
        ∑ k : (Vx P L × Fin 3) × D, conj (if k.2 = d then psi κ k.1 else 0) * (if k.2 = d' then psi κ' k.1 else 0) :=
      ε.sum_comp fun k : (Vx P L × Fin 3) × D => conj (if k.2 = d then psi κ k.1 else 0) * (if k.2 = d' then psi κ' k.1 else 0)
    rw [e1, Fintype.sum_prod_type]
    by_cases hd : d = d'
    · subst hd
      have e2 : ∀ q : Vx P L × Fin 3, ∑ d'' : D, conj (if d'' = d then psi κ q else 0) * (if d'' = d then psi κ' q else 0) =
          conj (psi κ q) * psi κ' q := by
        intro q
        rw [Finset.sum_eq_single d]
        · simp
        · intro b _ hb; simp [hb]
        · intro hb; exact absurd (Finset.mem_univ _) hb
      rw [Finset.sum_congr rfl fun q _ => e2 q]
      change ip (psi κ) (psi κ') = _
      rw [ip_psi]
      by_cases hk : κ = κ'
      · subst hk; simp [hV]
      · rw [if_neg hk, Matrix.smul_apply, Matrix.one_apply_ne (fun h => hk (congrArg Prod.snd h)), smul_zero]
    · rw [Matrix.smul_apply, Matrix.one_apply_ne (fun h => hd (congrArg Prod.fst h)), smul_zero]
      refine Finset.sum_eq_zero fun q _ => Finset.sum_eq_zero fun d'' _ => ?_
      by_cases ha : d'' = d
      · rw [if_neg (fun hb => hd (ha.symm.trans hb)), mul_zero]
      · rw [if_neg ha, map_zero, zero_mul]
  have h2 : ∀ ρ q d κ, (Mc * W) (ρ, q) (d, κ) = t κ ρ d * psi κ q := fun ρ q d κ => by
    rw [Matrix.mul_apply]; exact h κ d ρ q
  have h3 : (Mc * W)ᴴ * (Mc * W) = V • Matrix.blockDiagonal fun κ => (t κ)ᴴ * t κ := by
    ext ⟨d, κ⟩ ⟨d', κ'⟩
    rw [Matrix.mul_apply, Fintype.sum_prod_type, Matrix.smul_apply, Matrix.blockDiagonal_apply]
    have e1 : ∀ ρ : Rw, ∑ q, (Mc * W)ᴴ (d, κ) (ρ, q) * (Mc * W) (ρ, q) (d', κ') =
        conj (t κ ρ d) * t κ' ρ d' * ip (psi κ) (psi κ') := by
      intro ρ
      unfold ip
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun q _ => ?_
      rw [Matrix.conjTranspose_apply, h2, h2, Complex.star_def, map_mul]; ring
    rw [Finset.sum_congr rfl fun ρ _ => e1 ρ, ← Finset.sum_mul, ip_psi]
    by_cases hk : κ = κ'
    · subst hk
      simp only [if_true, Matrix.mul_apply, Matrix.conjTranspose_apply, Complex.star_def, smul_eq_mul]
      ring
    · simp only [hk, if_false, mul_zero, smul_zero]
  let g : (Vx P L × Fin 3) × D ≃ D × Mo P L :=
    { toFun := fun k => (k.2, (k.1.1.1, k.1.2, k.1.1.2))
      invFun := fun k => (((k.2.1, k.2.2.2), k.2.2.1), k.1)
      left_inv := fun _ => rfl
      right_inv := fun _ => rfl }
  let E : I ≃ D × Mo P L := ε.trans g
  let W1 : Matrix I I ℂ := W.submatrix id E
  have h4 : W1ᴴ * W1 = V • (1 : Matrix I I ℂ) := by
    have : W1ᴴ * W1 = (Wᴴ * W).submatrix E E := by
      ext a b
      simp only [Matrix.mul_apply, Matrix.submatrix_apply, Matrix.conjTranspose_apply, W1, id]
    rw [this, h1]
    ext a b
    simp only [Matrix.submatrix_apply, Matrix.smul_apply, Matrix.one_apply, E.injective.eq_iff]
  have hstar : Mcᴴ = Mcᵀ := by
    ext i r; rw [Matrix.conjTranspose_apply, Matrix.transpose_apply]; exact Complex.conj_ofReal _
  have h5 : W1ᴴ * (Mcᵀ * Mc) * W1 = (V • Matrix.blockDiagonal fun κ => (t κ)ᴴ * t κ).submatrix E E := by
    rw [← h3]
    have : ((Mc * W)ᴴ * (Mc * W)).submatrix E E = (Wᴴ.submatrix E id) * (Mcᴴ * Mc) * (W.submatrix id E) := by
      rw [Matrix.conjTranspose_mul]
      ext a b
      simp only [Matrix.submatrix_apply, Matrix.mul_assoc]
      rw [Matrix.mul_apply, Matrix.mul_apply]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [Matrix.submatrix_apply]
      congr 1
    rw [this, hstar]; rfl
  have d5 : Mcᵀ * Mc = (Mᵀ * M).map (Complex.ofRealHom : ℝ →+* ℂ) := by
    ext a b
    simp only [Matrix.mul_apply, Matrix.transpose_apply, Matrix.map_apply, map_sum, map_mul]
    rfl
  exact ⟨E, W1, h4, by rw [← d5]; exact h5⟩

/-- The determinant of `Mᵀ M` for a real matrix `M` that is diagonal on the plane waves. -/
theorem det_modes {I D Rw : Type} [Fintype I] [DecidableEq I] [Fintype D] [DecidableEq D] [Fintype Rw]
    (ε : I ≃ (Vx P L × Fin 3) × D) (M : Matrix (Rw × (Vx P L × Fin 3)) I ℝ) (t : Mo P L → Matrix Rw D ℂ)
    (h : ∀ κ d ρ q, ∑ i, (M (ρ, q) i : ℂ) * (if (ε i).2 = d then psi κ (ε i).1 else 0) = t κ ρ d * psi κ q) :
    (((Mᵀ * M).det : ℝ) : ℂ) = ∏ κ, ((t κ)ᴴ * t κ).det := by
  classical
  have hV0 : (Fintype.card (Box L) : ℂ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  obtain ⟨E, W1, h4, h5⟩ := modes_key ε M t h
  have d1 := congrArg Matrix.det h4
  have d2 := congrArg Matrix.det h5
  rw [Matrix.det_mul, Matrix.det_smul, Matrix.det_one, mul_one] at d1
  rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_submatrix_equiv_self, Matrix.det_smul, Matrix.det_blockDiagonal,
    ← Fintype.card_congr E] at d2
  have d3 : (Fintype.card (Box L) : ℂ) ^ Fintype.card I * ((Mᵀ * M).map (Complex.ofRealHom : ℝ →+* ℂ)).det =
      (Fintype.card (Box L) : ℂ) ^ Fintype.card I * ∏ κ, ((t κ)ᴴ * t κ).det := by
    rw [← d2, ← d1]; ring
  have d4 := mul_left_cancel₀ (pow_ne_zero _ hV0) d3
  rw [← d4]
  exact Complex.ofRealHom.map_det (Mᵀ * M)

open scoped ComplexOrder in
/-- A lower bound for the quadratic form from lower bounds for the blocks. -/
theorem coer_modes {I D Rw : Type} [Fintype I] [DecidableEq I] [Fintype D] [DecidableEq D] [Fintype Rw]
    (ε : I ≃ (Vx P L × Fin 3) × D) (M : Matrix (Rw × (Vx P L × Fin 3)) I ℝ) (t : Mo P L → Matrix Rw D ℂ)
    (h : ∀ κ d ρ q, ∑ i, (M (ρ, q) i : ℂ) * (if (ε i).2 = d then psi κ (ε i).1 else 0) = t κ ρ d * psi κ q)
    {c : ℝ} (hc : ∀ κ, ((t κ)ᴴ * t κ - (c : ℂ) • (1 : Matrix D D ℂ)).PosSemidef) (y : I → ℝ) :
    c * sq2 y ≤ sq2 (M *ᵥ y) := by
  classical
  obtain ⟨E, W, h4, h5⟩ := modes_key ε M t h
  set V : ℂ := (Fintype.card (Box L) : ℂ) with hV
  have hV0 : V ≠ 0 := by rw [hV]; exact_mod_cast Fintype.card_ne_zero
  have hVr : (0:ℝ) < (Fintype.card (Box L) : ℝ) := by exact_mod_cast Fintype.card_pos
  have h6 : W * (V⁻¹ • Wᴴ) = 1 := by
    rw [mul_eq_one_comm, Matrix.smul_mul, h4, smul_smul, inv_mul_cancel₀ hV0, one_smul]
  set z : I → ℂ := fun i => (y i : ℂ) with hz
  set u : I → ℂ := (V⁻¹ • Wᴴ) *ᵥ z with hu
  have hzu : W *ᵥ u = z := by rw [hu, Matrix.mulVec_mulVec, h6, Matrix.one_mulVec]
  have q1 : star z ⬝ᵥ ((Mᵀ * M).map (Complex.ofRealHom : ℝ →+* ℂ) *ᵥ z) = ((sq2 (M *ᵥ y) : ℝ) : ℂ) := by
    have e1 : (Mᵀ * M).map (Complex.ofRealHom : ℝ →+* ℂ) *ᵥ z = fun i => (((Mᵀ * M) *ᵥ y) i : ℂ) := by
      funext i; simp [Matrix.mulVec, dotProduct, hz]
    have e2 : sq2 (M *ᵥ y) = y ⬝ᵥ ((Mᵀ * M) *ᵥ y) := by
      rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, Matrix.vecMul_transpose]
      unfold sq2 dotProduct
      exact Finset.sum_congr rfl fun k _ => sq _
    rw [e1, e2]
    simp [dotProduct, hz]
  have q2 : star z ⬝ᵥ z = ((sq2 y : ℝ) : ℂ) := by
    unfold sq2; simp [dotProduct, hz, sq]
  have p1 : star z ⬝ᵥ ((Mᵀ * M).map (Complex.ofRealHom : ℝ →+* ℂ) *ᵥ z) =
      star u ⬝ᵥ ((V • Matrix.blockDiagonal fun κ => (t κ)ᴴ * t κ).submatrix E E *ᵥ u) := by
    rw [← h5, ← hzu, Matrix.star_mulVec, ← Matrix.dotProduct_mulVec, Matrix.mulVec_mulVec, Matrix.mulVec_mulVec]
    try rw [← Matrix.mul_assoc]
  have p2 : star z ⬝ᵥ z = V * (star u ⬝ᵥ u) := by
    rw [← hzu, Matrix.star_mulVec, ← Matrix.dotProduct_mulVec, Matrix.mulVec_mulVec, h4, Matrix.smul_mulVec,
      Matrix.one_mulVec, dotProduct_smul, smul_eq_mul]
  -- the blocks
  let v : Mo P L → D → ℂ := fun κ d => u (E.symm (d, κ))
  have b1 : star u ⬝ᵥ ((V • Matrix.blockDiagonal fun κ => (t κ)ᴴ * t κ).submatrix E E *ᵥ u) =
      V * ∑ κ, star (v κ) ⬝ᵥ (((t κ)ᴴ * t κ) *ᵥ v κ) := by
    rw [Matrix.submatrix_smul, Pi.smul_apply, Pi.smul_apply, Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul]
    congr 1
    have e1 : ∀ a, ((Matrix.blockDiagonal fun κ => (t κ)ᴴ * t κ).submatrix E E *ᵥ u) (E.symm a) =
        (((t a.2)ᴴ * t a.2) *ᵥ v a.2) a.1 := by
      rintro ⟨d, κ⟩
      simp only [Matrix.mulVec, dotProduct]
      rw [← E.symm.sum_comp, Fintype.sum_prod_type]
      refine Finset.sum_congr rfl fun d' _ => ?_
      rw [Finset.sum_eq_single κ]
      · simp only [Matrix.submatrix_apply, Equiv.apply_symm_apply, Matrix.blockDiagonal_apply, if_true]; rfl
      · intro κ' _ hk
        simp only [Matrix.submatrix_apply, Equiv.apply_symm_apply, Matrix.blockDiagonal_apply]
        rw [if_neg hk.symm, zero_mul]
      · intro hk; exact absurd (Finset.mem_univ _) hk
    unfold dotProduct
    rw [← E.symm.sum_comp, Fintype.sum_prod_type, Finset.sum_comm]
    refine Finset.sum_congr rfl fun κ _ => Finset.sum_congr rfl fun d _ => ?_
    rw [e1]; rfl
  have b2 : star u ⬝ᵥ u = ∑ κ, star (v κ) ⬝ᵥ v κ := by
    unfold dotProduct
    rw [← E.symm.sum_comp, Fintype.sum_prod_type, Finset.sum_comm]
    rfl
  have b3 : ∀ κ, c * (star (v κ) ⬝ᵥ v κ).re ≤ (star (v κ) ⬝ᵥ (((t κ)ᴴ * t κ) *ᵥ v κ)).re := by
    intro κ
    have h7 := (hc κ).dotProduct_mulVec_nonneg (v κ)
    rw [Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul] at h7
    have h8 := (Complex.nonneg_iff.1 h7).1
    rw [Complex.sub_re, Complex.re_ofReal_mul] at h8
    linarith
  have r1 : sq2 (M *ᵥ y) = (Fintype.card (Box L) : ℝ) * ∑ κ, (star (v κ) ⬝ᵥ (((t κ)ᴴ * t κ) *ᵥ v κ)).re := by
    have := congrArg Complex.re (q1.symm.trans (p1.trans b1))
    rw [Complex.ofReal_re, hV, ← Complex.ofReal_natCast, Complex.re_ofReal_mul, Complex.re_sum] at this
    exact this
  have r2 : sq2 y = (Fintype.card (Box L) : ℝ) * ∑ κ, (star (v κ) ⬝ᵥ v κ).re := by
    have := congrArg Complex.re (q2.symm.trans p2)
    rw [b2, Complex.ofReal_re, hV, ← Complex.ofReal_natCast, Complex.re_ofReal_mul, Complex.re_sum] at this
    exact this
  rw [r1, r2]
  calc c * ((Fintype.card (Box L) : ℝ) * ∑ κ, (star (v κ) ⬝ᵥ v κ).re)
      = (Fintype.card (Box L) : ℝ) * ∑ κ, c * (star (v κ) ⬝ᵥ v κ).re := by rw [← Finset.mul_sum]; ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun κ _ => b3 κ) hVr.le
end Waves
end YMR110x
#print axioms YMR110x.sft_psi
#print axioms YMR110x.ip_psi
#print axioms YMR110x.det_modes
#print axioms YMR110x.coer_modes
