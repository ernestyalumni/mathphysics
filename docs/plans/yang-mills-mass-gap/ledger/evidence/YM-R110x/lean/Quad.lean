import Modes
import SymbolReal
/-!
# YM-R110x, for Section 6: the quadratic form of the action at a flat field

`Rows`: the coefficients, walks and planes of the source's transport rows.  `cur s Q`: the linear part of the
plaquette `Q` in the channel `s`; `ellm R s Q`: the row `Q`.  `TT R lam`: the linear map with
`|TT y|² = mean over the channels of (lam |cur y|² + |ell y|²) + |D* y|²`.

* `TT_wv`, `tk_gram`: on the plane waves it is the matrix `KR` of Lemma 11 for the symbol `sym R`;
* `sym_adm`: the bounds and the normalization of the rows give the hypotheses of Lemma 11;
* `gint_TT`, `gint_GG`: the two Gaussian integrals as products over the momenta;
* `TT_coer`, `GG_coer`: lower bounds for the two forms.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open Matrix YMAlt
open YM (Signed)
open YM.Lattice (Step Walk posDir negDir PlaqAxes square)
open scoped BigOperators ComplexConjugate

/-- Row data: coefficient, walk, plane. -/
structure Rows where
  c : PlaqAxes → ℕ → ℝ
  w : PlaqAxes → ℕ → Walk
  q : PlaqAxes → ℕ → PlaqAxes
  sum : ∀ P, Summable fun k => |c P k|

def rot (s : Signed) (w : Walk) : Walk := w.map (·.rotate s)

section Maps
variable {P : Type} {L : Fin 4 → ℕ} {𝕜 : Type} [RCLike 𝕜]

theorem sft_le (d : Step) {v : Fn P L 𝕜} {B : ℝ} (h : ∀ q, ‖v q‖ ≤ B) (q) : ‖sft d v q‖ ≤ B := by
  rw [sft_apply, norm_mul, RCLike.norm_ofReal, abs_ds, one_mul]; exact h _
theorem sfw_le (w : Walk) {v : Fn P L 𝕜} {B : ℝ} (h : ∀ q, ‖v q‖ ≤ B) : ∀ q, ‖sfw w v q‖ ≤ B := by
  induction w with
  | nil => exact h
  | cons d w ih => exact sft_le d ih
theorem lin1_le (d : Step) {y : Gf P L 𝕜} {B : ℝ} (h : ∀ i, ‖y i‖ ≤ B) (q) : ‖lin1 d y q‖ ≤ B := by
  unfold lin1; split_ifs
  · change ‖-(sft d (cmp d.dir y) q)‖ ≤ B
    rw [norm_neg]; exact sft_le d (fun q => h _) q
  · exact h _
theorem linw_le (w : Walk) {y : Gf P L 𝕜} {B : ℝ} (h : ∀ i, ‖y i‖ ≤ B) : ∀ q, ‖linw w y q‖ ≤ w.length * B := by
  induction w with
  | nil => intro q; simp [linw]
  | cons d w ih =>
    intro q
    change ‖lin1 d y q + sft d (linw w y) q‖ ≤ _
    refine (norm_add_le _ _).trans ?_
    have h1 := lin1_le d h q
    have h2 := sft_le d ih q
    rw [List.length_cons]; push_cast; linarith

/-- The linear part of the plaquette `Q` in the channel `s`. -/
def cur (s : Signed) (Q : PlaqAxes) : Gf P L 𝕜 →ₗ[𝕜] Fn P L 𝕜 := linw (rot s (square Q.1.1 Q.1.2))
theorem cur_le (s : Signed) (Q : PlaqAxes) {y : Gf P L 𝕜} {B : ℝ} (h : ∀ i, ‖y i‖ ≤ B) (q) : ‖cur s Q y q‖ ≤ 4 * B := by
  have h1 := linw_le (rot s (square Q.1.1 Q.1.2)) h q
  have h2 : (rot s (square Q.1.1 Q.1.2)).length = 4 := by simp [rot, square]
  rw [h2] at h1; exact_mod_cast h1

variable [Fintype P] [∀ i, NeZero (L i)]
theorem row_summable (R : Rows) (s : Signed) (Q : PlaqAxes) (y : Gf P L 𝕜) (q) :
    Summable fun k => (R.c Q k : 𝕜) * sfw (rot s (R.w Q k)) (cur s (R.q Q k) y) q := by
  refine Summable.of_norm_bounded ((R.sum Q).mul_right (4 * ‖y‖)) fun k => ?_
  rw [norm_mul, RCLike.norm_ofReal]
  exact mul_le_mul_of_nonneg_left (sfw_le _ (cur_le s _ fun i => norm_le_pi_norm y i) q) (abs_nonneg _)

/-- The linear part of the row `Q` in the channel `s`. -/
def ellm (R : Rows) (s : Signed) (Q : PlaqAxes) : Gf P L 𝕜 →ₗ[𝕜] Fn P L 𝕜 where
  toFun y q := ∑' k, (R.c Q k : 𝕜) * sfw (rot s (R.w Q k)) (cur s (R.q Q k) y) q
  map_add' u v := by
    funext q
    rw [Pi.add_apply, ← (row_summable R s Q u q).tsum_add (row_summable R s Q v q)]
    refine tsum_congr fun k => ?_
    simp only [map_add, Pi.add_apply, mul_add]
  map_smul' c v := by
    funext q
    rw [Pi.smul_apply, RingHom.id_apply, smul_eq_mul, ← tsum_mul_left]
    refine tsum_congr fun k => ?_
    simp only [map_smul, Pi.smul_apply, smul_eq_mul]; ring

abbrev Rw := ((Signed × PlaqAxes) ⊕ (Signed × PlaqAxes)) ⊕ Unit
def NS : ℝ := (Fintype.card Signed : ℝ)
theorem NS_pos : 0 < NS := by unfold NS; exact_mod_cast Fintype.card_pos

/-- The square root of the whole quadratic form. -/
def TT (R : Rows) (lam : ℝ) : Gf P L 𝕜 →ₗ[𝕜] (Rw × (Vx P L × Fin 3) → 𝕜) where
  toFun y r := match r.1 with
    | .inl (.inl (s, Q)) => ((√(lam / NS) : ℝ) : 𝕜) * cur s Q y r.2
    | .inl (.inr (s, Q)) => ((√(1 / NS) : ℝ) : 𝕜) * ellm R s Q y r.2
    | .inr () => dst y r.2
  map_add' u v := by
    funext ⟨ρ, q⟩
    rcases ρ with (⟨s, Q⟩ | ⟨s, Q⟩) | ⟨⟩ <;> simp only [map_add, Pi.add_apply, mul_add]
  map_smul' c v := by
    funext ⟨ρ, q⟩
    rcases ρ with (⟨s, Q⟩ | ⟨s, Q⟩) | ⟨⟩ <;>
      simp only [map_smul, Pi.smul_apply, smul_eq_mul, RingHom.id_apply, mul_left_comm]

/-- The map of the gauge directions. -/
def GG : Fn P L 𝕜 →ₗ[𝕜] (Unit × (Vx P L × Fin 3) → 𝕜) where
  toFun v r := dst (grd v) r.2
  map_add' u v := by funext r; simp only [map_add, Pi.add_apply]
  map_smul' c v := by funext r; simp only [map_smul, Pi.smul_apply, RingHom.id_apply]

theorem sq2_TT (R : Rows) {lam : ℝ} (hlam : 0 ≤ lam) (y : Gf P L ℝ) :
    sq2 (TT R lam y) = NS⁻¹ * ∑ s : Signed, ∑ Q : PlaqAxes, (lam * sq2 (cur s Q y) + sq2 (ellm R s Q y)) + sq2 (dst y) := by
  have hN := NS_pos
  unfold sq2
  rw [Fintype.sum_prod_type, Fintype.sum_sum_type, Fintype.sum_sum_type, Fintype.sum_prod_type, Fintype.sum_prod_type]
  have e1 : ∀ (s : Signed) (Q : PlaqAxes), ∑ q, TT R lam y (Sum.inl (Sum.inl (s, Q)), q) ^ 2 =
      NS⁻¹ * (lam * ∑ q, cur s Q y q ^ 2) := by
    intro s Q
    rw [Finset.mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun q _ => ?_
    change (√(lam / NS) * cur s Q y q) ^ 2 = _
    rw [mul_pow, Real.sq_sqrt (by positivity)]; ring
  have e2 : ∀ (s : Signed) (Q : PlaqAxes), ∑ q, TT R lam y (Sum.inl (Sum.inr (s, Q)), q) ^ 2 =
      NS⁻¹ * ∑ q, ellm R s Q y q ^ 2 := by
    intro s Q
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun q _ => ?_
    change (√(1 / NS) * ellm R s Q y q) ^ 2 = _
    rw [mul_pow, Real.sq_sqrt (by positivity)]; ring
  simp only [e1, e2, ← Finset.mul_sum, Finset.sum_add_distrib, Finset.univ_unique, Finset.sum_singleton]
  have e3 : ∑ q, TT R lam y (Sum.inr default, q) ^ 2 = ∑ q, dst y q ^ 2 := rfl
  rw [e3]; ring

/-! Real and complex -/
omit [Fintype P] [∀ i, NeZero (L i)] in
theorem cur_cx (s : Signed) (Q : PlaqAxes) (y : Gf P L ℝ) : cur s Q (cx y) = cx (cur s Q y) := linw_cx _ y
theorem ellm_cx (R : Rows) (s : Signed) (Q : PlaqAxes) (y : Gf P L ℝ) : ellm R s Q (cx y) = cx (ellm R s Q y) := by
  funext q
  change ∑' k, ((R.c Q k : ℝ) : ℂ) * sfw (rot s (R.w Q k)) (cur s (R.q Q k) (cx y)) q =
    ((∑' k, (R.c Q k) * sfw (rot s (R.w Q k)) (cur s (R.q Q k) y) q : ℝ) : ℂ)
  rw [Complex.ofReal_tsum]
  refine tsum_congr fun k => ?_
  rw [cur_cx, sfw_cx]; exact (Complex.ofReal_mul _ _).symm
theorem TT_cx (R : Rows) (lam : ℝ) (y : Gf P L ℝ) : TT R lam (cx y) = cx (TT R lam y) := by
  funext ⟨ρ, q⟩
  rcases ρ with (⟨s, Q⟩ | ⟨s, Q⟩) | ⟨⟩
  · change ((√(lam / NS) : ℝ) : ℂ) * cur s Q (cx y) q = ((√(lam / NS) * cur s Q y q : ℝ) : ℂ)
    rw [cur_cx]; exact (Complex.ofReal_mul _ _).symm
  · change ((√(1 / NS) : ℝ) : ℂ) * ellm R s Q (cx y) q = ((√(1 / NS) * ellm R s Q y q : ℝ) : ℂ)
    rw [ellm_cx]; exact (Complex.ofReal_mul _ _).symm
  · change dst (cx y) q = ((dst y q : ℝ) : ℂ)
    rw [dst_cx]; rfl
omit [Fintype P] [∀ i, NeZero (L i)] in
theorem GG_cx (v : Fn P L ℝ) : GG (cx v) = cx (GG v) := by
  funext r
  change dst (grd (cx v)) r.2 = ((dst (grd v) r.2 : ℝ) : ℂ)
  rw [grd_cx, dst_cx]; rfl

/-- The matrix of a real map, applied to a complex vector. -/
theorem matrix_cx {ι κ : Type} [Fintype ι] [DecidableEq ι] (A : (ι → ℝ) →ₗ[ℝ] (κ → ℝ)) (B : (ι → ℂ) →ₗ[ℂ] (κ → ℂ))
    (h : ∀ y, B (cx y) = cx (A y)) (z : ι → ℂ) (r : κ) :
    ∑ i, ((LinearMap.toMatrix' A r i : ℝ) : ℂ) * z i = B z r := by
  rw [B.pi_apply_eq_sum_univ z, Finset.sum_apply]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e : (fun j => if i = j then (1 : ℂ) else 0) = cx (fun j => if i = j then (1 : ℝ) else 0) := by
    funext j; unfold cx; by_cases hj : i = j <;> simp [hj]
  rw [Pi.smul_apply, e, h, LinearMap.toMatrix'_apply, smul_eq_mul, mul_comm]
  congr 1
  have e2 : (Pi.single i (1:ℝ) : ι → ℝ) = fun j => if i = j then 1 else 0 := by
    funext j; by_cases hj : i = j
    · subst hj; simp
    · rw [Pi.single_eq_of_ne (Ne.symm hj), if_neg hj]
  rw [e2]; rfl
end Maps

/-! ### The symbol -/

def d1 (s : Signed) (Q : PlaqAxes) : Step := (posDir Q.1.1).rotate s
def d2 (s : Signed) (Q : PlaqAxes) : Step := (posDir Q.1.2).rotate s
/-- Sign and frequency of a step taken against the orientation. -/
def sn (d : Step) : ℝ := if d.neg then -1 else 1
def np (d : Step) (i : Fin 4) : ℤ := if d.neg ∧ d.dir = i then -1 else 0
/-- The displacement of a walk. -/
def dz (d : Step) (i : Fin 4) : ℤ := if d.dir = i then (if d.neg then -1 else 1) else 0
def dsp : Walk → Fin 4 → ℤ
  | [] => 0
  | d :: w => dz d + dsp w
def sg (s : Signed) (Q : PlaqAxes) : ℝ := sn (d1 s Q) * sn (d2 s Q) * if (d1 s Q).dir < (d2 s Q).dir then 1 else -1

theorem abs_sn (d : Step) : |sn d| = 1 := by unfold sn; split_ifs <;> simp
theorem abs_sg (s : Signed) (Q : PlaqAxes) : |sg s Q| = 1 := by
  unfold sg; rw [abs_mul, abs_mul, abs_sn, abs_sn]; split_ifs <;> simp
theorem sg_sq (s : Signed) (Q : PlaqAxes) : sg s Q * sg s Q = 1 := by
  have h := abs_sg s Q
  rw [← abs_mul_abs_self, h, one_mul]

/-- The symbol of Lemma 11 that belongs to the rows. -/
def sym (R : Rows) : Symbol Signed where
  c s Q k := sg s (R.q Q k) * R.c Q k
  q s Q k := (R.q Q k).rotate s
  n s Q k := dsp (rot s (R.w Q k)) + (np (d1 s (R.q Q k)) + np (d2 s (R.q Q k)))

theorem np_len (d : Step) : ∑ i, |((np d i : ℤ) : ℝ)| ≤ 1 := by
  obtain ⟨i, b⟩ := d
  fin_cases i <;> cases b <;> simp [np, Fin.sum_univ_four]
theorem dz_len (d : Step) : ∑ i, |((dz d i : ℤ) : ℝ)| ≤ 1 := by
  obtain ⟨i, b⟩ := d
  fin_cases i <;> cases b <;> simp [dz, Fin.sum_univ_four]
theorem dsp_len (w : Walk) : ∑ i, |((dsp w i : ℤ) : ℝ)| ≤ w.length := by
  induction w with
  | nil => simp [dsp]
  | cons d w ih =>
    have h : ∑ i, |((dsp (d :: w) i : ℤ) : ℝ)| ≤ ∑ i, (|((dz d i : ℤ) : ℝ)| + |((dsp w i : ℤ) : ℝ)|) := by
      refine Finset.sum_le_sum fun i _ => ?_
      change |((dz d i + dsp w i : ℤ) : ℝ)| ≤ _
      push_cast; exact abs_add_le _ _
    rw [Finset.sum_add_distrib] at h
    rw [List.length_cons]; push_cast
    linarith [dz_len d]
theorem sym_len (R : Rows) (s : Signed) (Q : PlaqAxes) (k : ℕ) :
    ∑ i, |(((sym R).n s Q k i : ℤ) : ℝ)| ≤ ((R.w Q k).length : ℝ) + 4 := by
  have h : ∑ i, |(((sym R).n s Q k i : ℤ) : ℝ)| ≤ ∑ i, (|((dsp (rot s (R.w Q k)) i : ℤ) : ℝ)| +
      (|((np (d1 s (R.q Q k)) i : ℤ) : ℝ)| + |((np (d2 s (R.q Q k)) i : ℤ) : ℝ)|)) := by
    refine Finset.sum_le_sum fun i _ => ?_
    change |((dsp (rot s (R.w Q k)) i + (np (d1 s (R.q Q k)) i + np (d2 s (R.q Q k)) i) : ℤ) : ℝ)| ≤ _
    push_cast
    exact (abs_add_le _ _).trans (add_le_add le_rfl (abs_add_le _ _))
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib] at h
  have h1 := dsp_len (rot s (R.w Q k))
  have h2 : (rot s (R.w Q k)).length = (R.w Q k).length := by simp [rot]
  rw [h2] at h1
  linarith [np_len (d1 s (R.q Q k)), np_len (d2 s (R.q Q k))]

/-- The hypotheses of Lemma 11 from the bounds and the normalization of the rows. -/
theorem sym_adm (R : Rows) {σ lam C : ℝ} (hσ : 0 ≤ σ)
    (h1 : ∀ Q, Summable fun k => |R.c Q k| * Real.exp (σ * (((R.w Q k).length : ℝ) + 4)))
    (h2 : ∀ Q, ∑' k, |R.c Q k| * Real.exp (σ * (((R.w Q k).length : ℝ) + 4)) ≤ C)
    (h3 : ∀ Q Q' : PlaqAxes, (if Q = Q' then lam else 0) + ∑ P : PlaqAxes, (∑' k, if R.q P k = Q then R.c P k else 0) *
      (∑' k, if R.q P k = Q' then R.c P k else 0) = if Q = Q' then 1 else 0) : (sym R).Admissible σ lam C := by
  have e : ∀ s Q k, |(sym R).c s Q k| * Real.exp (σ * ∑ i, |(((sym R).n s Q k i : ℤ) : ℝ)|) ≤
      |R.c Q k| * Real.exp (σ * (((R.w Q k).length : ℝ) + 4)) := by
    intro s Q k
    have h4 : |(sym R).c s Q k| = |R.c Q k| := by
      change |sg s (R.q Q k) * R.c Q k| = _
      rw [abs_mul, abs_sg, one_mul]
    rw [h4]
    exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left (sym_len R s Q k) hσ)) (abs_nonneg _)
  have hs : ∀ s Q, Summable fun k => |(sym R).c s Q k| * Real.exp (σ * ∑ i, |(((sym R).n s Q k i : ℤ) : ℝ)|) :=
    fun s Q => Summable.of_nonneg_of_le (fun k => by positivity) (e s Q) (h1 Q)
  refine ⟨hs, fun s Q => ((hs s Q).tsum_le_tsum (e s Q) (h1 Q)).trans (h2 Q), fun s (Q Q' : PlaqAxes) => ?_⟩
  have h5 : ∀ (P Q : PlaqAxes), (sym R).R0 s P Q = sg s (Q.rotate s⁻¹) * ∑' k, if R.q P k = Q.rotate s⁻¹ then R.c P k else 0 := by
    intro P Q
    unfold Symbol.R0
    rw [← tsum_mul_left]
    refine tsum_congr fun k => ?_
    change (if (R.q P k).rotate s = Q then sg s (R.q P k) * R.c P k else 0) = _
    by_cases h : (R.q P k).rotate s = Q
    · have h' : R.q P k = Q.rotate s⁻¹ := by rw [← h, PlaqAxes.rotate_inv]
      rw [if_pos h, if_pos h', h']
    · have h' : ¬(R.q P k = Q.rotate s⁻¹) := fun h' => h (by
        rw [h']; have := PlaqAxes.rotate_inv s⁻¹ Q; rwa [inv_inv] at this)
      rw [if_neg h, if_neg h', mul_zero]
  have h6 := h3 (Q.rotate s⁻¹) (Q'.rotate s⁻¹)
  have h7 : (Q.rotate s⁻¹ = Q'.rotate s⁻¹) ↔ Q = Q' := (PlaqAxes.transform s⁻¹).injective.eq_iff
  simp only [h7] at h6
  simp only [h5]
  by_cases h : Q = Q'
  · subst h
    simp only [if_true] at h6 ⊢
    have e2 : ∀ P : PlaqAxes, sg s (Q.rotate s⁻¹) * (∑' k, if R.q P k = Q.rotate s⁻¹ then R.c P k else 0) *
        (sg s (Q.rotate s⁻¹) * ∑' k, if R.q P k = Q.rotate s⁻¹ then R.c P k else 0) =
        (∑' k, if R.q P k = Q.rotate s⁻¹ then R.c P k else 0) * (∑' k, if R.q P k = Q.rotate s⁻¹ then R.c P k else 0) := by
      intro P
      linear_combination ((∑' k, if R.q P k = Q.rotate s⁻¹ then R.c P k else 0) *
        (∑' k, if R.q P k = Q.rotate s⁻¹ then R.c P k else 0)) * sg_sq s (Q.rotate s⁻¹)
    rw [← h6]; congr 1
    exact Finset.sum_congr rfl fun P _ => e2 P
  · simp only [h, if_false, zero_add] at h6 ⊢
    have e2 : ∀ P : PlaqAxes, sg s (Q.rotate s⁻¹) * (∑' k, if R.q P k = Q.rotate s⁻¹ then R.c P k else 0) *
        (sg s (Q'.rotate s⁻¹) * ∑' k, if R.q P k = Q'.rotate s⁻¹ then R.c P k else 0) =
        (sg s (Q.rotate s⁻¹) * sg s (Q'.rotate s⁻¹)) * ((∑' k, if R.q P k = Q.rotate s⁻¹ then R.c P k else 0) *
          (∑' k, if R.q P k = Q'.rotate s⁻¹ then R.c P k else 0)) := fun P => by ring
    calc _ = ∑ P : PlaqAxes, (sg s (Q.rotate s⁻¹) * sg s (Q'.rotate s⁻¹)) * ((∑' k, if R.q P k = Q.rotate s⁻¹ then R.c P k else 0) *
          (∑' k, if R.q P k = Q'.rotate s⁻¹ then R.c P k else 0)) := Finset.sum_congr rfl fun P _ => e2 P
      _ = 0 := by rw [← Finset.mul_sum, h6, mul_zero]

/-! ### Waves on the links -/
section LinkWaves
variable {P : Type} {L : Fin 4 → ℕ}

/-- `exp(i n·θ)` at the momentum of `κ`. -/
def ex (κ : Mo P L) (n : Fin 4 → ℤ) : ℂ := Complex.exp (Complex.I * ∑ i, (n i : ℂ) * (mom κ i : ℂ))
theorem ex_add (κ : Mo P L) (m n : Fin 4 → ℤ) : ex κ (m + n) = ex κ m * ex κ n := by
  unfold ex
  rw [← Complex.exp_add, ← mul_add, ← Finset.sum_add_distrib]
  congr 2
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Pi.add_apply]; push_cast; ring
theorem ex_zero (κ : Mo P L) : ex κ 0 = 1 := by simp [ex]
theorem norm_ex (κ : Mo P L) (n : Fin 4 → ℤ) : ‖ex κ n‖ = 1 := by
  have h : Complex.I * ∑ i, (n i : ℂ) * (mom κ i : ℂ) = ((∑ i, (n i : ℝ) * mom κ i : ℝ) : ℂ) * Complex.I := by push_cast; ring
  unfold ex; rw [h, Complex.norm_exp_ofReal_mul_I]
theorem ch_ex (κ : Mo P L) (d : Step) : ch κ d = ex κ (dz d) := by
  unfold ch ex dz
  congr 2
  rw [Finset.sum_eq_single d.dir]
  · rw [if_pos rfl]; split_ifs <;> simp
  · intro i _ hi; rw [if_neg hi.symm]; simp
  · intro h; exact absurd (Finset.mem_univ _) h
theorem prod_ex (κ : Mo P L) (w : Walk) : (w.map (ch κ)).prod = ex κ (dsp w) := by
  induction w with
  | nil => simp [dsp, ex_zero]
  | cons d w ih =>
    change ch κ d * (w.map (ch κ)).prod = ex κ (dz d + dsp w)
    rw [ih, ex_add, ch_ex]

def gd (κ : Mo P L) (d : Step) : ℂ := if d.neg then -ch κ d else 1
theorem gd_ex (κ : Mo P L) (d : Step) : gd κ d = (sn d : ℂ) * ex κ (np d) := by
  obtain ⟨i, b⟩ := d
  cases b
  · have h : np ⟨i, false⟩ = 0 := by funext j; simp [np]
    rw [h, ex_zero]; simp [gd, sn]
  · have h : np ⟨i, true⟩ = dz ⟨i, true⟩ := by funext j; simp [np, dz]
    rw [h, ← ch_ex]; simp [gd, sn]
theorem gd_rev (κ : Mo P L) (d : Step) : gd κ d.rev = -((ch κ d)⁻¹ * gd κ d) := by
  obtain ⟨i, b⟩ := d
  have h := ch_ne κ ⟨i, b⟩
  cases b
  · have h2 : ch κ ⟨i, true⟩ = (ch κ ⟨i, false⟩)⁻¹ := ch_rev κ ⟨i, false⟩
    simp [gd, Step.rev, h2]
  · simp [gd, Step.rev, h]
theorem ch_sub (κ : Mo P L) (d : Step) : ch κ d - 1 = gd κ d * vR (mom κ) d.dir := by
  obtain ⟨i, b⟩ := d
  cases b
  · simp [ch, gd, vR]
  · have h : ch κ ⟨i, true⟩ * Complex.exp (Complex.I * (mom κ i : ℂ)) = 1 := by
      unfold ch; rw [← Complex.exp_add]; simp
    unfold gd vR
    simp only [if_true]
    linear_combination h

variable [DecidableEq P] [∀ i, NeZero (L i)]
/-- The plane wave in the direction `j`. -/
def wv (κ : Mo P L) (j : Fin 4) : Gf P L ℂ := fun i => if i.1.2 = j then psi κ (i.1.1, i.2) else 0
omit [∀ i, NeZero (L i)] in
theorem cmp_wv (κ : Mo P L) (i j : Fin 4) : cmp i (wv κ j) = if i = j then psi κ else 0 := by
  funext q; change (if i = j then psi κ (q.1, q.2) else 0) = _; split_ifs <;> rfl
theorem lin1_wv (κ : Mo P L) (d : Step) (j : Fin 4) :
    lin1 d (wv κ j) = (if d.dir = j then gd κ d else 0) • psi κ := by
  unfold lin1 gd
  by_cases h : d.neg = true
  · rw [if_pos h]
    change -(sft d (cmp d.dir (wv κ j))) = _
    rw [cmp_wv]
    by_cases h2 : d.dir = j
    · rw [if_pos h2, if_pos h2, if_pos h, sft_psi, neg_smul]
    · rw [if_neg h2, if_neg h2, map_zero, neg_zero, zero_smul]
  · rw [if_neg h, cmp_wv]
    by_cases h2 : d.dir = j
    · rw [if_pos h2, if_pos h2, if_neg h, one_smul]
    · rw [if_neg h2, if_neg h2, zero_smul]

/-- The curl of the plane wave in the channel `s`. -/
theorem cur_wv (κ : Mo P L) (s : Signed) (Q : PlaqAxes) (j : Fin 4) :
    cur s Q (wv κ j) = ((sg s Q : ℂ) * ex κ (np (d1 s Q) + np (d2 s Q)) * dR (mom κ) (Q.rotate s) j) • psi κ := by
  have hw : rot s (square Q.1.1 Q.1.2) = [d1 s Q, d2 s Q, (d1 s Q).rev, (d2 s Q).rev] := by
    unfold rot square d1 d2
    simp only [List.map_cons, List.map_nil]
    rw [← Step.rev_rotate, ← Step.rev_rotate]; rfl
  unfold cur
  rw [hw]
  change lin1 _ (wv κ j) + sft _ (lin1 _ (wv κ j) + sft _ (lin1 _ (wv κ j) + sft _ (lin1 _ (wv κ j) + sft _ 0))) = _
  have r1 : (d1 s Q).rev.dir = (d1 s Q).dir := rfl
  have r2 : (d2 s Q).rev.dir = (d2 s Q).dir := rfl
  simp only [lin1_wv, map_zero, add_zero, map_smul, sft_psi, smul_smul, ← add_smul, r1, r2, gd_rev, ch_rev]
  congr 1
  have c1 := ch_sub κ (d1 s Q)
  have c2 := ch_sub κ (d2 s Q)
  have n1 := ch_ne κ (d1 s Q)
  have n2 := ch_ne κ (d2 s Q)
  have hne : (d1 s Q).dir ≠ (d2 s Q).dir := s.perm.injective.ne Q.2.ne
  have hdR : ((sg s Q : ℂ) * ex κ (np (d1 s Q) + np (d2 s Q)) * dR (mom κ) (Q.rotate s) j) =
      gd κ (d1 s Q) * gd κ (d2 s Q) * ((if (d2 s Q).dir = j then 1 else 0) * vR (mom κ) (d1 s Q).dir -
        (if (d1 s Q).dir = j then 1 else 0) * vR (mom κ) (d2 s Q).dir) := by
    rw [gd_ex, gd_ex, ex_add]
    unfold sg dR
    have m1 : (Q.rotate s).1.1 = min (d1 s Q).dir (d2 s Q).dir := rfl
    have m2 : (Q.rotate s).1.2 = max (d1 s Q).dir (d2 s Q).dir := rfl
    rw [m1, m2]
    rcases lt_or_gt_of_ne hne with h | h
    · rw [min_eq_left h.le, max_eq_right h.le, if_pos h]
      simp only [eq_comm (a := j)]; push_cast; ring
    · rw [min_eq_right h.le, max_eq_left h.le, if_neg (not_lt.2 h.le)]
      simp only [eq_comm (a := j)]; push_cast; ring
  rw [hdR]
  generalize gd κ (d1 s Q) = g1 at *
  generalize gd κ (d2 s Q) = g2 at *
  generalize vR (mom κ) (d1 s Q).dir = v1 at *
  generalize vR (mom κ) (d2 s Q).dir = v2 at *
  have k1 : ch κ (d1 s Q) = 1 + g1 * v1 := by linear_combination c1
  have k2 : ch κ (d2 s Q) = 1 + g2 * v2 := by linear_combination c2
  have i1 : ch κ (d1 s Q) * (ch κ (d1 s Q))⁻¹ = 1 := mul_inv_cancel₀ n1
  have i2 : ch κ (d2 s Q) * (ch κ (d2 s Q))⁻¹ = 1 := mul_inv_cancel₀ n2
  generalize (ch κ (d1 s Q))⁻¹ = w1 at *
  generalize (ch κ (d2 s Q))⁻¹ = w2 at *
  generalize ch κ (d1 s Q) = z1 at *
  generalize ch κ (d2 s Q) = z2 at *
  by_cases a1 : (d1 s Q).dir = j
  · by_cases a2 : (d2 s Q).dir = j
    · exact absurd (a1.trans a2.symm) hne
    · simp only [a1, a2, if_true, if_false]
      linear_combination (-(g1 * z2)) * i1 - g1 * k2
  · by_cases a2 : (d2 s Q).dir = j
    · simp only [a1, a2, if_true, if_false]
      linear_combination (-g2 * z2 * w2) * i1 - g2 * i2 + g2 * k1
    · simp only [a1, a2, if_false]; ring

variable [Fintype P]
/-- The rows on the plane waves. -/
theorem ellm_wv (R : Rows) (κ : Mo P L) (s : Signed) (Q : PlaqAxes) (j : Fin 4) :
    ellm R s Q (wv κ j) = (((sym R).RR s (mom κ) * dR (mom κ)) Q j) • psi κ := by
  let a : ℕ → ℂ := fun k => ((sym R).c s Q k : ℂ) * ex κ ((sym R).n s Q k) * dR (mom κ) ((sym R).q s Q k) j
  have h1 : ∀ k, (R.c Q k : ℂ) • sfw (rot s (R.w Q k)) (cur s (R.q Q k) (wv κ j)) = a k • psi κ := by
    intro k
    rw [cur_wv, map_smul, sfw_psi, prod_ex, smul_smul, smul_smul]
    congr 1
    change _ = ((sg s (R.q Q k) * R.c Q k : ℝ) : ℂ) * ex κ (dsp (rot s (R.w Q k)) + (np (d1 s (R.q Q k)) + np (d2 s (R.q Q k)))) *
      dR (mom κ) ((R.q Q k).rotate s) j
    rw [ex_add κ (dsp _)]; push_cast; ring
  have hc : Summable fun k => |(sym R).c s Q k| := by
    refine (R.sum Q).congr fun k => ?_
    change _ = |sg s (R.q Q k) * R.c Q k|
    rw [abs_mul, abs_sg, one_mul]
  have h2 : ∀ Q' : Pl, Summable fun k => (if (sym R).q s Q k = Q' then ((sym R).c s Q k : ℂ) *
      Complex.exp (Complex.I * ∑ i, ((sym R).n s Q k i : ℂ) * (mom κ i : ℂ)) else 0) * dR (mom κ) Q' j := by
    intro Q'
    refine Summable.mul_right _ (Summable.of_norm_bounded hc fun k => ?_)
    split_ifs
    · rw [norm_mul]
      have h3 := norm_ex κ ((sym R).n s Q k)
      unfold ex at h3
      rw [h3, mul_one, Complex.norm_real, Real.norm_eq_abs]
    · rw [norm_zero]; exact abs_nonneg _
  have h4 : ((sym R).RR s (mom κ) * dR (mom κ)) Q j = ∑' k, a k := by
    rw [Matrix.mul_apply]
    have e1 : ∀ Q' : Pl, (sym R).RR s (mom κ) Q Q' * dR (mom κ) Q' j = ∑' k, (if (sym R).q s Q k = Q' then ((sym R).c s Q k : ℂ) *
      Complex.exp (Complex.I * ∑ i, ((sym R).n s Q k i : ℂ) * (mom κ i : ℂ)) else 0) * dR (mom κ) Q' j := by
      intro Q'; rw [tsum_mul_right]; rfl
    rw [Finset.sum_congr rfl fun Q' _ => e1 Q', ← Summable.tsum_finsetSum fun Q' _ => h2 Q']
    refine tsum_congr fun k => ?_
    rw [Finset.sum_eq_single ((sym R).q s Q k)]
    · rw [if_pos rfl]; rfl
    · intro b _ hb; rw [if_neg hb.symm, zero_mul]
    · intro hb; exact absurd (Finset.mem_univ _) hb
  funext q
  rw [h4, Pi.smul_apply, smul_eq_mul, ← tsum_mul_right]
  change ∑' k, (R.c Q k : ℂ) * sfw (rot s (R.w Q k)) (cur s (R.q Q k) (wv κ j)) q = _
  refine tsum_congr fun k => ?_
  exact congrFun (h1 k) q

omit [Fintype P] in
theorem dst_wv (κ : Mo P L) (j : Fin 4) : dst (wv κ j) = conj (vR (mom κ) j) • psi κ := by
  funext q
  rw [dst_apply, Finset.sum_eq_single j]
  · rw [cmp_wv, if_pos rfl, sft_psi, Pi.smul_apply, Pi.smul_apply, smul_eq_mul, smul_eq_mul]
    have h : ch κ (negDir j) = conj (Complex.exp (Complex.I * (mom κ j : ℂ))) := by
      rw [← Complex.exp_conj]; simp [ch, negDir]
    unfold vR
    rw [h, map_sub, map_one]; ring
  · intro i _ hi
    rw [cmp_wv, if_neg hi, map_zero]; simp
  · intro h; exact absurd (Finset.mem_univ _) h

/-- The scalars of the form on the plane waves. -/
def tk (R : Rows) (lam : ℝ) (κ : Mo P L) : Matrix Rw (Fin 4) ℂ := fun ρ j => match ρ with
  | .inl (.inl (s, Q)) => ((√(lam / NS) : ℝ) : ℂ) * ((sg s Q : ℂ) * ex κ (np (d1 s Q) + np (d2 s Q)) * dR (mom κ) (Q.rotate s) j)
  | .inl (.inr (s, Q)) => ((√(1 / NS) : ℝ) : ℂ) * ((sym R).RR s (mom κ) * dR (mom κ)) Q j
  | .inr () => conj (vR (mom κ) j)

theorem TT_wv (R : Rows) (lam : ℝ) (κ : Mo P L) (j : Fin 4) (ρ : Rw) (q) :
    TT R lam (wv κ j) (ρ, q) = tk R lam κ ρ j * psi κ q := by
  rcases ρ with (⟨s, Q⟩ | ⟨s, Q⟩) | ⟨⟩
  · change ((√(lam / NS) : ℝ) : ℂ) * cur s Q (wv κ j) q = _
    rw [cur_wv]
    change ((√(lam / NS) : ℝ) : ℂ) * (_ * psi κ q) = (((√(lam / NS) : ℝ) : ℂ) * _) * psi κ q
    ring
  · change ((√(1 / NS) : ℝ) : ℂ) * ellm R s Q (wv κ j) q = _
    rw [ellm_wv]
    change ((√(1 / NS) : ℝ) : ℂ) * (_ * psi κ q) = (((√(1 / NS) : ℝ) : ℂ) * _) * psi κ q
    rw [mul_assoc]
  · change dst (wv κ j) q = _
    rw [dst_wv]; rfl

omit [∀ i, NeZero (L i)] [DecidableEq P] [Fintype P] in
/-- On the plane waves the form is the matrix of Lemma 11. -/
theorem tk_gram (R : Rows) {lam : ℝ} (hlam : 0 ≤ lam) (κ : Mo P L) :
    (tk R lam κ)ᴴ * tk R lam κ = (sym R).KR lam (mom κ) := by
  have hN := NS_pos
  have hs : ∀ a : ℝ, 0 ≤ a → ((√a : ℝ) : ℂ) * ((√a : ℝ) : ℂ) = (a : ℂ) := fun a ha => by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt ha]
  have hK : (sym R).KR lam (mom κ) = (lam : ℂ) • ((dR (mom κ))ᴴ * dR (mom κ)) +
      ((Fintype.card Signed : ℂ))⁻¹ • ∑ s, ((sym R).RR s (mom κ) * dR (mom κ))ᴴ * ((sym R).RR s (mom κ) * dR (mom κ)) +
      vecMulVec (vR (mom κ)) (star (vR (mom κ))) := by
    unfold Symbol.KR Symbol.MR
    rw [Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.mul_one, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul,
      Matrix.mul_sum, Matrix.sum_mul]
    congr 3
    refine Finset.sum_congr rfl fun s _ => ?_
    rw [Matrix.conjTranspose_mul]; simp only [Matrix.mul_assoc]
  rw [hK]
  ext i j
  rw [Matrix.mul_apply, Fintype.sum_sum_type, Fintype.sum_sum_type, Fintype.sum_prod_type, Fintype.sum_prod_type,
    Matrix.add_apply, Matrix.add_apply, Matrix.smul_apply, Matrix.smul_apply, Matrix.sum_apply]
  congr 1
  · congr 1
    · have e1 : ∀ (s : Signed) (Q : PlaqAxes), (tk R lam κ)ᴴ i (Sum.inl (Sum.inl (s, Q))) * tk R lam κ (Sum.inl (Sum.inl (s, Q))) j =
          ((lam / NS : ℝ) : ℂ) * (conj (dR (mom κ) (Q.rotate s) i) * dR (mom κ) (Q.rotate s) j) := by
        intro s Q
        rw [Matrix.conjTranspose_apply]
        change conj (((√(lam / NS) : ℝ) : ℂ) * ((sg s Q : ℂ) * ex κ (np (d1 s Q) + np (d2 s Q)) * dR (mom κ) (Q.rotate s) i)) *
          (((√(lam / NS) : ℝ) : ℂ) * ((sg s Q : ℂ) * ex κ (np (d1 s Q) + np (d2 s Q)) * dR (mom κ) (Q.rotate s) j)) = _
        have h1 := hs (lam / NS) (by positivity)
        have h2 : (sg s Q : ℂ) * (sg s Q : ℂ) = 1 := by rw [← Complex.ofReal_mul, sg_sq, Complex.ofReal_one]
        have h3 : conj (ex κ (np (d1 s Q) + np (d2 s Q))) * ex κ (np (d1 s Q) + np (d2 s Q)) = 1 := by
          rw [mul_comm, Complex.mul_conj, Complex.normSq_eq_norm_sq, norm_ex]; simp
        simp only [map_mul, Complex.conj_ofReal]
        rw [← h1]
        linear_combination (((√(lam / NS) : ℝ) : ℂ) * ((√(lam / NS) : ℝ) : ℂ) * conj (dR (mom κ) (Q.rotate s) i) *
          dR (mom κ) (Q.rotate s) j) * (conj (ex κ (np (d1 s Q) + np (d2 s Q))) * ex κ (np (d1 s Q) + np (d2 s Q)) * h2 + h3)
      have e2 : ∀ s : Signed, ∑ Q : PlaqAxes, ((lam / NS : ℝ) : ℂ) * (conj (dR (mom κ) (Q.rotate s) i) * dR (mom κ) (Q.rotate s) j) =
          ((lam / NS : ℝ) : ℂ) * ((dR (mom κ))ᴴ * dR (mom κ)) i j := by
        intro s
        rw [← Finset.mul_sum, Matrix.mul_apply]
        congr 1
        exact Equiv.sum_comp (PlaqAxes.transform s) fun Q : PlaqAxes => conj (dR (mom κ) Q i) * dR (mom κ) Q j
      simp only [e1, e2, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, smul_eq_mul]
      rw [← mul_assoc]; congr 1
      have hN' : (NS : ℂ) ≠ 0 := by exact_mod_cast hN.ne'
      have hc : ((Fintype.card Signed : ℕ) : ℂ) = (NS : ℂ) := by unfold NS; push_cast; rfl
      rw [hc]; push_cast; field_simp
    · have e1 : ∀ (s : Signed) (Q : PlaqAxes), (tk R lam κ)ᴴ i (Sum.inl (Sum.inr (s, Q))) * tk R lam κ (Sum.inl (Sum.inr (s, Q))) j =
          ((1 / NS : ℝ) : ℂ) * (((sym R).RR s (mom κ) * dR (mom κ))ᴴ i Q * ((sym R).RR s (mom κ) * dR (mom κ)) Q j) := by
        intro s Q
        rw [Matrix.conjTranspose_apply, Matrix.conjTranspose_apply]
        change conj (((√(1 / NS) : ℝ) : ℂ) * ((sym R).RR s (mom κ) * dR (mom κ)) Q i) *
          (((√(1 / NS) : ℝ) : ℂ) * ((sym R).RR s (mom κ) * dR (mom κ)) Q j) =
          _ * (conj (((sym R).RR s (mom κ) * dR (mom κ)) Q i) * _)
        rw [map_mul, Complex.conj_ofReal, ← hs (1 / NS) (by positivity)]; ring
      simp only [e1, ← Finset.mul_sum]
      have hc : ((Fintype.card Signed : ℂ))⁻¹ = ((1 / NS : ℝ) : ℂ) := by unfold NS; push_cast; rw [one_div]
      rw [hc, smul_eq_mul]
      congr 1
  · rw [Fintype.sum_unique, Matrix.vecMulVec_apply]
    change conj (conj (vR (mom κ) i)) * conj (vR (mom κ) j) = _
    rw [Complex.conj_conj]; rfl

/-! ### The two Gaussian integrals -/

omit [DecidableEq P] [Fintype P] in
/-- The twist keeps the momenta away from zero. -/
theorem wR_mom {Λ : ℝ} (hΛ : ∀ i, (L i : ℝ) ≤ Λ) (κ : Mo P L) : 4 / Λ ^ 2 ≤ wR (mom κ) := by
  have hpos : ∀ i, 0 ≤ 2 - 2 * Real.cos (mom κ i) := fun i => by linarith [Real.cos_le_one (mom κ i)]
  have key : ∀ j, hs j κ.2.1 = 1 → 4 / Λ ^ 2 ≤ 2 - 2 * Real.cos (mom κ j) := by
    intro j hj
    have hL0 : 0 < L j := Nat.pos_of_ne_zero (NeZero.ne _)
    have hL : (1:ℝ) ≤ (L j : ℝ) := by exact_mod_cast hL0
    have hv := ZMod.val_lt (κ.2.2 j)
    set k := (κ.2.2 j).val with hk
    have hk1 : (k : ℝ) + 1 ≤ (L j : ℝ) := by exact_mod_cast hv
    have hm : mom κ j = Real.pi * (2 * (k : ℝ) + 1) / L j := by unfold mom; rw [hj, ← hk]; push_cast; rfl
    have hpi := Real.pi_pos
    have hsin : 1 / (L j : ℝ) ≤ Real.sin (mom κ j / 2) := by
      rcases le_total (mom κ j / 2) (Real.pi / 2) with h | h
      · refine le_trans ?_ (Real.mul_le_sin (by rw [hm]; positivity) h)
        rw [hm]
        have : 2 / Real.pi * (Real.pi * (2 * (k : ℝ) + 1) / (L j : ℝ) / 2) = (2 * (k : ℝ) + 1) / L j := by field_simp
        rw [this]; gcongr; linarith [Nat.cast_nonneg (α := ℝ) k]
      · rw [← Real.sin_pi_sub]
        have h3 : Real.pi - mom κ j / 2 = Real.pi * (2 * (L j : ℝ) - 2 * k - 1) / (L j) / 2 := by rw [hm]; field_simp; ring
        have h4 : 0 ≤ Real.pi - mom κ j / 2 := by
          rw [h3]; have : 0 ≤ 2 * (L j : ℝ) - 2 * k - 1 := by linarith
          positivity
        refine le_trans ?_ (Real.mul_le_sin h4 (by linarith))
        rw [h3]
        have : 2 / Real.pi * (Real.pi * (2 * (L j : ℝ) - 2 * k - 1) / (L j : ℝ) / 2) = (2 * (L j : ℝ) - 2 * k - 1) / L j := by field_simp
        rw [this]; gcongr; linarith
    have h5 : 2 - 2 * Real.cos (mom κ j) = 4 * Real.sin (mom κ j / 2) ^ 2 := by
      have := Real.cos_sq' (mom κ j / 2)
      have h6 := Real.cos_two_mul (mom κ j / 2)
      rw [show 2 * (mom κ j / 2) = mom κ j by ring] at h6
      rw [h6, this]; ring
    rw [h5]
    have h7 : 1 / Λ ≤ 1 / (L j : ℝ) := one_div_le_one_div_of_le (by linarith) (hΛ j)
    have h8 : 0 ≤ 1 / Λ := by have := (hL.trans (hΛ j)); positivity
    calc 4 / Λ ^ 2 = 4 * (1 / Λ) ^ 2 := by ring
      _ ≤ 4 * Real.sin (mom κ j / 2) ^ 2 := by gcongr; exact h7.trans hsin
  have hle : ∀ j, 2 - 2 * Real.cos (mom κ j) ≤ wR (mom κ) := fun j =>
    Finset.single_le_sum (f := fun i => 2 - 2 * Real.cos (mom κ i)) (fun i _ => hpos i) (Finset.mem_univ j)
  obtain ⟨a, ha⟩ : ∃ a, κ.2.1 = a := ⟨_, rfl⟩
  fin_cases a
  · exact (key 3 (by rw [ha]; rfl)).trans (hle 3)
  · exact (key 2 (by rw [ha]; rfl)).trans (hle 2)
  · exact (key 2 (by rw [ha]; rfl)).trans (hle 2)

/-- The colours before the direction. -/
def eps : Lk P L × Fin 3 ≃ (Vx P L × Fin 3) × Fin 4 where
  toFun i := ((i.1.1, i.2), i.1.2)
  invFun i := ((i.1.1, i.2), i.1.2)
  left_inv _ := rfl
  right_inv _ := rfl

def epu : Vx P L × Fin 3 ≃ (Vx P L × Fin 3) × Unit where
  toFun q := (q, ())
  invFun k := k.1
  left_inv _ := rfl
  right_inv _ := rfl

/-- The real matrices of the two maps. -/
abbrev MT (R : Rows) (lam : ℝ) : Matrix (Rw × (Vx P L × Fin 3)) (Lk P L × Fin 3) ℝ :=
  LinearMap.toMatrix' (TT (𝕜 := ℝ) R lam)
abbrev MG : Matrix (Unit × (Vx P L × Fin 3)) (Vx P L × Fin 3) ℝ := LinearMap.toMatrix' (GG (𝕜 := ℝ))

theorem TT_modes (R : Rows) (lam : ℝ) (κ : Mo P L) (d : Fin 4) (ρ : Rw) (q) :
    ∑ i, (((MT (P := P) (L := L) R lam) (ρ, q) i : ℝ) : ℂ) *
      (if (eps i).2 = d then psi κ (eps i).1 else 0) = tk R lam κ ρ d * psi κ q := by
  rw [← TT_wv]
  exact matrix_cx (TT (P := P) (L := L) (𝕜 := ℝ) R lam) (TT R lam) (TT_cx R lam) (wv κ d) (ρ, q)

open scoped ComplexOrder in
theorem TT_coer (R : Rows) {lam Λ : ℝ} (hlam : 0 ≤ lam) (hlam1 : lam ≤ 1) (hΛ : ∀ i, (L i : ℝ) ≤ Λ) (y : Gf P L ℝ) :
    lam * (4 / Λ ^ 2) * sq2 y ≤ sq2 (TT R lam y) := by
  have h := coer_modes eps (MT (P := P) (L := L) R lam) (tk R lam) (TT_modes R lam)
    (c := lam * (4 / Λ ^ 2)) (fun κ => ?_) y
  · rwa [LinearMap.toMatrix'_mulVec] at h
  · rw [tk_gram R hlam]
    have h1 := ((sym R).KR_facts hlam hlam1 (mom κ)).1
    have h2 : 0 ≤ lam * wR (mom κ) - lam * (4 / Λ ^ 2) := by
      have := mul_le_mul_of_nonneg_left (wR_mom hΛ κ) hlam; linarith
    have h3 : (((lam * wR (mom κ) - lam * (4 / Λ ^ 2) : ℝ) : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ)).PosSemidef :=
      Matrix.PosSemidef.one.smul (Complex.zero_le_real.2 h2)
    have h4 := h1.add h3
    convert h4 using 1
    rw [sub_add_eq_add_sub, add_sub_assoc, ← sub_smul]
    push_cast
    rw [show (lam : ℂ) * (wR (mom κ) : ℂ) - (lam : ℂ) * (4 / (Λ : ℂ) ^ 2) - (lam : ℂ) * (wR (mom κ) : ℂ) =
      -((lam : ℂ) * (4 / (Λ : ℂ) ^ 2)) by ring, neg_smul, sub_eq_add_neg]

theorem det_TT (R : Rows) {lam : ℝ} (hlam : 0 ≤ lam) (hlam1 : lam ≤ 1) :
    ((MT (P := P) (L := L) R lam)ᵀ * MT (P := P) (L := L) R lam).det =
      ∏ κ : Mo P L, (((sym R).KR lam (mom κ)).det).re := by
  have h := det_modes eps (MT (P := P) (L := L) R lam) (tk R lam) (TT_modes R lam)
  have h2 : ∀ κ : Mo P L, ((tk R lam κ)ᴴ * tk R lam κ).det = ((((sym R).KR lam (mom κ)).det.re : ℝ) : ℂ) := by
    intro κ
    rw [tk_gram R hlam]
    apply Complex.ext
    · rw [Complex.ofReal_re]
    · rw [Complex.ofReal_im]; exact ((sym R).KR_facts hlam hlam1 (mom κ)).2.2.1
  rw [Finset.prod_congr rfl fun κ _ => h2 κ, ← Complex.ofReal_prod] at h
  exact Complex.ofReal_injective h

omit [DecidableEq P] [Fintype P] in
theorem KR_pos (R : Rows) {lam : ℝ} (hlam : 0 < lam) (hlam1 : lam ≤ 1) (κ : Mo P L) :
    0 < ((sym R).KR lam (mom κ)).det.re := by
  have h := ((sym R).KR_facts hlam.le hlam1 (mom κ)).2.2.2
  have hw : 0 < wR (mom κ) := by
    refine lt_of_lt_of_le ?_ (wR_mom (Λ := ∑ i, (L i : ℝ)) (fun i =>
      Finset.single_le_sum (f := fun i => (L i : ℝ)) (fun i _ => Nat.cast_nonneg _) (Finset.mem_univ i)) κ)
    have : 0 < ∑ i, (L i : ℝ) := Finset.sum_pos (fun i _ => by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne (L i))) ⟨0, Finset.mem_univ _⟩
    positivity
  exact lt_of_lt_of_le (by positivity) h

/-- The Gaussian integral of the action. -/
theorem gint_TT (R : Rows) {lam β : ℝ} (hβ : 0 < β) (hlam : 0 < lam) (hlam1 : lam ≤ 1) :
    gint (TT (P := P) (L := L) (𝕜 := ℝ) R lam) β = √(Real.pi / β) ^ Fintype.card (Lk P L × Fin 3) /
      √(∏ κ : Mo P L, (((sym R).KR lam (mom κ)).det).re) := by
  rw [← det_TT R hlam.le hlam1]
  refine gint_det hβ ?_
  rw [det_TT R hlam.le hlam1]
  exact Finset.prod_pos fun κ _ => KR_pos R hlam hlam1 κ

/-! The gauge directions -/
omit [Fintype P] in
theorem GG_wv (κ : Mo P L) (u : Unit) (q) : GG (psi κ) (u, q) = ((wR (mom κ) : ℝ) : ℂ) * psi κ q := by
  change dst (grd (psi κ)) q = _
  rw [dst_apply]
  have h1 : ∀ j, cmp j (grd (psi κ)) = vR (mom κ) j • psi κ := by
    intro j
    rw [cmp_grd, sft_psi]
    have : ch κ (posDir j) = Complex.exp (Complex.I * (mom κ j : ℂ)) := by simp [ch, posDir]
    unfold vR; rw [this, sub_smul, one_smul]
  have h2 : ∀ j, sft (negDir j) (cmp j (grd (psi κ))) q - cmp j (grd (psi κ)) q =
      (((2 - 2 * Real.cos (mom κ j) : ℝ)) : ℂ) * psi κ q := by
    intro j
    rw [h1, map_smul, sft_psi, Pi.smul_apply, Pi.smul_apply, Pi.smul_apply, smul_eq_mul, smul_eq_mul, smul_eq_mul]
    have h3 : ch κ (negDir j) = Complex.exp (-(Complex.I * (mom κ j : ℂ))) := by simp [ch, negDir]
    have h4 : Complex.exp (Complex.I * (mom κ j : ℂ)) * Complex.exp (-(Complex.I * (mom κ j : ℂ))) = 1 := by
      rw [← Complex.exp_add, add_neg_cancel, Complex.exp_zero]
    have h5 : (2 : ℂ) * Complex.cos (mom κ j : ℂ) = Complex.exp (Complex.I * (mom κ j : ℂ)) + Complex.exp (-(Complex.I * (mom κ j : ℂ))) := by
      rw [Complex.cos]; ring_nf
    unfold vR
    rw [h3]; push_cast
    rw [h5]; linear_combination psi κ q * h4
  rw [Finset.sum_congr rfl fun j _ => h2 j, ← Finset.sum_mul]
  unfold wR; push_cast; rfl

theorem GG_modes (κ : Mo P L) (d ρ : Unit) (q) :
    ∑ i, (((MG (P := P) (L := L)) (ρ, q) i : ℝ) : ℂ) *
      (if (epu i).2 = d then psi κ (epu i).1 else 0) =
      (Matrix.of fun _ _ : Unit => ((wR (mom κ) : ℝ) : ℂ)) ρ d * psi κ q := by
  have h := matrix_cx (GG (P := P) (L := L) (𝕜 := ℝ)) GG GG_cx (psi κ) (ρ, q)
  rw [GG_wv] at h
  refine Eq.trans (Finset.sum_congr rfl fun i _ => ?_) h
  rw [if_pos (Subsingleton.elim _ _)]; rfl

theorem det_GG : ((MG (P := P) (L := L))ᵀ * MG (P := P) (L := L)).det =
    (∏ κ : Mo P L, wR (mom κ)) ^ 2 := by
  have h := det_modes epu (MG (P := P) (L := L))
    (fun κ => Matrix.of fun _ _ : Unit => ((wR (mom κ) : ℝ) : ℂ)) GG_modes
  have h2 : ∀ κ : Mo P L, ((Matrix.of fun _ _ : Unit => ((wR (mom κ) : ℝ) : ℂ))ᴴ * (Matrix.of fun _ _ : Unit => ((wR (mom κ) : ℝ) : ℂ))).det =
      ((wR (mom κ) ^ 2 : ℝ) : ℂ) := by
    intro κ
    rw [Matrix.det_unique, Matrix.mul_apply, Fintype.sum_unique, Matrix.conjTranspose_apply]
    change conj ((wR (mom κ) : ℝ) : ℂ) * ((wR (mom κ) : ℝ) : ℂ) = _
    rw [Complex.conj_ofReal]; push_cast; ring
  rw [Finset.prod_congr rfl fun κ _ => h2 κ, ← Complex.ofReal_prod, Finset.prod_pow] at h
  exact Complex.ofReal_injective h

omit [DecidableEq P] [Fintype P] in
theorem wR_pos (κ : Mo P L) : 0 < wR (mom κ) := by
  refine lt_of_lt_of_le ?_ (wR_mom (Λ := ∑ i, (L i : ℝ)) (fun i =>
    Finset.single_le_sum (f := fun i => (L i : ℝ)) (fun i _ => Nat.cast_nonneg _) (Finset.mem_univ i)) κ)
  have : 0 < ∑ i, (L i : ℝ) := Finset.sum_pos (fun i _ => by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne (L i))) ⟨0, Finset.mem_univ _⟩
  positivity

/-- The Gaussian integral of the gauge directions. -/
theorem gint_GG {β : ℝ} (hβ : 0 < β) :
    gint (GG (P := P) (L := L) (𝕜 := ℝ)) β = √(Real.pi / β) ^ Fintype.card (Vx P L × Fin 3) / ∏ κ : Mo P L, wR (mom κ) := by
  have h0 : 0 < ∏ κ : Mo P L, wR (mom κ) := Finset.prod_pos fun κ _ => wR_pos κ
  rw [gint_det hβ (by rw [det_GG]; positivity), det_GG, Real.sqrt_sq h0.le]

open scoped ComplexOrder in
theorem GG_coer {Λ : ℝ} (hΛ : ∀ i, (L i : ℝ) ≤ Λ) (v : Fn P L ℝ) : (4 / Λ ^ 2) ^ 2 * sq2 v ≤ sq2 (GG v) := by
  have h := coer_modes epu (MG (P := P) (L := L))
    (fun κ => Matrix.of fun _ _ : Unit => ((wR (mom κ) : ℝ) : ℂ)) GG_modes (c := (4 / Λ ^ 2) ^ 2) (fun κ => ?_) v
  · rwa [LinearMap.toMatrix'_mulVec] at h
  · have e : (Matrix.of fun _ _ : Unit => ((wR (mom κ) : ℝ) : ℂ))ᴴ * (Matrix.of fun _ _ : Unit => ((wR (mom κ) : ℝ) : ℂ)) -
        (((4 / Λ ^ 2) ^ 2 : ℝ) : ℂ) • (1 : Matrix Unit Unit ℂ) = ((wR (mom κ) ^ 2 - (4 / Λ ^ 2) ^ 2 : ℝ) : ℂ) • (1 : Matrix Unit Unit ℂ) := by
      ext a b
      rw [Matrix.sub_apply, Matrix.mul_apply, Fintype.sum_unique, Matrix.conjTranspose_apply, Matrix.smul_apply, Matrix.smul_apply,
        Subsingleton.elim a b, Matrix.one_apply_eq]
      change conj ((wR (mom κ) : ℝ) : ℂ) * ((wR (mom κ) : ℝ) : ℂ) - _ = _
      rw [Complex.conj_ofReal]; push_cast; simp only [smul_eq_mul]; ring
    rw [e]
    refine Matrix.PosSemidef.one.smul (Complex.zero_le_real.2 ?_)
    have h1 := wR_mom hΛ κ
    have h2 : 0 ≤ 4 / Λ ^ 2 := by positivity
    nlinarith
end LinkWaves
end YMR110x
#print axioms YMR110x.sym_adm
#print axioms YMR110x.cur_wv
#print axioms YMR110x.TT_wv
#print axioms YMR110x.tk_gram
#print axioms YMR110x.TT_coer
#print axioms YMR110x.gint_TT
#print axioms YMR110x.gint_GG
#print axioms YMR110x.GG_coer
