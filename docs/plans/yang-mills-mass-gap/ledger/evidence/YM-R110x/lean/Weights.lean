import Density
/-!
# YM-R110x, for Section 6: the integrals over the sectors

* `quot_low`: a rough lower bound for the quotient of the two Gaussian integrals;
* `WW`: the integral of the density over the fields on the boxes;
* `WW_up`, `WW_low`: this integral is `2^(boxes) e^E c0^(3 sites) (gint TT / gint GG)`, up to the factor `e^(±30 η)` and the part
  with large plaquettes, where `η` bounds all the errors;  `WW_far`: with the twist of class b only that part is left.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open MeasureTheory Set
open YM (Signed)
open YM.Lattice (PlaqAxes)
open scoped BigOperators

/-! ### Gaussian integrals, roughly -/
section
variable {ι κ : Type} [Fintype ι] [Fintype κ] {T : (ι → ℝ) →ₗ[ℝ] (κ → ℝ)} {β c ρ : ℝ}

theorem cube_vol (hρ : 0 ≤ ρ) : (volume : Measure (ι → ℝ)).real (cube ι ρ) = (2 * ρ) ^ Fintype.card ι := by
  have h : cube ι ρ = Icc (fun _ => -ρ) (fun _ => ρ) := by
    ext y
    simp only [cube, mem_setOf_eq, abs_le, mem_Icc, Pi.le_def, forall_and]
  rw [h, measureReal_def, Real.volume_Icc_pi_toReal (by intro _; simp only; linarith), Finset.prod_const, Finset.card_univ]
  congr 1; ring

theorem gint_low (hβ : 0 < β) (hc : 0 < c) (hT : ∀ x, c * sq2 x ≤ sq2 (T x)) (hρ : 0 ≤ ρ) {S : ℝ}
    (hS : ∀ y, (∀ j, |y j| ≤ ρ) → sq2 (T y) ≤ S) : (2 * ρ) ^ Fintype.card ι * Real.exp (-β * S) ≤ gint T β := by
  have hi := gint_integrable hβ hc hT
  have h1 : ∫ _y in cube ι ρ, Real.exp (-β * S) ≤ ∫ y in cube ι ρ, Real.exp (-β * sq2 (T y)) := by
    refine setIntegral_mono_on (integrableOn_const (by
      have h : cube ι ρ = Icc (fun _ => -ρ) (fun _ => ρ) := by
        ext y
        simp only [cube, mem_setOf_eq, abs_le, mem_Icc, Pi.le_def, forall_and]
      rw [h]; exact isCompact_Icc.measure_lt_top.ne)) hi.integrableOn (cube_meas ρ) fun y hy => ?_
    exact Real.exp_le_exp.2 (by nlinarith [hS y hy])
  rw [setIntegral_const, cube_vol hρ, smul_eq_mul] at h1
  refine h1.trans ?_
  exact setIntegral_le_integral hi (Filter.Eventually.of_forall fun y => (Real.exp_pos _).le)

theorem gint_up (hβ : 0 < β) (hc : 0 < c) (hT : ∀ x, c * sq2 x ≤ sq2 (T x)) : gint T β ≤ √(Real.pi / (β * c)) ^ Fintype.card ι := by
  rw [← gint_one (ι := ι) (β * c)]
  refine integral_mono (gint_integrable hβ hc hT) (gauss_prod (by positivity)) fun x => ?_
  exact Real.exp_le_exp.2 (by nlinarith [hT x])
end

section
variable {P : Type} {L : Fin 4 → ℕ} [Fintype P] [∀ i, NeZero (L i)]

theorem ellm_le (R : Rows) {A : ℝ} (hA : ∀ Q, ∑' m, |R.c Q m| ≤ A) (s : Signed) (Q : PlaqAxes) {y : Gf P L ℝ} {B : ℝ} (hB : 0 ≤ B)
    (h : ∀ i, |y i| ≤ B) (q) : |ellm R s Q y q| ≤ A * (4 * B) := by
  have h1 : ∀ m, ‖((R.c Q m : ℝ) : ℝ) * sfw (rot s (R.w Q m)) (cur s (R.q Q m) y) q‖ ≤ |R.c Q m| * (4 * B) := fun m => by
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_left (sfw_le _ (cur_le s (R.q Q m) h) q) (norm_nonneg _)
  have h2 := tsum_of_norm_bounded ((R.sum Q).mul_right (4 * B)).hasSum h1
  rw [tsum_mul_right] at h2
  exact h2.trans (mul_le_mul_of_nonneg_right (hA Q) (by positivity))

/-- A bound for the quadratic form in terms of the largest coordinate. -/
theorem TT_sup (R : Rows) {A lam : ℝ} (hA : ∀ Q, ∑' m, |R.c Q m| ≤ A) (l0 : 0 ≤ lam) (l1 : lam ≤ 1) {y : Gf P L ℝ} {B : ℝ} (hB : 0 ≤ B)
    (h : ∀ i, |y i| ≤ B) : sq2 (TT R lam y) ≤ Fintype.card (Vx P L × Fin 3) * ((160 + 96 * A ^ 2) * B ^ 2) := by
  have hN := NS_pos
  set N : ℝ := ((Fintype.card (Vx P L × Fin 3) : ℕ) : ℝ) with hNd
  have N0 : 0 ≤ N := Nat.cast_nonneg _
  have a1 : ∀ s Q, lam * sq2 (cur s Q y) + sq2 (ellm R s Q y) ≤ N * (16 * (1 + A ^ 2) * B ^ 2) := fun s Q => by
    have h1 := sq2_le (v := cur s Q y) (r := 4 * B) fun q => cur_le (𝕜 := ℝ) (y := y) (B := B) s Q h q
    have h2 := sq2_le (v := ellm R s Q y) fun q => ellm_le R hA s Q hB h q
    have h3 : lam * sq2 (cur s Q y) ≤ sq2 (cur s Q y) := mul_le_of_le_one_left (sq2_nonneg _) l1
    rw [← hNd] at h1 h2
    nlinarith
  have a2 : ∑ s : Signed, ∑ Q : PlaqAxes, (lam * sq2 (cur s Q y) + sq2 (ellm R s Q y)) ≤ NS * (6 * (N * (16 * (1 + A ^ 2) * B ^ 2))) := by
    refine (Finset.sum_le_sum fun s _ => Finset.sum_le_sum fun Q _ => a1 s Q).trans (le_of_eq ?_)
    simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    rw [show Fintype.card PlaqAxes = 6 by decide]
    unfold NS; push_cast; ring
  have a3 := sq2_le fun q => dst_le h q
  rw [← hNd] at a3
  rw [sq2_TT R l0]
  have a4 : NS⁻¹ * ∑ s : Signed, ∑ Q : PlaqAxes, (lam * sq2 (cur s Q y) + sq2 (ellm R s Q y)) ≤ 6 * (N * (16 * (1 + A ^ 2) * B ^ 2)) := by
    rw [inv_mul_le_iff₀ hN]; exact a2
  nlinarith

omit [∀ i, NeZero (L i)] in
theorem card_Lk [∀ i, NeZero (L i)] : Fintype.card (Lk P L) = 4 * Fintype.card (Vx P L) := by
  rw [Fintype.card_prod, Fintype.card_fin]; ring

/-- **A rough lower bound for the quotient of the Gaussian integrals.** -/
theorem quot_low [DecidableEq P] (R : Rows) {A lam b Λ : ℝ} (hA : ∀ Q, ∑' m, |R.c Q m| ≤ A) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hb : 1 ≤ b) (hΛ1 : 1 ≤ Λ)
    (hΛ : ∀ i, (L i : ℝ) ≤ Λ) : Real.exp (-((Fintype.card (Vx P L) : ℝ) * (6 * Real.log b + 7 + 4 * A ^ 2 + 12 * Λ ^ 2))) ≤
      gint (TT (P := P) (L := L) (𝕜 := ℝ) R lam) (b / 72) / gint (GG (P := P) (L := L) (𝕜 := ℝ)) (b / 72) := by
  set M := Fintype.card (Vx P L) with hM
  have M0 : (0:ℝ) ≤ M := Nat.cast_nonneg _
  have b0 : 0 < b := by linarith
  have hβ : 0 < b / 72 := by positivity
  have hΛ0 : 0 < Λ := by linarith
  have hc : 0 < lam * (4 / Λ ^ 2) := by positivity
  have hc' : 0 < (4 / Λ ^ 2) ^ 2 := by positivity
  have c1 : Fintype.card (Lk P L × Fin 3) = 12 * M := by rw [Fintype.card_prod, card_Lk, Fintype.card_fin, ← hM]; ring
  have c2 : Fintype.card (Vx P L × Fin 3) = 3 * M := by rw [Fintype.card_prod, Fintype.card_fin, ← hM]; ring
  -- the numerator
  have hρ : 0 < (√b)⁻¹ := inv_pos.2 (Real.sqrt_pos.2 b0)
  have hρ2 : b * ((√b)⁻¹) ^ 2 = 1 := by rw [inv_pow, Real.sq_sqrt b0.le, mul_inv_cancel₀ b0.ne']
  have t1 := gint_low hβ hc (TT_coer (P := P) R hlam.le hlam1 hΛ) hρ.le fun y hy => TT_sup R hA hlam.le hlam1 hρ.le hy
  rw [c1, c2] at t1
  have t2 : Real.exp (-((M:ℝ) * (6 * Real.log b + 7 + 4 * A ^ 2))) ≤ gint (TT (P := P) (L := L) (𝕜 := ℝ) R lam) (b / 72) := by
    refine le_trans ?_ t1
    have e1 : Real.exp (-((M:ℝ) * (6 * Real.log b + 7 + 4 * A ^ 2))) =
        Real.exp (-(Real.log b / 2)) ^ (12 * M) * Real.exp (-((M:ℝ) * (7 + 4 * A ^ 2))) := by
      rw [← Real.exp_nat_mul, ← Real.exp_add]; congr 1; push_cast; ring
    have e2 : Real.exp (-(Real.log b / 2)) = (√b)⁻¹ := by
      rw [Real.exp_neg, Real.exp_half, Real.exp_log b0]
    rw [e1, e2]
    refine mul_le_mul (pow_le_pow_left₀ hρ.le (by linarith) _) (Real.exp_le_exp.2 ?_) (Real.exp_pos _).le (by positivity)
    have e3 : -(b / 72) * (((3 * M : ℕ) : ℝ) * ((160 + 96 * A ^ 2) * (√b)⁻¹ ^ 2)) = -((M:ℝ) * ((160 + 96 * A ^ 2) / 24)) * (b * ((√b)⁻¹) ^ 2) := by
      push_cast; ring
    rw [e3, hρ2]
    nlinarith
  -- the denominator
  have g0 : 0 < gint (GG (P := P) (L := L) (𝕜 := ℝ)) (b / 72) := gint_pos hβ hc' (GG_coer hΛ)
  have g1 := gint_up hβ hc' (GG_coer (P := P) hΛ)
  rw [c2] at g1
  have g2 : √(Real.pi / (b / 72 * (4 / Λ ^ 2) ^ 2)) ≤ 4 * Λ ^ 2 := by
    rw [Real.sqrt_le_left (by positivity), div_le_iff₀ (by positivity)]
    have e : (4 * Λ ^ 2) ^ 2 * (b / 72 * (4 / Λ ^ 2) ^ 2) = b * (256 / 72) := by field_simp; ring
    rw [e]
    linarith [Real.pi_lt_d2]
  have g3 : gint (GG (P := P) (L := L) (𝕜 := ℝ)) (b / 72) ≤ Real.exp ((M:ℝ) * (12 * Λ ^ 2)) := by
    refine g1.trans ((pow_le_pow_left₀ (Real.sqrt_nonneg _) (g2.trans ?_) _).trans (le_of_eq (Real.exp_nat_mul (4 * Λ ^ 2) (3 * M)).symm |>.trans ?_))
    · linarith [Real.add_one_le_exp (4 * Λ ^ 2)]
    · refine le_of_eq ?_
      congr 1; push_cast; ring
  rw [le_div_iff₀ g0]
  calc _ ≤ Real.exp (-((M:ℝ) * (6 * Real.log b + 7 + 4 * A ^ 2 + 12 * Λ ^ 2))) * Real.exp ((M:ℝ) * (12 * Λ ^ 2)) :=
        mul_le_mul_of_nonneg_left g3 (Real.exp_pos _).le
    _ = Real.exp (-((M:ℝ) * (6 * Real.log b + 7 + 4 * A ^ 2))) := by rw [← Real.exp_add]; congr 1; ring
    _ ≤ _ := t2
end

/-! ### Numbers -/
theorem cpow_low {c0 r η : ℝ} {M : ℕ} (h0 : 0 < c0) (h : (M:ℝ) * r ^ 2 ≤ η) :
    c0 ^ M * Real.exp (-(6 * η)) ≤ (c0 / (1 + 3 * r ^ 2) ^ 2) ^ M := by
  have h1 : (1 + 3 * r ^ 2) ^ 2 ≤ Real.exp (6 * r ^ 2) := by
    have h2 : 1 + 3 * r ^ 2 ≤ Real.exp (3 * r ^ 2) := by linarith [Real.add_one_le_exp (3 * r ^ 2)]
    have h3 := pow_le_pow_left₀ (by positivity : 0 ≤ 1 + 3 * r ^ 2) h2 2
    rwa [← Real.exp_nat_mul, show ((2:ℕ):ℝ) * (3 * r ^ 2) = 6 * r ^ 2 by push_cast; ring] at h3
  have h4 : c0 * Real.exp (-(6 * r ^ 2)) ≤ c0 / (1 + 3 * r ^ 2) ^ 2 := by
    rw [le_div_iff₀ (by positivity), mul_assoc]
    refine mul_le_of_le_one_right h0.le ?_
    rw [Real.exp_neg, inv_mul_le_iff₀ (Real.exp_pos _), mul_one]; exact h1
  refine le_trans ?_ (pow_le_pow_left₀ (by positivity) h4 M)
  rw [mul_pow, ← Real.exp_nat_mul]
  refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) (by positivity)
  nlinarith

theorem one_sub_low {τ η : ℝ} (h : τ ≤ η) (h0 : 0 ≤ η) (h1 : η ≤ 1/2) : Real.exp (-(2 * η)) ≤ 1 - τ := by
  rw [Real.exp_neg, inv_le_iff_one_le_mul₀ (Real.exp_pos _)]
  have h2 := Real.add_one_le_exp (2 * η)
  nlinarith

theorem num_up {a' a W X Z Y : ℝ} (ha : 0 < a') (h1 : a' ≤ a) (h2 : a * (W - X) ≤ Z) (h3 : Z ≤ a' * Y) (hY : 0 ≤ Y) : W ≤ Y + X := by
  by_cases h : W - X ≤ 0
  · linarith
  · have h4 := mul_le_mul_of_nonneg_right h1 (not_le.1 h).le
    have h5 := le_of_mul_le_mul_left ((h4.trans h2).trans h3) ha
    linarith
end YMR110x

namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (a0 Box Field plaq sign Vx Lk Gf Fd flat flatF gV small co mulF TT GG dst NS gint hm avg er HaarChart)
open scoped BigOperators

section
variable {n : Side} {P : Type} {k : Fin 4 → ℕ} [∀ i, NeZero (k i)] [Fintype P]
variable {δ : Copy ≃ P × (∀ i, ZMod (k i))} {φ : Copy → Axis → ZMod 2} {h : Axis → Comp}

/-- The integral over the fields on the boxes. -/
def WW (δ : Copy ≃ P × (∀ i, ZMod (k i))) (φ : Copy → Axis → ZMod 2) (h : Axis → Comp) (F : Config sheetGroup n → ℝ) : ℝ :=
  ∫ V, F (UV δ φ h V) ∂hm (Lk P (LL n k))

/-- The part with large plaquettes. -/
def XX (n : Side) (p : BudgetPoint) (C : Clip) (b A Λ E e₁ e₂ : ℝ) : ℝ :=
  Real.exp (E + e₁ + Fintype.card (Site n) * PathData.loopsPrice p b A Λ - b * (NS⁻¹ * (C.linear * p.threshold ^ 2))) * e₂

theorem calm_meas (t : ℝ) : MeasurableSet {V : Fd P (LL n k) | ∀ f, sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ t} := by
  have e : {V : Fd P (LL n k) | ∀ f, sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ t} =
      ⋂ f, {V : Fd P (LL n k) | sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ t} := by ext; simp
  rw [e]
  refine MeasurableSet.iInter fun f => (isClosed_le ?_ continuous_const).measurableSet
  have h1 : Continuous fun U : Config sheetGroup n => sheetGroup.chord (faceValue U f) := by unfold faceValue; fun_prop
  exact h1.comp UV_cont

variable {F : Config sheetGroup n → ℝ} {R : PathData sheetGroup} {C : Clip} {p : BudgetPoint} {b σ A Λ E e₁ e₂ : ℝ}

/-- With the twist of class b only large plaquettes are left. -/
theorem WW_far (D : Dens F R C p b σ A Λ E e₁ e₂) (he : 0 ≤ e₂)
    (hV : ∀ V : Fd P (LL n k), ∃ f, p.threshold < sheetGroup.chord (faceValue (UV δ φ h V) f)) :
    WW δ φ h F ≤ XX n p C b A Λ E e₁ e₂ := by
  obtain ⟨M, hM⟩ := D.env.cost
  have hi : Integrable (fun V : Fd P (LL n k) => F (UV δ φ h V)) (hm (Lk P (LL n k))) :=
    Integrable.of_bound (D.env.meas.comp UV_cont.measurable).aestronglyMeasurable M (Filter.Eventually.of_forall fun V => hM _)
  have h1 := integral_mono hi (integrable_const (XX n p C b A Λ E e₁ e₂)) fun V => dens_far D he (hV V)
  rwa [integral_const, probReal_univ, one_smul] at h1

variable [DecidableEq P]

/-- **The integral over a sector, from above.** -/
theorem WW_up (D : Dens F R C p b σ A Λ E e₁ e₂) (hb : 0 < b) (hC1 : C.direct ≤ 1) (he : 0 ≤ e₂) {c0 : ℝ} (hch : HaarChart c0)
    {Cf : ℝ} {kf : ℕ} (hCf : 0 < Cf)
    (hN : ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) → ∀ (U : Field L) (δ : ℝ), 0 ≤ δ →
      (∀ x i j, i < j → 1 - sign false x i j * a0 (plaq U x i j) ≤ δ ^ 2) → Cf * Λ ^ kf * δ ≤ 1 →
      ∃ (g : Box L → YMR110x.SU2) (s : Fin 2 → Bool), ∀ x i,
        1 - a0 (g x * U (x, i) * (g (x + YMR110x.e i))⁻¹ * (flat s (x, i))⁻¹) ≤ (Cf * Λ ^ kf * δ) ^ 2)
    (h1 : C1 δ h) (h2 : C2 δ φ h false) {Λs : ℕ} (hΛ0 : 0 < Λs) (hΛ : ∀ i, LL n k i ≤ Λs)
    (hs : Cf * Λs ^ kf * (5 * p.threshold) ≤ 1/2) {r₁ r₂ : ℝ} (hr₂ : r₂ = 2 * (Cf * Λs ^ kf * (5 * p.threshold))) (p1 : 0 ≤ r₁)
    (h40 : 4 * (r₁ + r₂) ≤ 1/40)
    (hx : Fintype.card (Vx P (LL n k) × Fin 3) * (8 * r₂) ^ 2 ≤ (4 / (Λs:ℝ) ^ 2) ^ 2 * (r₁ / 2) ^ 2)
    {η : ℝ} (η0 : 0 ≤ η) (η1 : η ≤ 1/2) (a1 : e₁ ≤ η)
    (a2 : price n p b σ A Λ (Fintype.card (Vx P (LL n k))) (4 * (r₁ + r₂)) ≤ 2 * η) (a3 : er P (LL n k) (b / 72) (r₁ + r₂) ≤ η)
    (a4 : (Fintype.card (Vx P (LL n k)) : ℝ) * r₁ ^ 2 ≤ η)
    (a5 : Real.exp (-(3/4) * (b / 72) * (4 / (Λs:ℝ) ^ 2) ^ 2 * (r₁ / 2) ^ 2) * 2 ^ Fintype.card (Vx P (LL n k) × Fin 3) ≤ η) :
    WW δ φ h F ≤ 2 ^ Fintype.card P * (Real.exp (E + 12 * η) * (c0 ^ (3 * Fintype.card (Vx P (LL n k))) *
      (gint (TT (P := P) (L := LL n k) (𝕜 := ℝ) (rowsOf R (rows_sum D.bounds)) C.direct) (b / 72) /
        gint (GG (P := P) (L := LL n k) (𝕜 := ℝ)) (b / 72)))) + XX n p C b A Λ E e₁ e₂ := by
  classical
  have hc0 := hch.1
  have hβ : 0 < b / 72 := by positivity
  have hΛ0' : (0:ℝ) < Λs := by exact_mod_cast hΛ0
  have hΛ' : ∀ i, (LL n k i : ℝ) ≤ Λs := fun i => by exact_mod_cast hΛ i
  have t0 := p.threshold_pos
  have p2 : 0 ≤ r₂ := by rw [hr₂]; positivity
  have hX : 0 ≤ XX n p C b A Λ E e₁ e₂ := mul_nonneg (Real.exp_pos _).le he
  obtain ⟨M, hM⟩ := D.env.cost
  have hM' : ∀ U, F U ≤ M := fun U => (le_abs_self _).trans (hM U)
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hM fun _ => 1)
  set G := gint (GG (P := P) (L := LL n k) (𝕜 := ℝ)) (b / 72) with hG
  set T := gint (TT (P := P) (L := LL n k) (𝕜 := ℝ) (rowsOf R (rows_sum D.bounds)) C.direct) (b / 72) with hT
  have G0 : 0 < G := YMR110x.gint_pos hβ (by positivity : 0 < (4 / (Λs:ℝ) ^ 2) ^ 2) (YMR110x.GG_coer hΛ')
  have T0 : 0 < T := YMR110x.gint_pos hβ (by have := C.quadratic_pos; positivity : 0 < C.direct * (4 / (Λs:ℝ) ^ 2))
    (YMR110x.TT_coer _ C.quadratic_pos.le hC1 hΛ')
  -- the calm part
  let F' : Fd P (LL n k) → ℝ := fun V => if ∀ f, sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ p.threshold then F (UV δ φ h V) else 0
  have m1 : Measurable F' := Measurable.ite (calm_meas _) (D.env.meas.comp UV_cont.measurable) measurable_const
  have m2 : ∀ V, 0 ≤ F' V := fun V => by
    simp only [F']; split_ifs
    · exact D.nonneg _
    · exact le_rfl
  have m3 : ∀ V, F' V ≤ M := fun V => by
    simp only [F']; split_ifs
    · exact hM' _
    · exact M0
  have m4 : ∀ τ V, F' (gV τ V) = F' V := fun τ V => by
    simp only [F']
    rw [gauge_cover h1 τ V, D.gauge]
    simp only [chord_gauge]
  have m5 := YMR110x.upper hch hβ C.quadratic_pos hC1 hΛ0' hΛ' (rowsOf R (rows_sum D.bounds)) m1 m2 m3 m4
    (a := 2 ^ Fintype.card P * ((c0 / (1 + 3 * r₁ ^ 2) ^ 2) ^ Fintype.card (Vx P (LL n k)) * (Real.exp (-er P (LL n k) (b / 72) (r₁ + r₂)) *
      ((1 - Real.exp (-(3/4) * (b / 72) * (4 / (Λs:ℝ) ^ 2) ^ 2 * (r₁ / 2) ^ 2) * 2 ^ Fintype.card (Vx P (LL n k) × Fin 3)) * G))))
    (r := 4 * (r₁ + r₂)) (K := Real.exp (E + 3 * η)) (Real.exp_pos _).le (fun V hV => by
      have hcalm : ∀ f, sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ p.threshold := by
        by_contra hn
        exact hV (by simp only [F']; rw [if_neg hn])
      obtain ⟨τ, s, ε, e1, e2⟩ := flat_of_calm hCf hN h1 h2 hΛ t0.le hcalm hs
      rw [← hr₂] at e2
      rw [← YMR110x.avg_gV _ _ τ, e1]
      exact YMR110x.avg_ge hch hβ hΛ0' hΛ' p1 p2 (by linarith) le_rfl hx s e2) (fun s ε hε => by
      simp only [F']
      split_ifs with hcalm
      · refine (dens_near D hC1 h1 h2 s (by positivity) h40 hε hcalm).2.trans ?_
        exact mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 (by linarith)) (Real.exp_pos _).le
      · positivity)
  -- the rest
  have m6 : WW δ φ h F - XX n p C b A Λ E e₁ e₂ ≤ ∫ V, F' V ∂hm (Lk P (LL n k)) := by
    have hi : Integrable (fun V : Fd P (LL n k) => F (UV δ φ h V)) (hm (Lk P (LL n k))) :=
      Integrable.of_bound (D.env.meas.comp UV_cont.measurable).aestronglyMeasurable M (Filter.Eventually.of_forall fun V => hM _)
    have hi' : Integrable F' (hm (Lk P (LL n k))) := Integrable.of_bound m1.aestronglyMeasurable M (Filter.Eventually.of_forall fun V => by
      rw [Real.norm_eq_abs, abs_of_nonneg (m2 V)]; exact m3 V)
    have h3 := integral_mono hi (hi'.add (integrable_const (XX n p C b A Λ E e₁ e₂))) fun V => by
      change F (UV δ φ h V) ≤ F' V + XX n p C b A Λ E e₁ e₂
      by_cases hcalm : ∀ f, sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ p.threshold
      · simp only [F']; rw [if_pos hcalm]; linarith
      · simp only [F']; rw [if_neg hcalm, zero_add]
        push Not at hcalm
        exact dens_far D he hcalm
    have h4 := integral_add hi' (integrable_const (μ := hm (Lk P (LL n k))) (XX n p C b A Λ E e₁ e₂))
    rw [integral_const, probReal_univ, one_smul] at h4
    have h5 : WW δ φ h F ≤ ∫ V, F' V ∂hm (Lk P (LL n k)) + XX n p C b A Λ E e₁ e₂ := h3.trans (le_of_eq h4)
    linarith
  -- numbers
  have n1 := YMR110x.cpow_low hc0 a4
  have n2 : Real.exp (-η) ≤ Real.exp (-er P (LL n k) (b / 72) (r₁ + r₂)) := Real.exp_le_exp.2 (by linarith)
  have n3 := YMR110x.one_sub_low a5 η0 η1
  have n4 : 2 ^ Fintype.card P * (c0 ^ Fintype.card (Vx P (LL n k)) * (Real.exp (-(9 * η)) * G)) ≤
      2 ^ Fintype.card P * ((c0 / (1 + 3 * r₁ ^ 2) ^ 2) ^ Fintype.card (Vx P (LL n k)) * (Real.exp (-er P (LL n k) (b / 72) (r₁ + r₂)) *
      ((1 - Real.exp (-(3/4) * (b / 72) * (4 / (Λs:ℝ) ^ 2) ^ 2 * (r₁ / 2) ^ 2) * 2 ^ Fintype.card (Vx P (LL n k) × Fin 3)) * G))) := by
    refine mul_le_mul_of_nonneg_left ?_ (by positivity)
    calc _ = (c0 ^ Fintype.card (Vx P (LL n k)) * Real.exp (-(6 * η))) * (Real.exp (-η) * (Real.exp (-(2 * η)) * G)) := by
          rw [show -(9 * η) = -(6 * η) + (-η + -(2 * η)) by ring, Real.exp_add, Real.exp_add]; ring
      _ ≤ _ := mul_le_mul n1 (mul_le_mul n2 (mul_le_mul_of_nonneg_right n3 G0.le) (by positivity) (Real.exp_pos _).le)
          (by positivity) (by positivity)
  have n5 : 0 < 2 ^ Fintype.card P * (c0 ^ Fintype.card (Vx P (LL n k)) * (Real.exp (-(9 * η)) * G)) := by positivity
  refine YMR110x.num_up n5 n4 ((mul_le_mul_of_nonneg_left m6 (n5.le.trans n4)).trans m5) (le_of_eq ?_) (by positivity)
  have q1 : Real.exp (E + 3 * η) = Real.exp (-(9 * η)) * Real.exp (E + 12 * η) := by rw [← Real.exp_add]; congr 1; ring
  have q2 : c0 ^ Fintype.card (Lk P (LL n k)) = c0 ^ Fintype.card (Vx P (LL n k)) * c0 ^ (3 * Fintype.card (Vx P (LL n k))) := by
    rw [YMR110x.card_Lk, ← pow_add]; congr 1; ring
  have q3 : T = G * (T / G) := by rw [mul_div_cancel₀ _ G0.ne']
  have q4 : (4:ℝ) ^ Fintype.card P = 2 ^ Fintype.card P * 2 ^ Fintype.card P := by rw [← mul_pow]; norm_num
  rw [q1, q2, q4]
  calc _ = 2 ^ Fintype.card P * 2 ^ Fintype.card P * (Real.exp (-(9 * η)) * Real.exp (E + 12 * η)) *
          (c0 ^ Fintype.card (Vx P (LL n k)) * c0 ^ (3 * Fintype.card (Vx P (LL n k)))) * T := by rw [hT]; ring
    _ = 2 ^ Fintype.card P * 2 ^ Fintype.card P * (Real.exp (-(9 * η)) * Real.exp (E + 12 * η)) *
          (c0 ^ Fintype.card (Vx P (LL n k)) * c0 ^ (3 * Fintype.card (Vx P (LL n k)))) * (G * (T / G)) := by rw [← q3]
    _ = _ := by ring

/-- **The integral over a sector, from below.** -/
theorem WW_low (D : Dens F R C p b σ A Λ E e₁ e₂) (hb : 0 < b) (hC1 : C.direct ≤ 1) {c0 : ℝ} (hch : HaarChart c0)
    {Cn : ℝ} {kn : ℕ} (hCn : 0 ≤ Cn)
    (hS : ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) →
      ∀ (t : Box L → YMR110x.SU2) (s s' : Fin 2 → Bool) (δ : ℝ), 0 ≤ δ →
        (∀ x i, 1 - a0 (t x * flat s (x, i) * (t (x + YMR110x.e i))⁻¹ * (flat s' (x, i))⁻¹) ≤ δ ^ 2) → Cn * Λ ^ kn * δ ≤ 1 →
          s = s' ∧ ((∀ x, 1 - a0 (t x) ≤ (Cn * Λ ^ kn * δ) ^ 2) ∨ ∀ x, 1 - a0 (YMR110x.mone * t x) ≤ (Cn * Λ ^ kn * δ) ^ 2))
    (h1 : C1 δ h) (h2 : C2 δ φ h false) {Λs : ℕ} (hΛ0 : 0 < Λs) (hΛ : ∀ i, LL n k i ≤ Λs) {r : ℝ} (r0 : 0 ≤ r)
    (hr : Cn * Λs ^ kn * (5/2 * r) ≤ 1/2) (h40 : 2 * (Cn * Λs ^ kn * (5/2 * r)) + r ≤ 1/40) (ht : 20 * r ≤ p.threshold)
    {η : ℝ} (η0 : 0 ≤ η) (η1 : η ≤ 1/2) (a1 : e₁ ≤ η)
    (a2 : price n p b σ A Λ (Fintype.card (Vx P (LL n k))) r ≤ 2 * η)
    (a3 : er P (LL n k) (b / 72) (2 * (Cn * Λs ^ kn * (5/2 * r)) + r) ≤ η)
    (a4 : ((Fintype.card (Lk P (LL n k)) : ℕ) : ℝ) * r ^ 2 ≤ 4 * η)
    (a5 : Real.exp (-(3/4) * (b / 72) * (C.direct * (4 / (Λs:ℝ) ^ 2)) * r ^ 2) * 2 ^ Fintype.card (Lk P (LL n k) × Fin 3) ≤ η) :
    2 ^ Fintype.card P * (Real.exp (E - 30 * η) * (c0 ^ (3 * Fintype.card (Vx P (LL n k))) *
      (gint (TT (P := P) (L := LL n k) (𝕜 := ℝ) (rowsOf R (rows_sum D.bounds)) C.direct) (b / 72) /
        gint (GG (P := P) (L := LL n k) (𝕜 := ℝ)) (b / 72)))) ≤ WW δ φ h F := by
  have hc0 := hch.1
  have hβ : 0 < b / 72 := by positivity
  have hΛ0' : (0:ℝ) < Λs := by exact_mod_cast hΛ0
  have hΛ' : ∀ i, (LL n k i : ℝ) ≤ Λs := fun i => by exact_mod_cast hΛ i
  obtain ⟨M, hM⟩ := D.env.cost
  set G := gint (GG (P := P) (L := LL n k) (𝕜 := ℝ)) (b / 72) with hG
  set T := gint (TT (P := P) (L := LL n k) (𝕜 := ℝ) (rowsOf R (rows_sum D.bounds)) C.direct) (b / 72) with hT
  have G0 : 0 < G := YMR110x.gint_pos hβ (by positivity : 0 < (4 / (Λs:ℝ) ^ 2) ^ 2) (YMR110x.GG_coer hΛ')
  have T0 : 0 < T := YMR110x.gint_pos hβ (by have := C.quadratic_pos; positivity : 0 < C.direct * (4 / (Λs:ℝ) ^ 2))
    (YMR110x.TT_coer _ C.quadratic_pos.le hC1 hΛ')
  have r1 : r ≤ 1/40 := by
    have : 0 ≤ 2 * (Cn * Λs ^ kn * (5/2 * r)) := by positivity
    linarith
  have hW : 0 ≤ WW δ φ h F := integral_nonneg fun V => D.nonneg _
  have m5 := YMR110x.lower hch hβ C.quadratic_pos hC1 hΛ0' hΛ' (rowsOf R (rows_sum D.bounds)) (F := fun V => F (UV δ φ h V))
    (D.env.meas.comp UV_cont.measurable) (fun V => D.nonneg _) (M := M) (fun V => (le_abs_self _).trans (hM _))
    (fun τ V => by rw [gauge_cover h1 τ V, D.gauge]) (K := Real.exp (E - 3 * η)) (Real.exp_pos _).le r0
    (YMR110x.avg_le hch hS hΛ0 hΛ hβ r0 hCn hr h40) (fun s ε hε => by
      refine le_trans ?_ (dens_near D hC1 h1 h2 s r0 r1 hε (calm_of_small h1 h2 s r0 r1 hε ht)).1
      exact mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 (by linarith)) (Real.exp_pos _).le)
  have m6 : (2 ^ Fintype.card P * (c0 ^ Fintype.card (Vx P (LL n k)) *
      (Real.exp (er P (LL n k) (b / 72) (2 * (Cn * Λs ^ kn * (5/2 * r)) + r)) * G))) * WW δ φ h F ≤
      (2 ^ Fintype.card P * (c0 ^ Fintype.card (Vx P (LL n k)) * (Real.exp η * G))) * WW δ φ h F := by
    refine mul_le_mul_of_nonneg_right ?_ hW
    gcongr
  have n1 := YMR110x.cpow_low hc0 a4
  have n3 := YMR110x.one_sub_low a5 η0 η1
  have n5 : 0 < 2 ^ Fintype.card P * (c0 ^ Fintype.card (Vx P (LL n k)) * (Real.exp η * G)) := by positivity
  refine le_of_mul_le_mul_left (le_trans ?_ (m5.trans m6)) n5
  have q1 : Real.exp η * Real.exp (E - 30 * η) = Real.exp (E - 3 * η) * (Real.exp (-(6 * (4 * η))) * Real.exp (-(2 * η))) := by
    rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_add]; congr 1; ring
  have q2 : c0 ^ Fintype.card (Lk P (LL n k)) = c0 ^ Fintype.card (Vx P (LL n k)) * c0 ^ (3 * Fintype.card (Vx P (LL n k))) := by
    rw [YMR110x.card_Lk, ← pow_add]; congr 1; ring
  have q3 : G * (T / G) = T := mul_div_cancel₀ _ G0.ne'
  have q4 : (4:ℝ) ^ Fintype.card P = 2 ^ Fintype.card P * 2 ^ Fintype.card P := by rw [← mul_pow]; norm_num
  calc _ = 2 ^ Fintype.card P * 2 ^ Fintype.card P * (Real.exp η * Real.exp (E - 30 * η)) *
          (c0 ^ Fintype.card (Vx P (LL n k)) * c0 ^ (3 * Fintype.card (Vx P (LL n k)))) * (G * (T / G)) := by ring
    _ = 4 ^ Fintype.card P * (Real.exp (E - 3 * η) * ((c0 ^ Fintype.card (Lk P (LL n k)) * Real.exp (-(6 * (4 * η)))) *
          (Real.exp (-(2 * η)) * T))) := by rw [q1, q3, ← q2, ← q4]; ring
    _ ≤ _ := by
          refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left ?_ (Real.exp_pos _).le) (by positivity)
          exact mul_le_mul n1 (mul_le_mul_of_nonneg_right n3 T0.le) (by positivity) (by positivity)
end
end YM.Sheets
#print axioms YMR110x.quot_low
#print axioms YM.Sheets.WW_far
#print axioms YM.Sheets.WW_up
#print axioms YM.Sheets.WW_low
