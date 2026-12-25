import PairDensity
import Weights
/-!
# YM-R110xz: the integrals over the sectors, for the group `pairGroup C`

The port of the second half of `Weights.lean` (YM-R110x).  The first half (`gint_low`, `quot_low`, `num_up` and others) and the part
`XX` with large plaquettes do not mention the group and are imported.  `K = card C`, `bK = b / (2 K)`.

* `WW`: the integral of the density over the fields on the boxes;
* `WW_up`, `WW_low`: if all components have class a, this integral is `2^(boxes) e^E c0^(3 sites) (gint TT / gint GG)`, up to the
  factor `e^(±30 η)` and the part with large plaquettes, where `η` bounds all the errors;
* `WW_far`: if every field has a large plaquette, only that part is left.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YM.Sheets (LL XX chord_gauge)
open YMR110x (a0 Box Field plaq sign Vx Lk Gf Fd flat flatF gV small co mulF TT GG dst NS gint hm avg er HaarChart)
open scoped BigOperators

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]
variable {n : Side} {P : Type} [Fintype P] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]
variable {δ : C ≃ P × (∀ i, ZMod (k i))} {tr : Axis → C} {B : P → ZMod 2}

/-- The integral over the fields on the boxes. -/
def WW (δ : C ≃ P × (∀ i, ZMod (k i))) (tr : Axis → C) (B : P → ZMod 2) (F : Config (pairGroup C) n → ℝ) : ℝ :=
  ∫ V, F (UV δ tr B V) ∂hm (Lk P (LL n k))

theorem calm_meas (t : ℝ) : MeasurableSet {V : Fd P (LL n k) | ∀ f, (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ t} := by
  have e : {V : Fd P (LL n k) | ∀ f, (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ t} =
      ⋂ f, {V : Fd P (LL n k) | (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ t} := by ext; simp
  rw [e]
  refine MeasurableSet.iInter fun f => (isClosed_le ?_ continuous_const).measurableSet
  have h1 : Continuous fun U : Config (pairGroup C) n => (pairGroup C).chord (faceValue U f) := by unfold faceValue; fun_prop
  exact h1.comp UV_cont

variable {F : Config (pairGroup C) n → ℝ} {R : PathData (pairGroup C)} {Cl : Clip} {p : BudgetPoint} {b σ A Λ E e₁ e₂ : ℝ}

/-- With the twist of class b only large plaquettes are left. -/
theorem WW_far (D : Dens F R Cl p b σ A Λ E e₁ e₂) (he : 0 ≤ e₂)
    (hV : ∀ V : Fd P (LL n k), ∃ f, p.threshold < (pairGroup C).chord (faceValue (UV δ tr B V) f)) :
    WW δ tr B F ≤ XX n p Cl b A Λ E e₁ e₂ := by
  obtain ⟨M, hM⟩ := D.env.cost
  have hi : Integrable (fun V : Fd P (LL n k) => F (UV δ tr B V)) (hm (Lk P (LL n k))) :=
    Integrable.of_bound (D.env.meas.comp UV_cont.measurable).aestronglyMeasurable M (Filter.Eventually.of_forall fun V => hM _)
  have h1 := integral_mono hi (integrable_const (XX n p Cl b A Λ E e₁ e₂)) fun V => dens_far D he (hV V)
  rwa [integral_const, probReal_univ, one_smul] at h1

variable [DecidableEq P]

/-- **The integral over a sector, from above.** -/
theorem WW_up (D : Dens F R Cl p b σ A Λ E e₁ e₂) (hb : 0 < b) (hC1 : Cl.direct ≤ 1) (he : 0 ≤ e₂) {c0 : ℝ} (hch : HaarChart c0)
    {Cf : ℝ} {kf : ℕ} (hCf : 0 < Cf) (hN : NearFlat Cf kf) {bK : ℝ} (hbK : bK = b / (2 * (Fintype.card C : ℝ)))
    (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ p, B p = 0) {Λs : ℕ} (hΛ0 : 0 < Λs) (hΛ : ∀ i, LL n k i ≤ Λs)
    (hs : Cf * Λs ^ kf * ((Fintype.card C : ℝ) * p.threshold) ≤ 1/2) {r₁ r₂ : ℝ}
    (hr₂ : r₂ = 2 * (Cf * Λs ^ kf * ((Fintype.card C : ℝ) * p.threshold))) (p1 : 0 ≤ r₁)
    (h40 : 4 * (r₁ + r₂) ≤ 1/40)
    (hx : Fintype.card (Vx P (LL n k) × Fin 3) * (8 * r₂) ^ 2 ≤ (4 / (Λs:ℝ) ^ 2) ^ 2 * (r₁ / 2) ^ 2)
    {η : ℝ} (η0 : 0 ≤ η) (η1 : η ≤ 1/2) (a1 : e₁ ≤ η)
    (a2 : price (Fintype.card C) n p b σ A Λ (Fintype.card (Vx P (LL n k))) (4 * (r₁ + r₂)) ≤ 2 * η)
    (a3 : er P (LL n k) bK (r₁ + r₂) ≤ η)
    (a4 : (Fintype.card (Vx P (LL n k)) : ℝ) * r₁ ^ 2 ≤ η)
    (a5 : Real.exp (-(3/4) * bK * (4 / (Λs:ℝ) ^ 2) ^ 2 * (r₁ / 2) ^ 2) * 2 ^ Fintype.card (Vx P (LL n k) × Fin 3) ≤ η) :
    WW δ tr B F ≤ 2 ^ Fintype.card P * (Real.exp (E + 12 * η) * (c0 ^ (3 * Fintype.card (Vx P (LL n k))) *
      (gint (TT (P := P) (L := LL n k) (𝕜 := ℝ) (rowsOf R (rows_sum D.bounds)) Cl.direct) bK /
        gint (GG (P := P) (L := LL n k) (𝕜 := ℝ)) bK))) + XX n p Cl b A Λ E e₁ e₂ := by
  classical
  have hc0 := hch.1
  have hK := card_pos' C
  have hβ : 0 < bK := by rw [hbK]; positivity
  have hΛ0' : (0:ℝ) < Λs := by exact_mod_cast hΛ0
  have hΛ' : ∀ i, (LL n k i : ℝ) ≤ Λs := fun i => by exact_mod_cast hΛ i
  have t0 := p.threshold_pos
  have p2 : 0 ≤ r₂ := by rw [hr₂]; positivity
  have hX : 0 ≤ XX n p Cl b A Λ E e₁ e₂ := mul_nonneg (Real.exp_pos _).le he
  obtain ⟨M, hM⟩ := D.env.cost
  have hM' : ∀ U, F U ≤ M := fun U => (le_abs_self _).trans (hM U)
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hM fun _ => 1)
  set G := gint (GG (P := P) (L := LL n k) (𝕜 := ℝ)) bK with hG
  set T := gint (TT (P := P) (L := LL n k) (𝕜 := ℝ) (rowsOf R (rows_sum D.bounds)) Cl.direct) bK with hT
  have G0 : 0 < G := YMR110x.gint_pos hβ (by positivity : 0 < (4 / (Λs:ℝ) ^ 2) ^ 2) (YMR110x.GG_coer hΛ')
  have T0 : 0 < T := YMR110x.gint_pos hβ (by have := Cl.quadratic_pos; positivity : 0 < Cl.direct * (4 / (Λs:ℝ) ^ 2))
    (YMR110x.TT_coer _ Cl.quadratic_pos.le hC1 hΛ')
  -- the calm part
  let F' : Fd P (LL n k) → ℝ := fun V =>
    if ∀ f, (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ p.threshold then F (UV δ tr B V) else 0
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
  have m5 := YMR110x.upper hch hβ Cl.quadratic_pos hC1 hΛ0' hΛ' (rowsOf R (rows_sum D.bounds)) m1 m2 m3 m4
    (a := 2 ^ Fintype.card P * ((c0 / (1 + 3 * r₁ ^ 2) ^ 2) ^ Fintype.card (Vx P (LL n k)) * (Real.exp (-er P (LL n k) bK (r₁ + r₂)) *
      ((1 - Real.exp (-(3/4) * bK * (4 / (Λs:ℝ) ^ 2) ^ 2 * (r₁ / 2) ^ 2) * 2 ^ Fintype.card (Vx P (LL n k) × Fin 3)) * G))))
    (r := 4 * (r₁ + r₂)) (K := Real.exp (E + 3 * η)) (Real.exp_pos _).le (fun V hV => by
      have hcalm : ∀ f, (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ p.threshold := by
        by_contra hn
        exact hV (by simp only [F']; rw [if_neg hn])
      obtain ⟨τ, s, ε, e1, e2⟩ := flat_of_calm hCf hN h1 h3 hB hΛ t0.le hcalm hs
      rw [← hr₂] at e2
      rw [← YMR110x.avg_gV _ _ τ, e1]
      exact YMR110x.avg_ge hch hβ hΛ0' hΛ' p1 p2 (by linarith) le_rfl hx s e2) (fun s ε hε => by
      simp only [F']
      split_ifs with hcalm
      · have h5 := (dens_near D hC1 h1 h3 hB s (by positivity) h40 hε hcalm).2
        rw [← hbK] at h5
        refine h5.trans ?_
        exact mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 (by linarith)) (Real.exp_pos _).le
      · positivity)
  -- the rest
  have m6 : WW δ tr B F - XX n p Cl b A Λ E e₁ e₂ ≤ ∫ V, F' V ∂hm (Lk P (LL n k)) := by
    have hi : Integrable (fun V : Fd P (LL n k) => F (UV δ tr B V)) (hm (Lk P (LL n k))) :=
      Integrable.of_bound (D.env.meas.comp UV_cont.measurable).aestronglyMeasurable M (Filter.Eventually.of_forall fun V => hM _)
    have hi' : Integrable F' (hm (Lk P (LL n k))) := Integrable.of_bound m1.aestronglyMeasurable M (Filter.Eventually.of_forall fun V => by
      rw [Real.norm_eq_abs, abs_of_nonneg (m2 V)]; exact m3 V)
    have i3 := integral_mono hi (hi'.add (integrable_const (XX n p Cl b A Λ E e₁ e₂))) fun V => by
      change F (UV δ tr B V) ≤ F' V + XX n p Cl b A Λ E e₁ e₂
      by_cases hcalm : ∀ f, (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ p.threshold
      · simp only [F']; rw [if_pos hcalm]; linarith
      · simp only [F']; rw [if_neg hcalm, zero_add]
        push Not at hcalm
        exact dens_far D he hcalm
    have i4 := integral_add hi' (integrable_const (μ := hm (Lk P (LL n k))) (XX n p Cl b A Λ E e₁ e₂))
    rw [integral_const, probReal_univ, one_smul] at i4
    have i5 : WW δ tr B F ≤ ∫ V, F' V ∂hm (Lk P (LL n k)) + XX n p Cl b A Λ E e₁ e₂ := i3.trans (le_of_eq i4)
    linarith
  -- numbers
  have n1 := YMR110x.cpow_low hc0 a4
  have n2 : Real.exp (-η) ≤ Real.exp (-er P (LL n k) bK (r₁ + r₂)) := Real.exp_le_exp.2 (by linarith)
  have n3 := YMR110x.one_sub_low a5 η0 η1
  have n4 : 2 ^ Fintype.card P * (c0 ^ Fintype.card (Vx P (LL n k)) * (Real.exp (-(9 * η)) * G)) ≤
      2 ^ Fintype.card P * ((c0 / (1 + 3 * r₁ ^ 2) ^ 2) ^ Fintype.card (Vx P (LL n k)) * (Real.exp (-er P (LL n k) bK (r₁ + r₂)) *
      ((1 - Real.exp (-(3/4) * bK * (4 / (Λs:ℝ) ^ 2) ^ 2 * (r₁ / 2) ^ 2) * 2 ^ Fintype.card (Vx P (LL n k) × Fin 3)) * G))) := by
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
theorem WW_low (D : Dens F R Cl p b σ A Λ E e₁ e₂) (hb : 0 < b) (hC1 : Cl.direct ≤ 1) {c0 : ℝ} (hch : HaarChart c0)
    {Cn : ℝ} {kn : ℕ} (hCn : 0 ≤ Cn) (hS : Stab Cn kn) {bK : ℝ} (hbK : bK = b / (2 * (Fintype.card C : ℝ)))
    (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ p, B p = 0) {Λs : ℕ} (hΛ0 : 0 < Λs) (hΛ : ∀ i, LL n k i ≤ Λs) {r : ℝ} (r0 : 0 ≤ r)
    (hr : Cn * Λs ^ kn * (5/2 * r) ≤ 1/2) (h40 : 2 * (Cn * Λs ^ kn * (5/2 * r)) + r ≤ 1/40) (ht : 20 * r ≤ p.threshold)
    {η : ℝ} (η0 : 0 ≤ η) (η1 : η ≤ 1/2) (a1 : e₁ ≤ η)
    (a2 : price (Fintype.card C) n p b σ A Λ (Fintype.card (Vx P (LL n k))) r ≤ 2 * η)
    (a3 : er P (LL n k) bK (2 * (Cn * Λs ^ kn * (5/2 * r)) + r) ≤ η)
    (a4 : ((Fintype.card (Lk P (LL n k)) : ℕ) : ℝ) * r ^ 2 ≤ 4 * η)
    (a5 : Real.exp (-(3/4) * bK * (Cl.direct * (4 / (Λs:ℝ) ^ 2)) * r ^ 2) * 2 ^ Fintype.card (Lk P (LL n k) × Fin 3) ≤ η) :
    2 ^ Fintype.card P * (Real.exp (E - 30 * η) * (c0 ^ (3 * Fintype.card (Vx P (LL n k))) *
      (gint (TT (P := P) (L := LL n k) (𝕜 := ℝ) (rowsOf R (rows_sum D.bounds)) Cl.direct) bK /
        gint (GG (P := P) (L := LL n k) (𝕜 := ℝ)) bK))) ≤ WW δ tr B F := by
  have hc0 := hch.1
  have hK := card_pos' C
  have hβ : 0 < bK := by rw [hbK]; positivity
  have hΛ0' : (0:ℝ) < Λs := by exact_mod_cast hΛ0
  have hΛ' : ∀ i, (LL n k i : ℝ) ≤ Λs := fun i => by exact_mod_cast hΛ i
  obtain ⟨M, hM⟩ := D.env.cost
  set G := gint (GG (P := P) (L := LL n k) (𝕜 := ℝ)) bK with hG
  set T := gint (TT (P := P) (L := LL n k) (𝕜 := ℝ) (rowsOf R (rows_sum D.bounds)) Cl.direct) bK with hT
  have G0 : 0 < G := YMR110x.gint_pos hβ (by positivity : 0 < (4 / (Λs:ℝ) ^ 2) ^ 2) (YMR110x.GG_coer hΛ')
  have T0 : 0 < T := YMR110x.gint_pos hβ (by have := Cl.quadratic_pos; positivity : 0 < Cl.direct * (4 / (Λs:ℝ) ^ 2))
    (YMR110x.TT_coer _ Cl.quadratic_pos.le hC1 hΛ')
  have r1 : r ≤ 1/40 := by
    have : 0 ≤ 2 * (Cn * Λs ^ kn * (5/2 * r)) := by positivity
    linarith
  have hW : 0 ≤ WW δ tr B F := integral_nonneg fun V => D.nonneg _
  have m5 := YMR110x.lower hch hβ Cl.quadratic_pos hC1 hΛ0' hΛ' (rowsOf R (rows_sum D.bounds)) (F := fun V => F (UV δ tr B V))
    (D.env.meas.comp UV_cont.measurable) (fun V => D.nonneg _) (M := M) (fun V => (le_abs_self _).trans (hM _))
    (fun τ V => by rw [gauge_cover h1 τ V, D.gauge]) (K := Real.exp (E - 3 * η)) (Real.exp_pos _).le r0
    (YMR110x.avg_le hch hS hΛ0 hΛ hβ r0 hCn hr h40) (fun s ε hε => by
      have h5 := (dens_near D hC1 h1 h3 hB s r0 r1 hε (calm_of_small h1 h3 hB s r0 r1 hε ht)).1
      rw [← hbK] at h5
      refine le_trans ?_ h5
      exact mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 (by linarith)) (Real.exp_pos _).le)
  have m6 : (2 ^ Fintype.card P * (c0 ^ Fintype.card (Vx P (LL n k)) *
      (Real.exp (er P (LL n k) bK (2 * (Cn * Λs ^ kn * (5/2 * r)) + r)) * G))) * WW δ tr B F ≤
      (2 ^ Fintype.card P * (c0 ^ Fintype.card (Vx P (LL n k)) * (Real.exp η * G))) * WW δ tr B F := by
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
end YM.Pairs
#print axioms YM.Pairs.WW_far
#print axioms YM.Pairs.WW_up
#print axioms YM.Pairs.WW_low
