import Expand
import SectorInt
import SectorWeights
import YM.Next.RANK.Determinant
/-!
# YM-R110x, for Section 6: the density of the coarsest lattice on the covering boxes

* `cen_of_flat`: the transport of a flat field around a plaquette is central;
* `rowB_of`, `adm_of`: the budgets of the source give the hypotheses of `Expand.lean` and of `Grid.lean`;
* `Dens`: what is used about the density, `dens_of`: every selected history has it;
* `dens_near`: the density near a flat field, from both sides;
* `calm_of_small`: near a flat field no plaquette is large;  `flat_of_calm`: without large plaquettes a field is near a flat
  field, up to a gauge transformation (`near_flat` of YM-R110xb);  `no_calm_b`: with the twist of class b there is always a
  large plaquette.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (haar a0 im sq2 Box Field plaq sign Vx Lk Gf Fd tv mvw fcv LV EV Rows rot flat flatF gV gn small co mulF Cen RowB TT dst KE NS dE sym)
open scoped BigOperators

section
variable {n : Side} {P : Type} {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]
variable {δ : Copy ≃ P × (∀ i, ZMod (k i))} {φ : Copy → Axis → ZMod 2} {h : Axis → Comp}

theorem cen_of_flat (h1 : C1 δ h) (h2 : C2 δ φ h false) (s : P → Fin 2 → Bool) : Cen (P := P) (L := LL n k) s := by
  intro σ Q y u
  obtain ⟨⟨z, c⟩, hzc⟩ := (chi n δ).surjective y
  obtain ⟨a, τ, -, H⟩ := travel_cover (φ := φ) h1 (rot σ (square Q.1.1 Q.1.2)) z
  have h3 := H (flatF s)
  rw [fla_rot (flat_fla h1 h2 s) σ Q z] at h3
  have h4 : cen (τ c) * tv (flatF s) (chi n δ (z, c)) (rot σ (square Q.1.1 Q.1.2)) = 1 :=
    congrFun (Phi_inj (h3.symm.trans Phi_one.symm)).2 c
  rw [hzc] at h4
  rw [← inv_eq_of_mul_eq_one_right h4, inv_mul_eq_iff_eq_mul, ← mul_assoc, cen_comm, mul_inv_cancel_right]

/-! ### The budgets of the source -/
section Budgets
variable {R : PathData sheetGroup} {C : Clip} {σ A Λ : ℝ} (hR : R.Bounds C σ A Λ)
include hR

theorem rows_sum (p : PlaqAxes) : Summable fun i => |(R.row p i).1| := by
  refine Summable.of_nonneg_of_le (fun _ => abs_nonneg _) (fun i => ?_) (hR.rows p).2.1
  exact le_mul_of_one_le_right (abs_nonneg _) (Real.one_le_exp (mul_nonneg hR.width.le (Nat.cast_nonneg _)))

theorem rows_eq (Q : PlaqAxes) (m : ℕ) : |(R.row Q m).1| * Real.exp (σ * ((R.row Q m).2.length : ℝ)) =
    |(rowsOf R (rows_sum hR)).c Q m| * Real.exp (σ * ((((rowsOf R (rows_sum hR)).w Q m).length : ℝ) + 4)) := by
  change _ = |(R.row Q m).1| * Real.exp (σ * (((R.row Q m).2.walk.length : ℝ) + 4))
  unfold Slot.length
  push_cast
  rfl

theorem rowB_of : RowB (rowsOf R (rows_sum hR)) σ A where
  pos := hR.width
  sum Q := (summable_congr (rows_eq hR Q)).1 (hR.rows Q).2.1
  le Q := by rw [← tsum_congr (rows_eq hR Q)]; exact (hR.rows Q).2.2

theorem adm_of : (sym (rowsOf R (rows_sum hR))).Admissible σ C.direct A :=
  YMR110x.sym_adm _ hR.width.le (rowB_of hR).sum (rowB_of hR).le fun Q Q' => hR.metric Q Q'

theorem budget_nonneg : 0 ≤ A :=
  (tsum_nonneg (hR.rows ⟨(0, 1), by decide⟩).1).trans (hR.rows ⟨(0, 1), by decide⟩).2.2
end Budgets

/-! ### The density -/
/-- What is used about the density `F` of the coarsest lattice.  `E` is the constant `v l⁴`, `e₁` bounds the remainder and
`e₂` the factor `g` when there is a large plaquette. -/
structure Dens (F : Config sheetGroup n → ℝ) (R : PathData sheetGroup) (C : Clip) (p : BudgetPoint) (b σ A Λ E e₁ e₂ : ℝ) : Prop where
  env : Envelope F
  gauge : ∀ t U, F (Lattice.gauge t U) = F U
  nonneg : ∀ U, 0 ≤ F U
  pos : 0 ≤ b
  bounds : R.Bounds C σ A Λ
  near : ∀ U, (∀ f, sheetGroup.chord (faceValue U f) ≤ p.threshold) →
    Real.exp (E - e₁) * Real.exp (-R.inChannels C p b U) ≤ F U ∧ F U ≤ Real.exp (E + e₁) * Real.exp (-R.inChannels C p b U)
  far : ∀ U, (∃ f, p.threshold < sheetGroup.chord (faceValue U f)) →
    F U ≤ Real.exp (E + e₁) * Real.exp (-R.inChannels C p b U) * e₂

theorem dens_of {A : History sheetGroup} (hA : A.Selected) (N p : ℕ) :
    Dens (n := A.S.side 0 p) (A.rep N p 0).eval (A.rep N p 0).path (A.levels.params 0).clip (A.rep N p 0).p A.levels.clock.bar
      (A.levels.params 0).width (A.levels.params 0).paths (2 * mu A.levels.clock.bar ^ A.levels.clock.theta (A.levels.clock.J 0))
      ((A.rep N p 0).v * ((A.S.period p).val : ℝ) ^ 4) (((A.S.period p).val : ℝ) ^ 4 * A.levels.clock.bar ^ (-(11/10) : ℝ))
      (Real.exp (((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(mu A.levels.clock.bar ^ (1/5 : ℝ)))) - 1) := by
  have c := History.clauses_of_selected hA p
  have hg := (hA.represents N p 0 (Nat.zero_le N)).good
  have h0 := rep_nonneg hA (p := p) (Nat.zero_le N)
  have hr := fun U => abs_le.1 (c.remainder N U)
  have hd := c.density N
  rw [c.clip N] at hd
  refine ⟨(A.rep N p 0).envelope hg, Next.Rank.gauge_eval hg, h0, A.levels.clock.bar_pos.le, c.budgets N, fun U hU => ?_, fun U hU => ?_⟩
  · rw [hd U, c.no_large N U hU, mul_one, ← Real.exp_add, ← Real.exp_add, ← Real.exp_add]
    exact ⟨Real.exp_le_exp.2 (by linarith [(hr U).2]), Real.exp_le_exp.2 (by linarith [(hr U).1])⟩
  · have h1 := (abs_le.1 (c.large N U hU)).2
    have h2 : 0 ≤ Real.exp (((A.S.period p).val : ℝ) ^ 4 * Real.exp (-(mu A.levels.clock.bar ^ (1/5 : ℝ)))) - 1 :=
      (abs_nonneg _).trans (c.large N U hU)
    rw [hd U, ← Real.exp_add, ← Real.exp_add]
    exact (mul_le_mul_of_nonneg_left h1 (Real.exp_pos _).le).trans
      (mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 (by linarith [(hr U).1])) h2)

theorem chord_gauge {G : Gauge} (t : Site n → G.El) (U : Config G n) (f : Face (Per n)) :
    G.chord (faceValue (Lattice.gauge t U) f) = G.chord (faceValue U f) := by
  rw [face_gauge, G.chord_conj]

/-! ### Near a flat field -/
theorem one_sub_le_im {u : YMR110x.SU2} (h0 : 0 < a0 u) : 1 - a0 u ≤ sq2 (im u) := by
  have h1 := YMR110x.sphere u
  have h2 := (abs_le.1 (YMR110x.abs_re_le u)).2
  nlinarith

/-- Near a flat field no plaquette is large. -/
theorem calm_of_small (h1 : C1 δ h) (h2 : C2 δ φ h false) (s : P → Fin 2 → Bool) {ε : Fd P (LL n k)} {r t : ℝ} (r0 : 0 ≤ r) (r1 : r ≤ 1/40)
    (hε : ε ∈ small (Lk P (LL n k)) r) (ht : 20 * r ≤ t) (f : Face (Per n)) :
    sheetGroup.chord (faceValue (UV δ φ h (mulF ε (flatF s))) f) ≤ t := by
  have h3 := face_cover h1 (flat_fla h1 h2 s) (mulF ε (flatF s)) 1 f
  rw [pull_id] at h3
  rw [h3]
  refine le_trans ?_ ht
  have hc := cen_of_flat (n := n) h1 h2 s
  have h4 : ∀ c : Copy, 1 - a0 (fcv (flatF s) (mulF ε (flatF s)) 1 f.2 (chi n δ (affine 1 0 f.1, c))) ≤ 192 * r ^ 2 := fun c => by
    obtain ⟨a1, a2⟩ := YMR110x.face_near hc (fun i => (hε i).1) (fun i => (hε i).2) r1 1 f.2 (chi n δ (affine 1 0 f.1, c))
    exact (one_sub_le_im a1).trans (YMR110x.im_face a1 fun a => (a2 a).1)
  have h5 := Finset.sum_le_sum fun c (_ : c ∈ (Finset.univ : Finset Copy)) => h4 c
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, show Fintype.card Copy = 36 from rfl] at h5
  have h6 : sheetGroup.chord (Phi (fun c => fcv (flatF s) (mulF ε (flatF s)) 1 f.2 (chi n δ (affine 1 0 f.1, c))) 0) ^ 2 ≤ (20 * r) ^ 2 := by
    rw [chord_Phi]
    push_cast at h5
    nlinarith [sq_nonneg r]
  exact (abs_le_of_sq_le_sq' h6 (by positivity)).2

variable [Fintype P]
/-- The price of the terms that are not quadratic, near a flat field. -/
def price (n : Side) (p : BudgetPoint) (b σ A Λ M r : ℝ) : ℝ :=
  Fintype.card (Site n) * PathData.loopsPrice p b A Λ + b / 72 * (KE σ A * M * r ^ 3)

/-- **The density near a flat field.** -/
theorem dens_near {F : Config sheetGroup n → ℝ} {R : PathData sheetGroup} {C : Clip} {p : BudgetPoint} {b σ A Λ E e₁ e₂ : ℝ}
    (D : Dens F R C p b σ A Λ E e₁ e₂) (hC1 : C.direct ≤ 1) (h1 : C1 δ h) (h2 : C2 δ φ h false) (s : P → Fin 2 → Bool)
    {ε : Fd P (LL n k)} {r : ℝ} (r0 : 0 ≤ r) (r1 : r ≤ 1/40) (hε : ε ∈ small (Lk P (LL n k)) r)
    (hV : ∀ f, sheetGroup.chord (faceValue (UV δ φ h (mulF ε (flatF s))) f) ≤ p.threshold) :
    Real.exp (E - e₁ - price n p b σ A Λ (Fintype.card (Vx P (LL n k))) r) *
        Real.exp (-(b / 72) * (sq2 (TT (rowsOf R (rows_sum D.bounds)) C.direct (co ε)) - sq2 (dst (co ε)))) ≤
      F (UV δ φ h (mulF ε (flatF s))) ∧ F (UV δ φ h (mulF ε (flatF s))) ≤
      Real.exp (E + e₁ + price n p b σ A Λ (Fintype.card (Vx P (LL n k))) r) *
        Real.exp (-(b / 72) * (sq2 (TT (rowsOf R (rows_sum D.bounds)) C.direct (co ε)) - sq2 (dst (co ε)))) := by
  have hb := D.pos
  have h3 := channels_near h1 (flat_fla h1 h2 s) R (rows_sum D.bounds) C p hb D.bounds hV
  have h4 := YMR110x.mean_near (rowB_of D.bounds) (budget_nonneg D.bounds) C.quadratic_pos.le hC1 (cen_of_flat (n := n) h1 h2 s)
    (fun i => (hε i).1) (fun i => (hε i).2) r0 r1
  obtain ⟨h5, h6⟩ := D.near _ hV
  have h7 := mul_le_mul_of_nonneg_left h4 (div_nonneg hb (by norm_num : (0:ℝ) ≤ 72))
  rw [← abs_of_nonneg (div_nonneg hb (by norm_num : (0:ℝ) ≤ 72)), ← abs_mul, abs_of_nonneg (div_nonneg hb (by norm_num : (0:ℝ) ≤ 72)),
    mul_sub] at h7
  have h8 := abs_le.1 h3
  have h9 := abs_le.1 h7
  constructor
  · refine le_trans ?_ h5
    rw [← Real.exp_add, ← Real.exp_add]
    refine Real.exp_le_exp.2 ?_
    unfold price
    linarith [h8.1, h8.2, h9.1, h9.2]
  · refine h6.trans ?_
    rw [← Real.exp_add, ← Real.exp_add]
    refine Real.exp_le_exp.2 ?_
    unfold price
    linarith [h8.1, h8.2, h9.1, h9.2]

/-- A large plaquette makes the density small. -/
theorem dens_far {F : Config sheetGroup n → ℝ} {R : PathData sheetGroup} {C : Clip} {p : BudgetPoint} {b σ A Λ E e₁ e₂ : ℝ}
    (D : Dens F R C p b σ A Λ E e₁ e₂) (he : 0 ≤ e₂) {U : Config sheetGroup n} (hU : ∃ f, p.threshold < sheetGroup.chord (faceValue U f)) :
    F U ≤ Real.exp (E + e₁ + Fintype.card (Site n) * PathData.loopsPrice p b A Λ - b * (NS⁻¹ * (C.linear * p.threshold ^ 2))) * e₂ := by
  refine (D.far U hU).trans (mul_le_mul_of_nonneg_right ?_ he)
  have h3 := channels_far R C p D.pos D.bounds hU
  rw [← Real.exp_add]
  exact Real.exp_le_exp.2 (by linarith)

/-- The density is bounded. -/
theorem dens_le {F : Config sheetGroup n → ℝ} {R : PathData sheetGroup} {C : Clip} {p : BudgetPoint} {b σ A Λ E e₁ e₂ : ℝ}
    (D : Dens F R C p b σ A Λ E e₁ e₂) (he : 0 ≤ e₂) (U : Config sheetGroup n) :
    F U ≤ Real.exp (E + e₁ + Fintype.card (Site n) * PathData.loopsPrice p b A Λ) * (1 + e₂) := by
  have h3 := R.whole C p b D.pos U D.bounds
  have h4 : Real.exp (E + e₁) * Real.exp (-R.inChannels C p b U) ≤
      Real.exp (E + e₁ + Fintype.card (Site n) * PathData.loopsPrice p b A Λ) := by
    rw [← Real.exp_add]; exact Real.exp_le_exp.2 (by linarith)
  have h5 := Real.exp_pos (E + e₁ + Fintype.card (Site n) * PathData.loopsPrice p b A Λ)
  by_cases hU : ∀ f, sheetGroup.chord (faceValue U f) ≤ p.threshold
  · refine ((D.near U hU).2.trans h4).trans ?_
    nlinarith
  · push Not at hU
    refine (D.far U hU).trans ((mul_le_mul_of_nonneg_right h4 he).trans ?_)
    nlinarith

/-! ### Fields without large plaquettes -/
omit [Fintype P] in
/-- Up to a gauge transformation such a field is near a flat field. -/
theorem flat_of_calm {Cf : ℝ} {kf : ℕ} (hCf : 0 < Cf)
    (hN : ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) → ∀ (U : Field L) (δ : ℝ), 0 ≤ δ →
      (∀ x i j, i < j → 1 - sign false x i j * a0 (plaq U x i j) ≤ δ ^ 2) → Cf * Λ ^ kf * δ ≤ 1 →
      ∃ (g : Box L → YMR110x.SU2) (s : Fin 2 → Bool), ∀ x i,
        1 - a0 (g x * U (x, i) * (g (x + YMR110x.e i))⁻¹ * (flat s (x, i))⁻¹) ≤ (Cf * Λ ^ kf * δ) ^ 2)
    (h1 : C1 δ h) (h2 : C2 δ φ h false) {Λ : ℕ} (hΛ : ∀ i, LL n k i ≤ Λ) {V : Fd P (LL n k)} {t : ℝ} (t0 : 0 ≤ t)
    (hV : ∀ f, sheetGroup.chord (faceValue (UV δ φ h V) f) ≤ t) (hs : Cf * Λ ^ kf * (5 * t) ≤ 1/2) :
    ∃ (τ : Vx P (LL n k) → YMR110x.SU2) (s : P → Fin 2 → Bool) (ε : Fd P (LL n k)), gV τ V = mulF ε (flatF s) ∧
      ε ∈ small (Lk P (LL n k)) (2 * (Cf * Λ ^ kf * (5 * t))) := by
  have key : ∀ p : P, ∃ (g : Box (LL n k) → YMR110x.SU2) (s : Fin 2 → Bool), ∀ x i,
      1 - a0 (g x * V ((p, x), i) * (g (x + YMR110x.e i))⁻¹ * (flat s (x, i))⁻¹) ≤ (Cf * Λ ^ kf * (5 * t)) ^ 2 := fun p =>
    hN (LL n k) Λ hΛ (fun w => V ((p, w.1), w.2)) (5 * t) (by positivity)
      (fun x i j hij => (box_small h1 h2 hV p x i j hij).trans (by nlinarith [sq_nonneg t])) (hs.trans (by norm_num))
  choose g s H using key
  refine ⟨fun y => g y.1 y.2, s, dE s (gV (fun y => g y.1 y.2) V), (YMR110x.mulF_dE s _).symm, fun i => ?_⟩
  exact YMR110x.gn_small (by positivity) hs (H i.1.1 i.1.2 i.2)

omit [Fintype P] in
/-- In class b there is always a large plaquette. -/
theorem no_calm_b {Cb : ℝ} {kb : ℕ}
    (hN : ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) → ∀ (U : Field L) (δ : ℝ), 0 ≤ δ →
      (∀ x i j, i < j → 1 - sign true x i j * a0 (plaq U x i j) ≤ δ ^ 2) → 1 ≤ Cb * Λ ^ kb * δ)
    (h1 : C1 δ h) (h2 : C2 δ φ h true) {Λ : ℕ} (hΛ : ∀ i, LL n k i ≤ Λ) {t : ℝ} (t0 : 0 ≤ t) (hs : Cb * Λ ^ kb * (5 * t) < 1) (p : P)
    (V : Fd P (LL n k)) : ∃ f, t < sheetGroup.chord (faceValue (UV δ φ h V) f) := by
  by_contra hn
  push Not at hn
  exact absurd (hN (LL n k) Λ hΛ (fun w => V ((p, w.1), w.2)) (5 * t) (by positivity)
    (fun x i j hij => (box_small h1 h2 hn p x i j hij).trans (by nlinarith [sq_nonneg t]))) (not_le.2 hs)
end
end YM.Sheets
#print axioms YM.Sheets.cen_of_flat
#print axioms YM.Sheets.adm_of
#print axioms YM.Sheets.dens_of
#print axioms YM.Sheets.dens_near
#print axioms YM.Sheets.dens_far
#print axioms YM.Sheets.flat_of_calm
#print axioms YM.Sheets.no_calm_b
