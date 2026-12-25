import PairLiftSum
import Density
/-!
# YM-R110xz: the density of the coarsest lattice on the covering boxes, for the group `pairGroup C`

The port of `Density.lean` (YM-R110x).

* `rowB_of`, `adm_of`, `Dens`, `dens_of`, `dens_far`, `dens_le` are now stated for EVERY gauge group `G`;
* `cen_of_flat`: the transport of a flat field around a plaquette is central;
* `dens_near`: the density near a flat field, from both sides, if all components have class a;
* `calm_of_small`: near a flat field no plaquette is large;  `flat_of_calm`: without large plaquettes a field is near a flat
  field, up to a gauge transformation;  `no_calm_b`: if ONE component has class b, there is always a large plaquette.

`K = card C` stands in three places: `36` becomes `K`, `72` becomes `2 K`, and the factor `5` (from `18 t² ≤ (5 t)²`) becomes `K`
(from `K / 2 * t² ≤ (K t)²`).
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YM.Sheets (cen cen_comm LL channels_far one_sub_le_im)
open YMR110x (haar a0 im sq2 Box Field plaq sign Vx Lk Gf Fd tv mvw fcv LV EV Rows rot flat flatF gV gn small co mulF Cen RowB TT dst
  KE NS dE sym)
open scoped BigOperators

/-! ### The budgets of the source, for every gauge group -/
section Budgets
variable {G : Gauge} {R : PathData G} {Cl : Clip} {σ A Λ : ℝ} (hR : R.Bounds Cl σ A Λ)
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

theorem adm_of : (sym (rowsOf R (rows_sum hR))).Admissible σ Cl.direct A :=
  YMR110x.sym_adm _ hR.width.le (rowB_of hR).sum (rowB_of hR).le fun Q Q' => hR.metric Q Q'

theorem budget_nonneg : 0 ≤ A :=
  (tsum_nonneg (hR.rows ⟨(0, 1), by decide⟩).1).trans (hR.rows ⟨(0, 1), by decide⟩).2.2
end Budgets

/-! ### The density, for every gauge group -/
section Density
variable {G : Gauge} {n : Side}

/-- What is used about the density `F` of the coarsest lattice.  `E` is the constant `v l⁴`, `e₁` bounds the remainder and
`e₂` the factor `g` when there is a large plaquette. -/
structure Dens (F : Config G n → ℝ) (R : PathData G) (Cl : Clip) (p : BudgetPoint) (b σ A Λ E e₁ e₂ : ℝ) : Prop where
  env : Envelope F
  gauge : ∀ t U, F (Lattice.gauge t U) = F U
  nonneg : ∀ U, 0 ≤ F U
  pos : 0 ≤ b
  bounds : R.Bounds Cl σ A Λ
  near : ∀ U, (∀ f, G.chord (faceValue U f) ≤ p.threshold) →
    Real.exp (E - e₁) * Real.exp (-R.inChannels Cl p b U) ≤ F U ∧ F U ≤ Real.exp (E + e₁) * Real.exp (-R.inChannels Cl p b U)
  far : ∀ U, (∃ f, p.threshold < G.chord (faceValue U f)) →
    F U ≤ Real.exp (E + e₁) * Real.exp (-R.inChannels Cl p b U) * e₂

/-- Every selected history has it. -/
theorem dens_of {A : History G} (hA : A.Selected) (N p : ℕ) :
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

variable {F : Config G n → ℝ} {R : PathData G} {Cl : Clip} {p : BudgetPoint} {b σ A Λ E e₁ e₂ : ℝ}

/-- A large plaquette makes the density small. -/
theorem dens_far (D : Dens F R Cl p b σ A Λ E e₁ e₂) (he : 0 ≤ e₂) {U : Config G n}
    (hU : ∃ f, p.threshold < G.chord (faceValue U f)) :
    F U ≤ Real.exp (E + e₁ + Fintype.card (Site n) * PathData.loopsPrice p b A Λ - b * (NS⁻¹ * (Cl.linear * p.threshold ^ 2))) * e₂ := by
  refine (D.far U hU).trans (mul_le_mul_of_nonneg_right ?_ he)
  have h3 := channels_far R Cl p D.pos D.bounds hU
  rw [← Real.exp_add]
  exact Real.exp_le_exp.2 (by linarith)

/-- The density is bounded. -/
theorem dens_le (D : Dens F R Cl p b σ A Λ E e₁ e₂) (he : 0 ≤ e₂) (U : Config G n) :
    F U ≤ Real.exp (E + e₁ + Fintype.card (Site n) * PathData.loopsPrice p b A Λ) * (1 + e₂) := by
  have h3 := R.whole Cl p b D.pos U D.bounds
  have h4 : Real.exp (E + e₁) * Real.exp (-R.inChannels Cl p b U) ≤
      Real.exp (E + e₁ + Fintype.card (Site n) * PathData.loopsPrice p b A Λ) := by
    rw [← Real.exp_add]; exact Real.exp_le_exp.2 (by linarith)
  have h5 := Real.exp_pos (E + e₁ + Fintype.card (Site n) * PathData.loopsPrice p b A Λ)
  by_cases hU : ∀ f, G.chord (faceValue U f) ≤ p.threshold
  · refine ((D.near U hU).2.trans h4).trans ?_
    nlinarith
  · push Not at hU
    refine (D.far U hU).trans ((mul_le_mul_of_nonneg_right h4 he).trans ?_)
    nlinarith
end Density

/-! ### Near a flat field -/

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]
variable {n : Side} {P : Type} [Fintype P] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)]
variable {δ : C ≃ P × (∀ i, ZMod (k i))} {tr : Axis → C} {B : P → ZMod 2}

theorem cen_of_flat (h1 : C1 δ tr) (h3 : C3 δ) (s : P → Fin 2 → Bool) : Cen (P := P) (L := LL n k) s := by
  intro σ Q y u
  obtain ⟨⟨z, c⟩, hzc⟩ := (chi n δ).surjective y
  obtain ⟨a, τ, -, H⟩ := travel_cover (n := n) (B := fun _ : P => 0) h1 (rot σ (square Q.1.1 Q.1.2)) z
  have h4 := H (flatF s)
  rw [fla_rot (flat_fla (B := fun _ : P => 0) h1 h3 (fun _ => rfl) s) σ Q z] at h4
  have h5 : cen (τ c) * tv (flatF s) (chi n δ (z, c)) (rot σ (square Q.1.1 Q.1.2)) = 1 :=
    congrFun (Phi_inj (h4.symm.trans Phi_one.symm)).2 c
  rw [hzc] at h5
  rw [← inv_eq_of_mul_eq_one_right h5, inv_mul_eq_iff_eq_mul, ← mul_assoc, cen_comm, mul_inv_cancel_right]

/-- Near a flat field no plaquette is large. -/
theorem calm_of_small (h1 : C1 δ tr) (h3 : C3 δ) (hB : ∀ p, B p = 0) (s : P → Fin 2 → Bool) {ε : Fd P (LL n k)} {r t : ℝ}
    (r0 : 0 ≤ r) (r1 : r ≤ 1/40) (hε : ε ∈ small (Lk P (LL n k)) r) (ht : 20 * r ≤ t) (f : Face (Per n)) :
    (pairGroup C).chord (faceValue (UV δ tr B (mulF ε (flatF s))) f) ≤ t := by
  have h4 := face_cover h1 (flat_fla h1 h3 hB s) (mulF ε (flatF s)) 1 f
  rw [pull_id] at h4
  rw [h4]
  refine le_trans ?_ ht
  have hc := cen_of_flat (n := n) h1 h3 s
  have h5 : ∀ c : C, 1 - a0 (fcv (flatF s) (mulF ε (flatF s)) 1 f.2 (chi n δ (affine 1 0 f.1, c))) ≤ 192 * r ^ 2 := fun c => by
    obtain ⟨a1, a2⟩ := YMR110x.face_near hc (fun i => (hε i).1) (fun i => (hε i).2) r1 1 f.2 (chi n δ (affine 1 0 f.1, c))
    exact (one_sub_le_im a1).trans (YMR110x.im_face a1 fun a => (a2 a).1)
  have h6 := Finset.sum_le_sum fun c (_ : c ∈ (Finset.univ : Finset C)) => h5 c
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at h6
  have hK := card_pos' C
  have h7 : 0 ≤ (Fintype.card C : ℝ) * r ^ 2 := by positivity
  have h8 : (pairGroup C).chord (Phi (fun c => fcv (flatF s) (mulF ε (flatF s)) 1 f.2 (chi n δ (affine 1 0 f.1, c))) 1) ^ 2 ≤
      (20 * r) ^ 2 := by
    rw [chord_Phi, div_mul_eq_mul_div, div_le_iff₀ hK]
    nlinarith [h6, h7]
  exact (abs_le_of_sq_le_sq' h8 (by positivity)).2

/-- The price of the terms that are not quadratic, near a flat field.  `K` is the number of copies. -/
def price (K : ℕ) (n : Side) (p : BudgetPoint) (b σ A Λ M r : ℝ) : ℝ :=
  Fintype.card (Site n) * PathData.loopsPrice p b A Λ + b / (2 * (K : ℝ)) * (KE σ A * M * r ^ 3)

theorem abs_mul_le {β X Y Z : ℝ} (hβ : 0 ≤ β) (h : |X - Y| ≤ Z) : |β * X - β * Y| ≤ β * Z := by
  rw [← mul_sub, abs_mul, abs_of_nonneg hβ]
  exact mul_le_mul_of_nonneg_left h hβ

/-- **The density near a flat field.** -/
theorem dens_near {F : Config (pairGroup C) n → ℝ} {R : PathData (pairGroup C)} {Cl : Clip} {p : BudgetPoint}
    {b σ A Λ E e₁ e₂ : ℝ} (D : Dens F R Cl p b σ A Λ E e₁ e₂) (hC1 : Cl.direct ≤ 1) (h1 : C1 δ tr) (h3 : C3 δ)
    (hB : ∀ p, B p = 0) (s : P → Fin 2 → Bool) {ε : Fd P (LL n k)} {r : ℝ} (r0 : 0 ≤ r) (r1 : r ≤ 1/40)
    (hε : ε ∈ small (Lk P (LL n k)) r)
    (hV : ∀ f, (pairGroup C).chord (faceValue (UV δ tr B (mulF ε (flatF s))) f) ≤ p.threshold) :
    Real.exp (E - e₁ - price (Fintype.card C) n p b σ A Λ (Fintype.card (Vx P (LL n k))) r) *
        Real.exp (-(b / (2 * (Fintype.card C : ℝ))) *
          (sq2 (TT (rowsOf R (rows_sum D.bounds)) Cl.direct (co ε)) - sq2 (dst (co ε)))) ≤
      F (UV δ tr B (mulF ε (flatF s))) ∧ F (UV δ tr B (mulF ε (flatF s))) ≤
      Real.exp (E + e₁ + price (Fintype.card C) n p b σ A Λ (Fintype.card (Vx P (LL n k))) r) *
        Real.exp (-(b / (2 * (Fintype.card C : ℝ))) *
          (sq2 (TT (rowsOf R (rows_sum D.bounds)) Cl.direct (co ε)) - sq2 (dst (co ε)))) := by
  have hb := D.pos
  have hK := card_pos' C
  have hb' : 0 ≤ b / (2 * (Fintype.card C : ℝ)) := by positivity
  have h4 := channels_near h1 (flat_fla h1 h3 hB s) R (rows_sum D.bounds) Cl p hb D.bounds hV
  have h5 := YMR110x.mean_near (rowB_of D.bounds) (budget_nonneg D.bounds) Cl.quadratic_pos.le hC1 (cen_of_flat (n := n) h1 h3 s)
    (fun i => (hε i).1) (fun i => (hε i).2) r0 r1
  obtain ⟨h6, h7⟩ := D.near _ hV
  have h8 := abs_le.1 h4
  have h9 := abs_le.1 (abs_mul_le hb' h5)
  constructor
  · refine le_trans ?_ h6
    rw [← Real.exp_add, ← Real.exp_add]
    refine Real.exp_le_exp.2 ?_
    unfold price
    linarith [h8.1, h8.2, h9.1, h9.2]
  · refine h7.trans ?_
    rw [← Real.exp_add, ← Real.exp_add]
    refine Real.exp_le_exp.2 ?_
    unfold price
    linarith [h8.1, h8.2, h9.1, h9.2]

/-! ### Fields without large plaquettes -/

variable (C) in
theorem one_le_card : (1 : ℝ) ≤ Fintype.card C := by
  have h := Fintype.card_pos (α := C)
  exact_mod_cast h

variable (C) in
theorem half_le_sq (t : ℝ) : (Fintype.card C : ℝ) / 2 * t ^ 2 ≤ ((Fintype.card C : ℝ) * t) ^ 2 := by
  have h1 := one_le_card C
  have h2 : (Fintype.card C : ℝ) / 2 ≤ (Fintype.card C : ℝ) ^ 2 := by nlinarith
  calc (Fintype.card C : ℝ) / 2 * t ^ 2 ≤ (Fintype.card C : ℝ) ^ 2 * t ^ 2 := mul_le_mul_of_nonneg_right h2 (sq_nonneg t)
    _ = ((Fintype.card C : ℝ) * t) ^ 2 := by ring

/-- The statement of `near_flat` (YM-R110xb) with its constants: a field of class a without large plaquettes is near a flat field. -/
def NearFlat (Cf : ℝ) (kf : ℕ) : Prop :=
  ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) → ∀ (U : Field L) (δ : ℝ), 0 ≤ δ →
    (∀ x i j, i < j → 1 - sign false x i j * a0 (plaq U x i j) ≤ δ ^ 2) → Cf * Λ ^ kf * δ ≤ 1 →
    ∃ (g : Box L → YMR110x.SU2) (s : Fin 2 → Bool), ∀ x i,
      1 - a0 (g x * U (x, i) * (g (x + YMR110x.e i))⁻¹ * (flat s (x, i))⁻¹) ≤ (Cf * Λ ^ kf * δ) ^ 2

/-- The statement of `no_flat_b` with its constants: every field of class b has a large plaquette. -/
def NoFlat (Cb : ℝ) (kb : ℕ) : Prop :=
  ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) → ∀ (U : Field L) (δ : ℝ), 0 ≤ δ →
    (∀ x i j, i < j → 1 - sign true x i j * a0 (plaq U x i j) ≤ δ ^ 2) → 1 ≤ Cb * Λ ^ kb * δ

/-- The statement of `stabilizer` with its constants: a gauge transformation between flat fields is near the identity or near -1. -/
def Stab (Cn : ℝ) (kn : ℕ) : Prop :=
  ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) →
    ∀ (t : Box L → YMR110x.SU2) (s s' : Fin 2 → Bool) (δ : ℝ), 0 ≤ δ →
      (∀ x i, 1 - a0 (t x * flat s (x, i) * (t (x + YMR110x.e i))⁻¹ * (flat s' (x, i))⁻¹) ≤ δ ^ 2) → Cn * Λ ^ kn * δ ≤ 1 →
        s = s' ∧ ((∀ x, 1 - a0 (t x) ≤ (Cn * Λ ^ kn * δ) ^ 2) ∨ ∀ x, 1 - a0 (YMR110x.mone * t x) ≤ (Cn * Λ ^ kn * δ) ^ 2)

/-- Up to a gauge transformation such a field is near a flat field. -/
theorem flat_of_calm {Cf : ℝ} {kf : ℕ} (hCf : 0 < Cf) (hN : NearFlat Cf kf) (h1 : C1 δ tr) (h3 : C3 δ)
    (hB : ∀ p, B p = 0) {Λ : ℕ} (hΛ : ∀ i, LL n k i ≤ Λ) {V : Fd P (LL n k)} {t : ℝ} (t0 : 0 ≤ t)
    (hV : ∀ f, (pairGroup C).chord (faceValue (UV δ tr B V) f) ≤ t)
    (hs : Cf * Λ ^ kf * ((Fintype.card C : ℝ) * t) ≤ 1/2) :
    ∃ (τ : Vx P (LL n k) → YMR110x.SU2) (s : P → Fin 2 → Bool) (ε : Fd P (LL n k)), gV τ V = mulF ε (flatF s) ∧
      ε ∈ small (Lk P (LL n k)) (2 * (Cf * Λ ^ kf * ((Fintype.card C : ℝ) * t))) := by
  have key : ∀ p : P, ∃ (g : Box (LL n k) → YMR110x.SU2) (s : Fin 2 → Bool), ∀ x i,
      1 - a0 (g x * V ((p, x), i) * (g (x + YMR110x.e i))⁻¹ * (flat s (x, i))⁻¹) ≤
        (Cf * Λ ^ kf * ((Fintype.card C : ℝ) * t)) ^ 2 := fun p => by
    refine hN (LL n k) Λ hΛ (fun w => V ((p, w.1), w.2)) ((Fintype.card C : ℝ) * t) (by positivity) (fun x i j hij => ?_)
      (hs.trans (by norm_num))
    have h5 := box_small h1 h3 hV p x i j hij
    rw [hB p, cls_zero] at h5
    exact h5.trans (half_le_sq C t)
  choose g s H using key
  refine ⟨fun y => g y.1 y.2, s, dE s (gV (fun y => g y.1 y.2) V), (YMR110x.mulF_dE s _).symm, fun i => ?_⟩
  exact YMR110x.gn_small (by positivity) hs (H i.1.1 i.1.2 i.2)

/-- If one component has class b, there is always a large plaquette. -/
theorem no_calm_b {Cb : ℝ} {kb : ℕ} (hN : NoFlat Cb kb) (h1 : C1 δ tr) (h3 : C3 δ) {Λ : ℕ} (hΛ : ∀ i, LL n k i ≤ Λ)
    {t : ℝ} (t0 : 0 ≤ t) (hs : Cb * Λ ^ kb * ((Fintype.card C : ℝ) * t) < 1) {p : P} (hp : B p = 1) (V : Fd P (LL n k)) :
    ∃ f, t < (pairGroup C).chord (faceValue (UV δ tr B V) f) := by
  by_contra hn
  push Not at hn
  refine absurd (hN (LL n k) Λ hΛ (fun w => V ((p, w.1), w.2)) ((Fintype.card C : ℝ) * t) (by positivity)
    fun x i j hij => ?_) (not_le.2 hs)
  have h5 := box_small h1 h3 hn p x i j hij
  rw [hp, cls_one] at h5
  exact h5.trans (half_le_sq C t)
end YM.Pairs
#print axioms YM.Pairs.dens_of
#print axioms YM.Pairs.dens_near
#print axioms YM.Pairs.dens_far
#print axioms YM.Pairs.calm_of_small
#print axioms YM.Pairs.flat_of_calm
#print axioms YM.Pairs.no_calm_b
