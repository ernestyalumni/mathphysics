import YM.RG.PathActions
import YM.Work.F05.Actions
import YM.Push.LOCAL_SPLITTING.Direct
import YM.Push.STATIONARY_UNIFORM.Support
import YM.Next.WARD_BIN.Wheels
/-!
# YM-R110sd, Section 3: the action of one level without its long terms

`cut r R`: the transport data `R` without the paths and atoms that are longer than `r`.

* `cut_bound`: for every field the action changes by at most `V exp (-σ r) (β (24 A² + 24 A) + 4 Λ)`.
* `cut_sum`: the new action is a sum of pieces, one for every symmetry `s` and every site `x`.  A piece is gauge invariant
  (`piece_gauge`), measurable (`piece_meas`) and reads only the links within the distance `r + 8` of the site `s x` (`piece_local`), if
  `2 ≤ t exp (r / relaxation)`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson MeasureTheory Set
open scoped BigOperators Matrix.Norms.Frobenius Classical

variable {G : Gauge} {n : Side} {k : ℕ}

/-! ### Short data -/

/-- The atom `a`; its coefficients are 0 if it is longer than `r`. -/
def cutAtom (r : ℕ) (a : Atom G k) : Atom G k := ⟨a.leg, fun x => if a.length ≤ r then a.coeff x else 0⟩

/-- The data without the long terms. -/
def cut (r : ℕ) (R : PathData G) : PathData G where
  row p i := (if (R.row p i).2.length ≤ r then (R.row p i).1 else 0, (R.row p i).2)
  loop i := cutAtom r (R.loop i)
  cubic i := cutAtom r (R.cubic i)
  quartic i := cutAtom r (R.quartic i)

/-- The budgets of the source without the normalization of the quadratic form. -/
structure Weak (R : PathData G) (σ A Λ : ℝ) : Prop where
  width : 0 < σ
  rows (p : PlaqAxes) : SumBudget (fun i ↦ |(R.row p i).1| * Real.exp (σ * (R.row p i).2.length)) A
  two : SumBudget (fun i ↦ (R.loop i).budget σ) Λ
  three : SumBudget (fun i ↦ (R.cubic i).budget σ) A
  four : SumBudget (fun i ↦ (R.quartic i).budget σ) A
  invariant (i : ℕ) : (R.loop i).Invariant ∧ (R.cubic i).Invariant ∧ (R.quartic i).Invariant

variable {R : PathData G} {c : Clip} {p : BudgetPoint} {σ A Λ β : ℝ} {r : ℕ}

theorem weak_of (h : R.Bounds c σ A Λ) : Weak R σ A Λ := ⟨h.width, h.rows, h.two, h.three, h.four, h.invariant⟩

theorem budget_nn (a : Atom G k) (σ : ℝ) : 0 ≤ a.budget σ := by unfold Atom.budget Atom.magnitude; positivity

theorem cutAtom_le (a : Atom G k) (h : a.length ≤ r) : cutAtom r a = a := by
  unfold cutAtom; simp only [if_pos h]

theorem cutAtom_poly (a : Atom G k) (h : ¬ a.length ≤ r) (x : Fin k → G.Color) : (cutAtom r a).poly x = 0 := by
  unfold cutAtom Atom.poly; simp only [if_neg h, zero_mul, Finset.sum_const_zero]

theorem cutAtom_placed (a : Atom G k) (h : ¬ a.length ≤ r) (U : Config G n) (x : Site n) : (cutAtom r a).placed p U x = 0 := by
  unfold Atom.placed
  by_cases hh : Healthy p.threshold ((cutAtom r a).footprint x) U
  · rw [masked_eq _ _ _ _ hh]; exact cutAtom_poly a h _
  · exact masked_ne _ _ _ _ hh

theorem cutAtom_budget (a : Atom G k) (σ : ℝ) : (cutAtom r a).budget σ ≤ a.budget σ := by
  by_cases h : a.length ≤ r
  · rw [cutAtom_le a h]
  · have e : (cutAtom r a).budget σ = 0 := by
      unfold Atom.budget Atom.magnitude cutAtom; simp only [if_neg h, abs_zero, Finset.sum_const_zero, zero_mul]
    rw [e]; exact budget_nn a σ

theorem budget_mono {f g : ℕ → ℝ} {C : ℝ} (hf : ∀ i, 0 ≤ f i) (hfg : ∀ i, f i ≤ g i) (h : SumBudget g C) : SumBudget f C := by
  have hs := Summable.of_nonneg_of_le hf hfg h.2.1
  exact ⟨hf, hs, (hs.tsum_le_tsum hfg h.2.1).trans h.2.2⟩

theorem cutAtom_invariant (a : Atom G k) (h : a.Invariant) : (cutAtom r a).Invariant := by
  by_cases hl : a.length ≤ r
  · rw [cutAtom_le a hl]; exact h
  · intro u x; rw [cutAtom_poly a hl, cutAtom_poly a hl]

theorem Weak.cut (h : Weak R σ A Λ) (r : ℕ) : Weak (cut r R) σ A Λ where
  width := h.width
  rows p := budget_mono (fun i => by positivity) (fun i => by
    refine mul_le_mul_of_nonneg_right ?_ (Real.exp_pos _).le
    show |(if (R.row p i).2.length ≤ r then (R.row p i).1 else 0)| ≤ _
    split
    · exact le_rfl
    · rw [abs_zero]; exact abs_nonneg _) (h.rows p)
  two := budget_mono (fun i => budget_nn _ _) (fun i => cutAtom_budget _ _) h.two
  three := budget_mono (fun i => budget_nn _ _) (fun i => cutAtom_budget _ _) h.three
  four := budget_mono (fun i => budget_nn _ _) (fun i => cutAtom_budget _ _) h.four
  invariant i := ⟨cutAtom_invariant _ (h.invariant i).1, cutAtom_invariant _ (h.invariant i).2.1,
    cutAtom_invariant _ (h.invariant i).2.2⟩

/-! ### The part that is left out -/

theorem exp_gain (hσ : 0 < σ) {l : ℕ} (h : ¬ l ≤ r) : 1 ≤ Real.exp (-(σ * r)) * Real.exp (σ * l) := by
  rw [← Real.exp_add]
  apply Real.one_le_exp
  have h1 : (r:ℝ) ≤ l := by exact_mod_cast (not_le.1 h).le
  nlinarith

theorem atom_tail (hσ : 0 < σ) (a : Atom G k) (U : Config G n) (x : Site n) :
    ‖a.placed p U x - (cutAtom r a).placed p U x‖ ≤ 2^k * Real.exp (-(σ * r)) * a.budget σ := by
  by_cases h : a.length ≤ r
  · rw [cutAtom_le a h, sub_self, norm_zero]
    have := budget_nn a σ
    positivity
  · rw [cutAtom_placed a h, sub_zero, Real.norm_eq_abs]
    refine (a.placed_bound p U x).trans ?_
    have m0 : 0 ≤ a.magnitude := by unfold Atom.magnitude; positivity
    have h1 := exp_gain (r := r) hσ h
    calc a.magnitude * 2^k = 2^k * (a.magnitude * 1) := by ring
      _ ≤ 2^k * (a.magnitude * (Real.exp (-(σ * r)) * Real.exp (σ * a.length))) := by gcongr
      _ = 2^k * Real.exp (-(σ * r)) * a.budget σ := by unfold Atom.budget; ring

theorem series_tail (hσ : 0 < σ) {F : ℕ → Atom G k} {C : ℝ} (hb : SumBudget (fun i ↦ (F i).budget σ) C) (U : Config G n) (x : Site n) :
    |PathData.atomSeries F p U x - PathData.atomSeries (fun i => cutAtom r (F i)) p U x| ≤ 2^k * Real.exp (-(σ * r)) * C := by
  have h1 := (PathData.atom_dominated F p x hσ hb).summable U
  have hb' : SumBudget (fun i ↦ (cutAtom r (F i)).budget σ) C :=
    budget_mono (fun i => budget_nn _ _) (fun i => cutAtom_budget _ _) hb
  have h2 := (PathData.atom_dominated (fun i => cutAtom r (F i)) p x hσ hb').summable U
  unfold PathData.atomSeries
  rw [← h1.tsum_sub h2, ← Real.norm_eq_abs]
  refine (tsum_of_norm_bounded (hb.2.1.mul_left (2^k * Real.exp (-(σ * r)))).hasSum fun i => atom_tail hσ (F i) U x).trans ?_
  rw [tsum_mul_left]
  exact mul_le_mul_of_nonneg_left hb.2.2 (by positivity)

theorem Weak.A0 (h : Weak R σ A Λ) : 0 ≤ A := (tsum_nonneg h.three.1).trans h.three.2.2

theorem Weak.dom (h : Weak R σ A Λ) (x : Face (Per n)) (i : ℕ) (U : Config G n) :
    ‖R.ellTerms x i U‖ ≤ |(R.row x.2 i).1| * Real.exp (σ * (R.row x.2 i).2.length) * 2 := by
  rw [PathData.ellTerms, norm_smul, Real.norm_eq_abs]
  refine mul_le_mul ?_ (Slot.eval_norm ..) (norm_nonneg _) (by positivity)
  exact le_mul_of_one_le_right (abs_nonneg _) (Real.one_le_exp (mul_nonneg h.width.le (by positivity)))

theorem Weak.sum (h : Weak R σ A Λ) (x : Face (Per n)) (U : Config G n) : Summable fun i => R.ellTerms x i U :=
  Summable.of_norm_bounded ((h.rows x.2).2.1.mul_right 2) fun i => h.dom x i U

theorem Weak.ell_le (h : Weak R σ A Λ) (x : Face (Per n)) (U : Config G n) : ‖R.ell U x‖ ≤ A * 2 := by
  refine (tsum_of_norm_bounded ((h.rows x.2).2.1.mul_right 2).hasSum fun i => h.dom x i U).trans ?_
  rw [tsum_mul_right]
  exact mul_le_mul_of_nonneg_right (h.rows x.2).2.2 (by norm_num)

theorem ell_tail (h : Weak R σ A Λ) (x : Face (Per n)) (U : Config G n) :
    ‖R.ell U x - (cut r R).ell U x‖ ≤ Real.exp (-(σ * r)) * (A * 2) := by
  have h1 := h.sum x U
  have h2 := (h.cut r).sum x U
  unfold PathData.ell
  rw [← h1.tsum_sub h2]
  refine (tsum_of_norm_bounded (((h.rows x.2).2.1.mul_right 2).mul_left (Real.exp (-(σ * r)))).hasSum fun i => ?_).trans ?_
  · by_cases hl : (R.row x.2 i).2.length ≤ r
    · have e : (cut r R).ellTerms x i U = R.ellTerms x i U := by
        unfold PathData.ellTerms cut; simp only [if_pos hl]
      rw [e, sub_self, norm_zero]; positivity
    · have e : (cut r R).ellTerms x i U = 0 := by
        unfold PathData.ellTerms cut; simp only [if_neg hl, zero_smul]
      rw [e, sub_zero, PathData.ellTerms, norm_smul, Real.norm_eq_abs]
      have h3 := exp_gain (r := r) h.width hl
      have h4 : ‖(R.row x.2 i).2.atSite U x.1‖ ≤ 2 := Slot.eval_norm ..
      calc |(R.row x.2 i).1| * ‖(R.row x.2 i).2.atSite U x.1‖ ≤ |(R.row x.2 i).1| * 2 := by gcongr
        _ = |(R.row x.2 i).1| * 1 * 2 := by ring
        _ ≤ |(R.row x.2 i).1| * (Real.exp (-(σ * r)) * Real.exp (σ * (R.row x.2 i).2.length)) * 2 := by gcongr
        _ = _ := by ring
  · rw [tsum_mul_left, tsum_mul_right]
    have := (h.rows x.2).2.2
    gcongr

theorem base_tail (h : Weak R σ A Λ) (U : Config G n) (x : Face (Per n)) :
    |R.baseTerm c p U x - (cut r R).baseTerm c p U x| ≤ Real.exp (-(σ * r)) * (4 * A^2) := by
  have h0 := h.A0
  unfold PathData.baseTerm
  rw [add_sub_add_left_eq_sub]
  split_ifs
  · have a1 := h.ell_le x U
    have a2 := (h.cut r).ell_le x U
    have a3 := (abs_norm_sub_norm_le _ _).trans (ell_tail (r := r) h x U)
    have a4 : ‖R.ell U x‖^2/2 - ‖(cut r R).ell U x‖^2/2 =
        (‖R.ell U x‖ - ‖(cut r R).ell U x‖) * ((‖R.ell U x‖ + ‖(cut r R).ell U x‖)/2) := by ring
    rw [a4, abs_mul, abs_of_nonneg (by positivity : 0 ≤ (‖R.ell U x‖ + ‖(cut r R).ell U x‖)/2)]
    calc _ ≤ Real.exp (-(σ * r)) * (A * 2) * ((A * 2 + A * 2)/2) := by gcongr
      _ = _ := by ring
  · rw [sub_self, abs_zero]; positivity

/-! ### The pieces -/

/-- The part of the action in one channel that belongs to the site `x`. -/
def spot (R : PathData G) (c : Clip) (p : BudgetPoint) (β : ℝ) (x : Site n) (U : Config G n) : ℝ :=
  β * ((∑ j, R.baseTerm c p U (x, j)) + (PathData.atomSeries R.cubic p U x + PathData.atomSeries R.quartic p U x)) +
    PathData.atomSeries R.loop p U x

theorem principal_eq (U : Config G n) : R.principal c p β U = ∑ x, spot R c p β x U := by
  unfold PathData.principal spot
  simp only [Fintype.sum_prod_type, Finset.sum_add_distrib, ← Finset.mul_sum]

/-- One piece of the action. -/
def piece (R : PathData G) (c : Clip) (p : BudgetPoint) (β : ℝ) (i : Signed × Site n) (U : Config G n) : ℝ :=
  (Fintype.card Signed : ℝ)⁻¹ * spot R c p β i.2 (pull i.1 0 U)

theorem channels_eq (U : Config G n) : R.inChannels c p β U = ∑ i, piece R c p β i U := by
  unfold PathData.inChannels piece
  rw [Fintype.sum_prod_type, Finset.mul_sum]
  refine Finset.sum_congr rfl fun s _ => ?_
  rw [principal_eq, Finset.mul_sum]

/-- The error of the cut per site. -/
def cutErr (σ A Λ β : ℝ) (r : ℕ) : ℝ := Real.exp (-(σ * r)) * (β * (24 * A^2 + 24 * A) + 4 * Λ)

theorem plaqAxes_card : Fintype.card PlaqAxes = 6 := by decide

theorem spot_tail (h : Weak R σ A Λ) (hβ : 0 ≤ β) (x : Site n) (U : Config G n) :
    |spot R c p β x U - spot (cut r R) c p β x U| ≤ cutErr σ A Λ β r := by
  have b1 : |(∑ j, R.baseTerm c p U (x, j)) - ∑ j, (cut r R).baseTerm c p U (x, j)| ≤ 6 * (Real.exp (-(σ * r)) * (4 * A^2)) := by
    rw [← Finset.sum_sub_distrib]
    refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum fun j _ => base_tail (r := r) h U (x, j)).trans (le_of_eq ?_))
    rw [Finset.sum_const, Finset.card_univ, plaqAxes_card, nsmul_eq_mul]; norm_num
  have b2 := series_tail (r := r) (p := p) h.width h.three U x
  have b3 := series_tail (r := r) (p := p) h.width h.four U x
  have b4 := series_tail (r := r) (p := p) h.width h.two U x
  have e : spot R c p β x U - spot (cut r R) c p β x U =
      β * (((∑ j, R.baseTerm c p U (x, j)) - ∑ j, (cut r R).baseTerm c p U (x, j)) +
        ((PathData.atomSeries R.cubic p U x - PathData.atomSeries (fun i => cutAtom r (R.cubic i)) p U x) +
        (PathData.atomSeries R.quartic p U x - PathData.atomSeries (fun i => cutAtom r (R.quartic i)) p U x))) +
      (PathData.atomSeries R.loop p U x - PathData.atomSeries (fun i => cutAtom r (R.loop i)) p U x) := by
    change β * ((∑ j, R.baseTerm c p U (x, j)) + (PathData.atomSeries R.cubic p U x + PathData.atomSeries R.quartic p U x)) +
      PathData.atomSeries R.loop p U x - (β * ((∑ j, (cut r R).baseTerm c p U (x, j)) +
        (PathData.atomSeries (fun i => cutAtom r (R.cubic i)) p U x + PathData.atomSeries (fun i => cutAtom r (R.quartic i)) p U x)) +
      PathData.atomSeries (fun i => cutAtom r (R.loop i)) p U x) = _
    ring
  rw [e]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_of_nonneg hβ]
  have b5 := (abs_add_le ((∑ j, R.baseTerm c p U (x, j)) - ∑ j, (cut r R).baseTerm c p U (x, j))
    ((PathData.atomSeries R.cubic p U x - PathData.atomSeries (fun i => cutAtom r (R.cubic i)) p U x) +
        (PathData.atomSeries R.quartic p U x - PathData.atomSeries (fun i => cutAtom r (R.quartic i)) p U x))).trans
    (add_le_add b1 ((abs_add_le _ _).trans (add_le_add b2 b3)))
  refine (add_le_add (mul_le_mul_of_nonneg_left b5 hβ) b4).trans (le_of_eq ?_)
  unfold cutErr; ring

/-- **The action without the long terms**, for every field. -/
theorem cut_bound (h : R.Bounds c σ A Λ) (hβ : 0 ≤ β) (r : ℕ) (U : Config G n) :
    |R.inChannels c p β U - (cut r R).inChannels c p β U| ≤ Fintype.card (Site n) * cutErr σ A Λ β r := by
  rw [channels_eq, channels_eq, ← Finset.sum_sub_distrib]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  have h1 : ∀ i ∈ (Finset.univ : Finset (Signed × Site n)), |piece R c p β i U - piece (cut r R) c p β i U| ≤
      (Fintype.card Signed : ℝ)⁻¹ * cutErr σ A Λ β r := fun i _ => by
    unfold piece
    rw [← mul_sub, abs_mul, abs_of_nonneg (by positivity : (0:ℝ) ≤ (Fintype.card Signed : ℝ)⁻¹)]
    exact mul_le_mul_of_nonneg_left (spot_tail (weak_of h) hβ i.2 _) (by positivity)
  refine (Finset.sum_le_sum h1).trans (le_of_eq ?_)
  have h2 : (Fintype.card Signed : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_prod, nsmul_eq_mul]
  push_cast
  field_simp

/-! ### Gauge invariance and measurability -/

theorem Weak.ell_gauge (h : Weak R σ A Λ) (U : Config G n) (t : Site n → G.El) (i : Face (Per n)) :
    R.ell (Lattice.gauge t U) i = G.adjoint (t i.1) (R.ell U i) := by
  unfold PathData.ell
  let F := (G.adjoint (t i.1)).toContinuousLinearMap
  have he j : R.ellTerms i j (Lattice.gauge t U) = F (R.ellTerms i j U) := by
    unfold PathData.ellTerms
    rw [Work.F05.slot_gauge, F.map_smul]
    rfl
  simp_rw [he]
  exact (F.map_tsum (h.sum i U)).symm

theorem series_gauge {F : ℕ → Atom G k} (hF : ∀ i, (F i).Invariant) (x : Site n) :
    GaugeInvariant (fun U : Config G n => PathData.atomSeries F p U x) := fun t V => tsum_congr fun i => by
  have he : GaugeInvariant (fun V : Config G n => (F i).unmasked V x) := by
    intro g U; unfold Atom.unmasked; simp only [Work.F05.slot_gauge]; exact hF i ..
  exact Push.Local.Kernel.mask_gauge p.threshold _ he t V

theorem spot_gauge (h : Weak R σ A Λ) (x : Site n) : GaugeInvariant (spot R c p β x) := by
  intro t U
  have h1 : ∀ j, R.baseTerm c p (Lattice.gauge t U) (x, j) = R.baseTerm c p U (x, j) := by
    intro j
    unfold PathData.baseTerm PathData.kept
    simp only [face_gauge, G.chord_conj, h.ell_gauge U t (x, j), G.norm_adjoint]
    congr
  have h2 := series_gauge (p := p) (fun i => (h.invariant i).1) x t U
  have h3 := series_gauge (p := p) (fun i => (h.invariant i).2.1) x t U
  have h4 := series_gauge (p := p) (fun i => (h.invariant i).2.2) x t U
  unfold spot
  simp only [h1]
  exact congrArg₂ (· + ·) (congrArg (fun z => β * (_ + z)) (congrArg₂ (· + ·) h3 h4)) h2

theorem piece_gauge (h : Weak R σ A Λ) (i : Signed × Site n) : GaugeInvariant (piece R c p β i) := by
  intro t U
  unfold piece
  rw [Work.F05.pull_gauge_zero, spot_gauge h]

theorem Weak.ell_meas (_ : Weak R σ A Λ) (x : Face (Per n)) : Measurable fun U : Config G n => R.ell U x := by
  unfold PathData.ell
  apply Measurable.tsum
  intro i
  refine Continuous.measurable ?_
  unfold PathData.ellTerms Slot.atSite expandAt; fun_prop

theorem spot_meas (h : Weak R σ A Λ) (x : Site n) : Measurable (spot R c p β x) := by
  have h1 : ∀ j, Measurable fun U : Config G n => R.baseTerm c p U (x, j) := by
    intro j
    have h3 : Continuous fun U : Config G n => G.chord (faceValue U (x, j)) := by unfold faceValue; fun_prop
    unfold PathData.baseTerm PathData.clipped
    refine Measurable.add (Measurable.ite (measurableSet_le h3.measurable measurable_const) ?_ ?_)
      (Measurable.ite (PathData.kept_closed c p.threshold x).measurableSet ?_ measurable_const)
    · exact ((h3.measurable.pow_const 2).const_mul c.direct).div_const 2
    · exact h3.measurable.const_mul _
    · exact ((h.ell_meas (x, j)).norm.pow_const 2).div_const 2
  have h2 : ∀ {k : ℕ} (F : ℕ → Atom G k), Measurable fun U : Config G n => PathData.atomSeries F p U x := fun F =>
    Measurable.tsum fun i => masked_measurable _ _ _ ((F i).unmasked_cont x).measurable
  unfold spot
  exact (((Finset.measurable_fun_sum _ fun j _ => h1 j).add ((h2 _).add (h2 _))).const_mul β).add (h2 _)

theorem piece_meas (h : Weak R σ A Λ) (i : Signed × Site n) : Measurable (piece R c p β i) :=
  ((spot_meas h i.2).comp (continuous_pull i.1 0).measurable).const_mul _

/-! ### Locality -/

/-- The sites within the distance `r`. -/
def ball (x : Site n) (r : ℕ) : Support n := Finset.univ.filter fun z => separation x z ≤ r

theorem mem_ball {x z : Site n} {r : ℕ} : z ∈ ball x r ↔ separation x z ≤ r := by simp [ball]

theorem visits_sep (x : Site n) (w : Walk) : ∀ y ∈ visits x w, separation x y ≤ w.length := by
  induction w generalizing x with
  | nil => intro y hy; simp only [visits, List.mem_singleton] at hy; subst hy; simp
  | cons d w ih =>
    intro y hy
    rcases List.mem_cons.1 hy with rfl | h1
    · simp
    · have h2 := ih (x + d.vec) y h1
      have h3 := Push.Uniform.letter_step x d
      have h4 := separation_triangle x (x + d.vec) y
      rw [List.length_cons]; omega

theorem visits_wrap (b : Site n) (x : Cover) (w : Walk) : ∀ y ∈ visits x w, wrap n y + b ∈ visits (wrap n x + b) w := by
  induction w generalizing x with
  | nil => intro y hy; simp only [visits, List.mem_singleton] at hy ⊢; rw [hy]
  | cons d w ih =>
    intro y hy
    rcases List.mem_cons.1 hy with rfl | h1
    · exact List.mem_cons_self
    · have h2 := ih (x + d.vec) y h1
      rw [map_add, wrap_vec, show wrap n x + d.vec + b = wrap n x + b + d.vec by abel] at h2
      exact List.mem_cons_of_mem _ h2

theorem stop_mem {T : Type*} [AddCommGroup T] [One T] (x : Four T) (w : Walk) : stop x w ∈ visits x w := by
  induction w generalizing x with
  | nil => simp [stop, visits]
  | cons d w ih => exact List.mem_cons_of_mem _ (ih _)

/-- The sites that a slot at `x` reads. -/
theorem slot_ball (a : Slot) (x : Site n) {y : Cover} (hy : y ∈ a.stencil) : separation x (wrap n y + x) ≤ a.length := by
  unfold Slot.stencil at hy
  rcases Finset.mem_union.1 hy with h | h
  · have h1 := visits_sep _ _ _ (visits_wrap x 0 a.walk y (List.mem_toFinset.1 h))
    rw [map_zero, zero_add] at h1
    unfold Slot.length; omega
  · have h1 := visits_sep _ _ _ (visits_wrap x a.offset _ y (List.mem_toFinset.1 h))
    have h2 := visits_sep _ _ _ (visits_wrap x 0 a.walk _ (stop_mem 0 a.walk))
    rw [map_zero, zero_add] at h2
    have h3 := separation_triangle x (wrap n a.offset + x) (wrap n y + x)
    have h4 : (square a.plaq.val.1 a.plaq.val.2).length = 4 := rfl
    unfold Slot.length
    change separation x (wrap n a.offset + x) ≤ _ at h2
    omega

theorem slot_local (a : Slot) (x : Site n) {r : ℕ} (h : a.length ≤ r) :
    LocalOn (ball x r : Set (Site n)) fun U : Config G n => a.atSite U x := by
  intro U V hUV
  refine LocalOn.expandAt (a.stencil : Set Cover) (a.eval (G := G)) a.covered x U V (agrees_mono hUV ?_)
  rintro _ ⟨y, hy, rfl⟩
  exact mem_ball.2 ((slot_ball a x hy).trans h)

theorem touched_sep {q : Face (Per n)} {y : Site n} (h : y ∈ touched q) : separation q.1 y ≤ 4 :=
  visits_sep _ _ _ (List.mem_toFinset.1 h)

theorem inspected_ball {P : Support n} {x : Site n} {r : ℕ} (h : P ⊆ ball x r) : inspected P ⊆ ball x (r + 8) := by
  intro y hy
  unfold inspected at hy
  rcases Finset.mem_union.1 hy with h1 | h1
  · have := mem_ball.1 (h h1); exact mem_ball.2 (by omega)
  · obtain ⟨q, -, h2⟩ := Finset.mem_biUnion.1 h1
    split_ifs at h2 with h3
    · simp at h2
    · obtain ⟨z, hz, hz'⟩ := Finset.not_disjoint_iff.1 h3
      have a1 := mem_ball.1 (h hz)
      have a2 := touched_sep hz'
      have a3 := touched_sep h2
      have a4 := separation_triangle x z y
      have a5 := separation_triangle z q.1 y
      rw [separation_comm z q.1] at a5
      exact mem_ball.2 (by omega)

theorem leg_le (a : Atom G k) (i : Fin k) : (a.leg i).length ≤ a.length :=
  Finset.single_le_sum (f := fun i => (a.leg i).length) (fun _ _ => Nat.zero_le _) (Finset.mem_univ i)

theorem footprint_ball (a : Atom G k) (x : Site n) {r : ℕ} (h : a.length ≤ r) : a.footprint x ⊆ ball x r := by
  intro y hy
  obtain ⟨z, hz, rfl⟩ := Finset.mem_image.1 hy
  apply mem_ball.2
  rcases Finset.mem_insert.1 hz with rfl | h1
  · rw [map_zero, zero_add, separation_self]; exact Nat.zero_le _
  · obtain ⟨i, -, h2⟩ := Finset.mem_biUnion.1 h1
    exact ((slot_ball _ x h2).trans (leg_le a i)).trans h

theorem healthy_congr {t : ℝ} {P : Support n} {U V : Config G n} (h : Agrees (inspected P : Set (Site n)) U V) :
    Healthy t P U ↔ Healthy t P V := by
  unfold Healthy
  rw [Finset.disjoint_iff_inter_eq_empty, Finset.disjoint_iff_inter_eq_empty, flags_agree t U V P h]

theorem ball_mono (x : Site n) {r r' : ℕ} (h : r ≤ r') : ball x r ⊆ ball x r' := fun _ hy => mem_ball.2 ((mem_ball.1 hy).trans h)

theorem placed_local (a : Atom G k) (x : Site n) {r : ℕ} (h : a.length ≤ r) :
    LocalOn (ball x (r + 8) : Set (Site n)) fun U : Config G n => a.placed p U x := by
  intro U V hUV
  have h1 : a.unmasked U x = a.unmasked V x := by
    unfold Atom.unmasked
    congr 1
    funext i
    exact slot_local (a.leg i) x ((leg_le a i).trans h) U V (agrees_mono hUV (by exact_mod_cast ball_mono x (Nat.le_add_right r 8)))
  have h2 : Healthy p.threshold (a.footprint x) U ↔ Healthy p.threshold (a.footprint x) V :=
    healthy_congr (agrees_mono hUV (by exact_mod_cast inspected_ball (footprint_ball a x h)))
  show a.placed p U x = a.placed p V x
  unfold Atom.placed
  by_cases hh : Healthy p.threshold (a.footprint x) U
  · rw [masked_eq _ _ _ _ hh, masked_eq _ _ _ _ (h2.1 hh)]; exact h1
  · rw [masked_ne _ _ _ _ hh, masked_ne _ _ _ _ fun h3 => hh (h2.2 h3)]

theorem series_local (F : ℕ → Atom G k) (x : Site n) (r : ℕ) :
    LocalOn (ball x (r + 8) : Set (Site n)) fun U : Config G n => PathData.atomSeries (fun i => cutAtom r (F i)) p U x := by
  intro U V hUV
  refine tsum_congr fun i => ?_
  by_cases h : (F i).length ≤ r
  · exact placed_local (cutAtom r (F i)) x h U V hUV
  · rw [cutAtom_placed _ h, cutAtom_placed _ h]

theorem face_local (q : Face (Per n)) : LocalOn (ball q.1 4 : Set (Site n)) fun U : Config G n => faceValue U q := by
  intro U V hUV
  refine travel_local _ _ U V (agrees_mono hUV fun y hy => ?_)
  exact mem_ball.2 (visits_sep _ _ y hy)

theorem kept_local (x : Site n) {r : ℕ} (hr : 2 ≤ p.threshold * Real.exp (r / c.relaxation)) {U V : Config G n}
    (hUV : Agrees (ball x (r + 8) : Set (Site n)) U V) (h : PathData.kept c p.threshold x U) : PathData.kept c p.threshold x V := by
  intro q
  by_cases hq : separation x q.1 ≤ r
  · have h1 : faceValue U q = faceValue V q := face_local q U V (agrees_mono hUV fun y hy => mem_ball.2 (by
      have a1 := mem_ball.1 hy
      have a2 := separation_triangle x q.1 y
      omega))
    rw [← h1]; exact h q
  · refine (G.chord_le_two _).trans (hr.trans ?_)
    have h2 : (r:ℝ) ≤ separation x q.1 := by exact_mod_cast (not_le.1 hq).le
    have h3 := c.radius_pos
    have h4 := p.threshold_pos
    gcongr

theorem spot_local (R : PathData G) (x : Site n) {r : ℕ} (hr : 2 ≤ p.threshold * Real.exp (r / c.relaxation)) :
    LocalOn (ball x (r + 8) : Set (Site n)) (spot (cut r R) c p β x) := by
  intro U V hUV
  have hVU : Agrees (ball x (r + 8) : Set (Site n)) V U := fun e a b => (hUV e a b).symm
  have h1 : ∀ j, (cut r R).baseTerm c p U (x, j) = (cut r R).baseTerm c p V (x, j) := by
    intro j
    have e1 : faceValue U (x, j) = faceValue V (x, j) :=
      face_local (x, j) U V (agrees_mono hUV (by exact_mod_cast ball_mono x (by omega : 4 ≤ r + 8)))
    have e2 : (cut r R).ell U (x, j) = (cut r R).ell V (x, j) := by
      unfold PathData.ell
      refine tsum_congr fun i => ?_
      by_cases hl : (R.row j i).2.length ≤ r
      · unfold PathData.ellTerms
        congr 1
        exact slot_local (R.row j i).2 x hl U V (agrees_mono hUV (by exact_mod_cast ball_mono x (Nat.le_add_right r 8)))
      · unfold PathData.ellTerms cut; simp only [if_neg hl, zero_smul]
    have e3 : PathData.kept c p.threshold x U ↔ PathData.kept c p.threshold x V := ⟨kept_local x hr hUV, kept_local x hr hVU⟩
    unfold PathData.baseTerm
    rw [e1, e2]
    simp only [e3]
  have h2 := series_local (p := p) R.cubic x r U V hUV
  have h3 := series_local (p := p) R.quartic x r U V hUV
  have h4 := series_local (p := p) R.loop x r U V hUV
  unfold spot
  simp only [h1]
  exact congrArg₂ (· + ·) (congrArg (fun z => β * (_ + z)) (congrArg₂ (· + ·) h2 h3)) h4

theorem ball_image (s : Signed) (x : Site n) (r : ℕ) : (ball x r).image (affine s 0) = ball (s.act x) r := by
  ext y
  rw [Finset.mem_image, mem_ball]
  constructor
  · rintro ⟨z, hz, rfl⟩
    rw [affine, add_zero, separation_signed]; exact mem_ball.1 hz
  · intro hy
    refine ⟨s⁻¹.act y, mem_ball.2 ?_, by rw [affine, add_zero, Signed.act_inv]⟩
    rw [← separation_signed _ _ s, Signed.act_inv]; exact hy

/-- **A piece of the short action is local.** -/
theorem piece_local (R : PathData G) (i : Signed × Site n) {r : ℕ} (hr : 2 ≤ p.threshold * Real.exp (r / c.relaxation)) :
    LocalOn (ball (i.1.act i.2) (r + 8) : Set (Site n)) (piece (cut r R) c p β i) := by
  have h1 := WardBin.Wheels.trans_local i.1 (0 : Site n) (spot_local (β := β) (p := p) (c := c) R i.2 hr)
  rw [ball_image] at h1
  intro U V hUV
  unfold piece
  exact congrArg (fun z => (Fintype.card Signed : ℝ)⁻¹ * z) (h1 U V hUV)

/-- **The short action is the sum of its pieces.** -/
theorem cut_sum (R : PathData G) (r : ℕ) (U : Config G n) :
    (cut r R).inChannels c p β U = ∑ i, piece (cut r R) c p β i U := channels_eq U

end YMR110sd
#print axioms YMR110sd.cut_bound
#print axioms YMR110sd.piece_gauge
#print axioms YMR110sd.piece_local
#print axioms YMR110sd.piece_meas
