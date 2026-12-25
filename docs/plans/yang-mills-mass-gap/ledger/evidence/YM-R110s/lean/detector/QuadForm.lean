import SlowField
import YM.Vac.Caps
/-!
# YM-R110sd, Lemma 2, second part: the action of a field whose curvature changes slowly

The normalization `metric_zero` of the source says: for a constant curvature `M` the quadratic part of the action is `‖M‖²/2`, with the
constant 1, for every gauge group.  So a field whose curvature is slowly changing has an action density of the order of `‖M‖²`, with a
constant that does not depend on the group.

* `flat_norm`: the sum of the squares of the currents of a constant field is at most `Σ ‖M‖²`;
* `ell_near`: the current of a slowly changing field;  `base_upper`: the quadratic terms at a site;
* **`piece_upper`, `piece_lower`**: bounds of one piece of the short action by data on a set `D` that contains the ball of the piece.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson MeasureTheory Set
open scoped BigOperators Classical

variable {G : Gauge} {n : Side} {R : PathData G} {cl : Clip} {p : BudgetPoint} {σ A Λ β : ℝ} {r : ℕ}

/-! ### Constant fields -/

/-- The current of a constant field. -/
def flatEll (R : PathData G) (M : PlaqAxes → G.Color) (i : PlaqAxes) : G.Color := ∑ j, R.symbol0 i j • M j

theorem row_abs (h : Weak R σ A Λ) (i : PlaqAxes) (k : ℕ) : |(R.row i k).1| ≤ |(R.row i k).1| * Real.exp (σ * (R.row i k).2.length) :=
  le_mul_of_one_le_right (abs_nonneg _) (Real.one_le_exp (mul_nonneg h.width.le (by positivity)))

theorem flat_sum (h : Weak R σ A Λ) (M : PlaqAxes → G.Color) (i : PlaqAxes) :
    HasSum (fun k => (R.row i k).1 • M (R.row i k).2.plaq) (flatEll R M i) := by
  have h1 : ∀ j ∈ (Finset.univ : Finset PlaqAxes), HasSum (fun k => (if (R.row i k).2.plaq = j then (R.row i k).1 else 0) • M j) (R.symbol0 i j • M j) := by
    intro j _
    refine HasSum.smul_const (Summable.hasSum ?_) (M j)
    refine Summable.of_norm_bounded (h.rows i).2.1 fun k => ?_
    split_ifs
    · rw [Real.norm_eq_abs]; exact row_abs h i k
    · rw [norm_zero]; positivity
  have h2 := hasSum_sum h1
  have e : (fun k => ∑ j : PlaqAxes, (if (R.row i k).2.plaq = j then (R.row i k).1 else 0) • M j) = fun k => (R.row i k).1 • M (R.row i k).2.plaq := by
    funext k
    rw [Finset.sum_eq_single (R.row i k).2.plaq]
    · rw [if_pos rfl]
    · intro j _ hj; rw [if_neg (Ne.symm hj), zero_smul]
    · intro hj; exact absurd (Finset.mem_univ _) hj
  rw [e] at h2
  exact h2

/-- **The normalization of the source: the constant field costs `‖M‖²`, without a constant that depends on the group.** -/
theorem flat_norm (hm : R.metric_zero cl) (M : PlaqAxes → G.Color) : ∑ i, ‖flatEll R M i‖ ^ 2 ≤ ∑ j, ‖M j‖ ^ 2 := by
  have h1 : ∀ i, ‖flatEll R M i‖ ^ 2 = ∑ a, ∑ b, R.symbol0 i a * R.symbol0 i b * inner ℝ (M a) (M b) := by
    intro i
    unfold flatEll
    rw [← real_inner_self_eq_norm_sq, sum_inner]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [inner_sum]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [real_inner_smul_left, real_inner_smul_right]; ring
  have h2 : ∀ a b, ∑ i, R.symbol0 i a * R.symbol0 i b = if a = b then 1 - cl.direct else 0 := by
    intro a b
    have := hm a b
    split_ifs at this ⊢ <;> linarith
  calc ∑ i, ‖flatEll R M i‖ ^ 2 = ∑ a, ∑ b, (∑ i, R.symbol0 i a * R.symbol0 i b) * inner ℝ (M a) (M b) := by
        rw [Finset.sum_congr rfl fun i _ => h1 i, Finset.sum_comm]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun b _ => (Finset.sum_mul _ _ _).symm
    _ = ∑ a, (1 - cl.direct) * ‖M a‖ ^ 2 := by
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.sum_eq_single a]
        · rw [h2, if_pos rfl, real_inner_self_eq_norm_sq]
        · intro b _ hb; rw [h2, if_neg (Ne.symm hb), zero_mul]
        · intro ha; exact absurd (Finset.mem_univ _) ha
    _ ≤ ∑ j, ‖M j‖ ^ 2 := by
        refine Finset.sum_le_sum fun a _ => ?_
        have := cl.quadratic_pos
        nlinarith [sq_nonneg ‖M a‖]

theorem direct_le (hm : R.metric_zero cl) : cl.direct ≤ 1 := by
  have h1 := hm ⟨(0, 1), by decide⟩ ⟨(0, 1), by decide⟩
  rw [if_pos rfl, if_pos rfl] at h1
  have h2 : 0 ≤ ∑ k, R.symbol0 k ⟨(0, 1), by decide⟩ * R.symbol0 k ⟨(0, 1), by decide⟩ := Finset.sum_nonneg fun k _ => mul_self_nonneg _
  linarith

/-! ### The current of a slowly changing field -/

variable {D : Set (Site n)} {U : Config G n} {M : Site n → Axis → Axis → G.Color} {m δ t : ℝ}

/-- The error of the current. -/
def ellErr (σ A : ℝ) (r : ℕ) (m δ : ℝ) : ℝ := A * (δ / σ + Real.exp (-(σ * r)) * m)

theorem ell_near (h : Weak R σ A Λ) (hS : Slow D U M m δ) (m0 : 0 ≤ m) (s : Signed) (x : Site n) (hx : (ball (s.act x) (r + 8) : Set (Site n)) ⊆ D)
    (i : PlaqAxes) : ‖(cut r R).ell (Lattice.pull s 0 U) (x, i) - flatEll R (turnM M s (s.act x)) i‖ ≤ ellErr σ A r m δ := by
  have d0 := hS.d0
  have hσ := h.width
  have K0 : 0 ≤ δ / σ + Real.exp (-(σ * r)) * m := by positivity
  have h1 := ((h.cut r).sum (x, i) (Lattice.pull s 0 U)).hasSum.sub (flat_sum h (turnM M s (s.act x)) i)
  change HasSum _ ((cut r R).ell (Lattice.pull s 0 U) (x, i) - flatEll R (turnM M s (s.act x)) i) at h1
  rw [← h1.tsum_eq]
  refine (tsum_of_norm_bounded ((h.rows i).2.1.mul_right (δ / σ + Real.exp (-(σ * r)) * m)).hasSum fun k => ?_).trans ?_
  · obtain ⟨a, ha⟩ : ∃ a : ℝ × Slot, a = R.row i k := ⟨_, rfl⟩
    have e1 : (cut r R).ellTerms (x, i) k (Lattice.pull s 0 U) = (if a.2.length ≤ r then a.1 else 0) • a.2.atSite (Lattice.pull s 0 U) x := by
      rw [ha]; rfl
    rw [e1, ← ha]
    have b0 : 0 ≤ |a.1| * Real.exp (σ * a.2.length) := by positivity
    by_cases hl : a.2.length ≤ r
    · rw [if_pos hl, ← smul_sub, norm_smul, Real.norm_eq_abs]
      have h2 := slot_near hS a.2 s x (ball_sub (by unfold Slot.length at hl; omega) hx)
      have h3 : (a.2.length : ℝ) ≤ Real.exp (σ * a.2.length) / σ := by
        rw [le_div_iff₀ hσ]
        have := Real.add_one_le_exp (σ * a.2.length)
        linarith
      calc |a.1| * ‖a.2.atSite (Lattice.pull s 0 U) x - turnM M s (s.act x) a.2.plaq‖ ≤ |a.1| * (Real.exp (σ * a.2.length) / σ * δ) :=
            mul_le_mul_of_nonneg_left (h2.trans (mul_le_mul_of_nonneg_right h3 d0)) (abs_nonneg _)
        _ = |a.1| * Real.exp (σ * a.2.length) * (δ / σ) := by ring
        _ ≤ _ := mul_le_mul_of_nonneg_left (le_add_of_nonneg_right (by positivity)) b0
    · rw [if_neg hl, zero_smul, zero_sub, norm_neg, norm_smul, Real.norm_eq_abs]
      have h2 := turnM_norm hS (self_mem hx) s a.2.plaq
      have h3 := exp_gain (r := r) hσ hl
      calc |a.1| * ‖turnM M s (s.act x) a.2.plaq‖ ≤ |a.1| * (1 * m) := by rw [one_mul]; exact mul_le_mul_of_nonneg_left h2 (abs_nonneg _)
        _ ≤ |a.1| * (Real.exp (-(σ * r)) * Real.exp (σ * a.2.length) * m) := by gcongr
        _ = |a.1| * Real.exp (σ * a.2.length) * (Real.exp (-(σ * r)) * m) := by ring
        _ ≤ _ := mul_le_mul_of_nonneg_left (le_add_of_nonneg_left (by positivity)) b0
  · rw [tsum_mul_right]
    exact mul_le_mul_of_nonneg_right (h.rows i).2.2 K0

/-! ### Small plaquettes near a site -/

/-- All plaquettes with corners in `D` are small. -/
def SmallOn (D : Set (Site n)) (U : Config G n) (t : ℝ) : Prop := ∀ f : Face (Per n), (touched f : Set (Site n)) ⊆ D → G.chord (faceValue U f) ≤ t

theorem face_small (hU : SmallOn D U t) (s : Signed) {x : Site n} (hx : (ball (s.act x) (r + 8) : Set (Site n)) ⊆ D) {z : Site n}
    (hz : separation x z ≤ r + 4) (q : PlaqAxes) : G.chord (faceValue (Lattice.pull s 0 U) (z, q)) ≤ t := by
  rw [Face.send_price U (z, q) s 0 G.chord G.chord_inv fun k g => G.chord_conj g k]
  refine hU _ fun y hy => hx (mem_ball.2 ?_)
  have hy' : y ∈ touched (Face.send s 0 ((z, q) : Face (Per n))) := hy
  rw [YM.Work.H03.touched_send] at hy'
  obtain ⟨y', h1, rfl⟩ := Finset.mem_image.1 hy'
  rw [affine_zero, separation_signed]
  have h2 := touched_sep h1
  have h3 := separation_triangle x z y'
  exact h3.trans (by change separation z y' ≤ 4 at h2; omega)

theorem slot_small (hU : SmallOn D U t) (s : Signed) {x : Site n} (hx : (ball (s.act x) (r + 8) : Set (Site n)) ⊆ D) {a : Slot} (ha : a.length ≤ r) :
    ‖a.atSite (Lattice.pull s 0 U) x‖ ≤ t := by
  unfold Slot.atSite Slot.eval
  rw [G.norm_adjoint]
  refine (G.curvature_norm _).trans ?_
  have e : faceValue (expandAt x (Lattice.pull s 0 U)) (a.offset, a.plaq) = faceValue (Lattice.pull s 0 U) (stop x a.walk, a.plaq) := by
    change travel (expandAt x (Lattice.pull s 0 U)) (stop 0 a.walk) (square _ _) = travel _ (stop x a.walk) (square _ _)
    rw [travel_at, wrap_stop, map_zero, zero_add]
  rw [e]
  refine face_small hU s hx ?_ a.plaq
  have h1 : ∀ (w : Walk) (y : Site n), separation y (stop y w) ≤ w.length := by
    intro w
    induction w with
    | nil => intro y; exact (separation_self y).le
    | cons d w ih =>
      intro y
      have h1 := ih (y + d.vec)
      have h2 := step_sep y d
      have h3 := separation_triangle y (y + d.vec) (stop (y + d.vec) w)
      show separation y (stop (y + d.vec) w) ≤ w.length + 1
      omega
  have h2 := h1 a.walk x
  unfold Slot.length at ha
  omega

theorem atom_small {k : ℕ} (hU : SmallOn D U t) (t0 : 0 ≤ t) (s : Signed) {x : Site n} (hx : (ball (s.act x) (r + 8) : Set (Site n)) ⊆ D) (a : Atom G k) :
    |(cutAtom r a).placed p (Lattice.pull s 0 U) x| ≤ a.magnitude * t ^ k := by
  have m0 : 0 ≤ a.magnitude := by unfold Atom.magnitude; positivity
  by_cases hl : a.length ≤ r
  · rw [cutAtom_le a hl]
    unfold Atom.placed
    by_cases h : Healthy p.threshold (a.footprint x) (Lattice.pull s 0 U)
    · rw [masked_eq _ _ _ _ h]
      have hh : ∀ (i : Fin k) (j : G.ColorIndex), |(a.leg i).atSite (Lattice.pull s 0 U) x j| ≤ t := fun i j => by
        have h1 : (a.leg i).length ≤ r := (Finset.single_le_sum (f := fun i => (a.leg i).length) (fun _ _ => Nat.zero_le _) (Finset.mem_univ i)).trans hl
        refine le_trans ?_ (slot_small hU s hx h1)
        rw [← Real.norm_eq_abs]
        exact PiLp.norm_apply_le _ j
      unfold Atom.unmasked Atom.poly Atom.magnitude
      rw [Finset.sum_mul]
      refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun b _ => ?_)
      rw [abs_mul, Finset.abs_prod]
      refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
      refine (Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun i _ => hh i (b i)).trans_eq ?_
      rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin]
    · rw [masked_ne _ _ _ _ h, abs_zero]; positivity
  · rw [cutAtom_placed a hl, abs_zero]; positivity

theorem series_small {k : ℕ} {F : ℕ → Atom G k} {K : ℝ} (hσ : 0 < σ) (hb : SumBudget (fun i => (F i).budget σ) K) (hU : SmallOn D U t) (t0 : 0 ≤ t)
    (s : Signed) {x : Site n} (hx : (ball (s.act x) (r + 8) : Set (Site n)) ⊆ D) :
    |PathData.atomSeries (fun i => cutAtom r (F i)) p (Lattice.pull s 0 U) x| ≤ K * t ^ k := by
  unfold PathData.atomSeries
  rw [← Real.norm_eq_abs]
  refine (tsum_of_norm_bounded (hb.2.1.mul_right (t ^ k)).hasSum fun i => ?_).trans ?_
  · rw [Real.norm_eq_abs]
    exact (atom_small hU t0 s hx (F i)).trans (mul_le_mul_of_nonneg_right ((F i).lower_budget σ hσ) (by positivity))
  · rw [tsum_mul_right]
    exact mul_le_mul_of_nonneg_right hb.2.2 (by positivity)

/-! ### Bounds of one piece -/

/-- The terms of higher order and the loops. -/
def restCost (A Λ β t : ℝ) : ℝ := β * (A * t ^ 3 + A * t ^ 4) + Λ * t ^ 2

/-- The cost per site. -/
def siteCost (σ A Λ β : ℝ) (r : ℕ) (m δ t : ℝ) : ℝ := β * (3 * t ^ 2 + 6 * m ^ 2 + 6 * ellErr σ A r m δ ^ 2) + restCost A Λ β t

theorem base_upper (h : Weak R σ A Λ) (hm : R.metric_zero cl) (hS : Slow D U M m δ) (m0 : 0 ≤ m) (hU : SmallOn D U t)
    (ht : t ≤ p.threshold) (s : Signed) {x : Site n} (hx : (ball (s.act x) (r + 8) : Set (Site n)) ⊆ D) :
    ∑ i, (cut r R).baseTerm cl p (Lattice.pull s 0 U) (x, i) ≤ 3 * t ^ 2 + 6 * m ^ 2 + 6 * ellErr σ A r m δ ^ 2 := by
  have h1 : ∀ i, (cut r R).baseTerm cl p (Lattice.pull s 0 U) (x, i) ≤
      t ^ 2 / 2 + ‖flatEll R (turnM M s (s.act x)) i‖ ^ 2 + ellErr σ A r m δ ^ 2 := by
    intro i
    have a1 : G.chord (faceValue (Lattice.pull s 0 U) (x, i)) ≤ t := face_small hU s hx (by rw [separation_self]; exact Nat.zero_le _) i
    have a2 := ell_near h hS m0 s x hx i
    have a3 : ‖(cut r R).ell (Lattice.pull s 0 U) (x, i)‖ ≤ ‖flatEll R (turnM M s (s.act x)) i‖ + ellErr σ A r m δ := by
      have := norm_add_le (flatEll R (turnM M s (s.act x)) i) ((cut r R).ell (Lattice.pull s 0 U) (x, i) - flatEll R (turnM M s (s.act x)) i)
      rw [add_sub_cancel] at this
      linarith
    have a4 : ‖(cut r R).ell (Lattice.pull s 0 U) (x, i)‖ ^ 2 / 2 ≤ ‖flatEll R (turnM M s (s.act x)) i‖ ^ 2 + ellErr σ A r m δ ^ 2 := by
      have := pow_le_pow_left₀ (norm_nonneg _) a3 2
      nlinarith [sq_nonneg (‖flatEll R (turnM M s (s.act x)) i‖ - ellErr σ A r m δ)]
    have a5 := pow_le_pow_left₀ (G.chord_nonneg _) a1 2
    unfold PathData.baseTerm PathData.clipped
    rw [if_pos (a1.trans ht), add_assoc]
    refine add_le_add ?_ ?_
    · have b1 := direct_le hm
      have b2 := cl.quadratic_pos
      nlinarith [sq_nonneg (G.chord (faceValue (Lattice.pull s 0 U) (x, i)))]
    · split_ifs
      · exact a4
      · positivity
  refine (Finset.sum_le_sum fun i _ => h1 i).trans ?_
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, Finset.sum_const, Finset.sum_const, Finset.card_univ, plaqAxes_card]
  have h2 := flat_norm hm (turnM M s (s.act x))
  have h3 : ∑ j, ‖turnM M s (s.act x) j‖ ^ 2 ≤ 6 * m ^ 2 := by
    refine (Finset.sum_le_sum fun j _ => pow_le_pow_left₀ (norm_nonneg _) (turnM_norm hS (self_mem hx) s j) 2).trans_eq ?_
    rw [Finset.sum_const, Finset.card_univ, plaqAxes_card, nsmul_eq_mul]; norm_num
  simp only [nsmul_eq_mul]
  push_cast
  linarith

theorem rest_small (h : Weak R σ A Λ) (hβ : 0 ≤ β) (hU : SmallOn D U t) (t0 : 0 ≤ t) (s : Signed) {x : Site n}
    (hx : (ball (s.act x) (r + 8) : Set (Site n)) ⊆ D) :
    |β * (PathData.atomSeries (cut r R).cubic p (Lattice.pull s 0 U) x + PathData.atomSeries (cut r R).quartic p (Lattice.pull s 0 U) x) +
      PathData.atomSeries (cut r R).loop p (Lattice.pull s 0 U) x| ≤ restCost A Λ β t := by
  have h1 := series_small (p := p) h.width h.three hU t0 s hx
  have h2 := series_small (p := p) h.width h.four hU t0 s hx
  have h3 := series_small (p := p) h.width h.two hU t0 s hx
  unfold restCost
  refine (abs_add_le _ _).trans (add_le_add ?_ h3)
  rw [abs_mul, abs_of_nonneg hβ]
  exact mul_le_mul_of_nonneg_left ((abs_add_le _ _).trans (add_le_add h1 h2)) hβ

theorem spot_split (x : Site n) (V : Config G n) : spot (cut r R) cl p β x V = β * (∑ j, (cut r R).baseTerm cl p V (x, j)) +
    (β * (PathData.atomSeries (cut r R).cubic p V x + PathData.atomSeries (cut r R).quartic p V x) + PathData.atomSeries (cut r R).loop p V x) := by
  unfold spot; ring

/-- **A piece of the action of a slowly changing field.** -/
theorem piece_upper (h : Weak R σ A Λ) (hm : R.metric_zero cl) (hβ : 0 ≤ β) (hS : Slow D U M m δ) (m0 : 0 ≤ m) (hU : SmallOn D U t) (t0 : 0 ≤ t)
    (ht : t ≤ p.threshold) (i : Signed × Site n) (hx : (ball (i.1.act i.2) (r + 8) : Set (Site n)) ⊆ D) :
    piece (cut r R) cl p β i U ≤ (Fintype.card Signed : ℝ)⁻¹ * siteCost σ A Λ β r m δ t := by
  unfold piece siteCost
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  rw [spot_split]
  exact add_le_add (mul_le_mul_of_nonneg_left (base_upper h hm hS m0 hU ht i.1 hx) hβ)
    ((le_abs_self _).trans (rest_small h hβ hU t0 i.1 hx))

/-- **A piece of the action of a field without large plaquettes near it.** -/
theorem piece_lower (h : Weak R σ A Λ) (hβ : 0 ≤ β) (hU : SmallOn D U t) (t0 : 0 ≤ t) (i : Signed × Site n)
    (hx : (ball (i.1.act i.2) (r + 8) : Set (Site n)) ⊆ D) : -((Fintype.card Signed : ℝ)⁻¹ * restCost A Λ β t) ≤ piece (cut r R) cl p β i U := by
  unfold piece
  rw [← mul_neg]
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  rw [spot_split]
  have h1 : 0 ≤ ∑ j, (cut r R).baseTerm cl p (Lattice.pull i.1 0 U) (i.2, j) := Finset.sum_nonneg fun j _ => (cut r R).base_nonneg cl p _ _
  have h2 := neg_abs_le (β * (PathData.atomSeries (cut r R).cubic p (Lattice.pull i.1 0 U) i.2 +
    PathData.atomSeries (cut r R).quartic p (Lattice.pull i.1 0 U) i.2) + PathData.atomSeries (cut r R).loop p (Lattice.pull i.1 0 U) i.2)
  have h3 := rest_small (R := R) (p := p) h hβ hU t0 i.1 hx
  have h4 := mul_nonneg hβ h1
  linarith
end YMR110sd
#print axioms YMR110sd.piece_upper
#print axioms YMR110sd.piece_lower
