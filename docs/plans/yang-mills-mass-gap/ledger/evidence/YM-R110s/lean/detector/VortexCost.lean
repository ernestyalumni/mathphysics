import VortexConf
import Windows
import YM.Next.RANK.Haar
/-!
# YM-R110sd, Lemma 2: the cost of a vortex

`X = quad n w` is the window, `Y = quad n (w+q)` its inner part.  Suppose that the marked field can be moved in `Y` to a field with small
plaquettes.  The vortex lemma turns this field into one without the mark: outside `Y` it is the given field.  Its action is at most the number
of sites times `siteCost`, and the same holds in a small ball of moves.  So the mean over the moves of the weight without the mark is at least
`c` times the mean of the weight with the mark.

* `quad_corner`, `quad_thick`, `quad_edge`: the window satisfies the conditions of the vortex lemma;
* `copies_small`: a field of the group with small plaquettes has small plaquettes in every copy;
* `ball_nus`: the measure of a small ball of moves;
* `Ein_upper`, `Ein_lower`: the action of the window;
* **`below_of`**: `Below`, if one inequality between numbers holds.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs MeasureTheory Set Function
open YM.Sheets (Q cen cen_zero cen_add cen_comm cen_sq cen_inv a0_cen two_cases)
open YM.Flats (std)
open YMR110x (a0 im sq2 Ad qt plaq norm_qt qt_mul qt_one dq one_sub_a0 haar)
open scoped BigOperators Classical Quaternion

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side}

/-! ### The window -/

theorem quad_congr {w : ℕ} {x y : Site n} (h0 : x 0 = y 0) (h1 : x 1 = y 1) : x ∈ quad n w ↔ y ∈ quad n w := by
  unfold quad; simp only [mem_setOf_eq, h0, h1]

theorem quad_corner {w : ℕ} (x : Site n) (i j : Axis) (hij : i ≠ j) (_ : x ∈ quad n w) (hi : x + step i ∈ quad n w) (hj : x + step j ∈ quad n w) :
    x + step i + step j ∈ quad n w := by
  have key : ∀ l : Axis, (x + step i + step j : Site n) l = (x + step i : Site n) l ∨ (x + step i + step j : Site n) l = (x + step j : Site n) l := by
    intro l
    by_cases h : l = j
    · right
      have hl : l ≠ i := fun h' => hij (h'.symm.trans h)
      rw [add_right_comm, step_other _ hl]
    · left; rw [step_other _ h]
  obtain ⟨a0', a1⟩ := hi
  obtain ⟨b0, b1⟩ := hj
  constructor
  · rcases key 0 with h | h <;> rw [h]
    · exact a0'
    · exact b0
  · rcases key 1 with h | h <;> rw [h]
    · exact a1
    · exact b1

theorem quad_thick (w : ℕ) : Thick (L := Lc n) (quad n w) := by
  intro x k hk m
  have h0 : (0 : Fin 4) ≠ k := by rcases hk with rfl | rfl <;> decide
  have h1 : (1 : Fin 4) ≠ k := by rcases hk with rfl | rfl <;> decide
  exact quad_congr (at_other x h0 m) (at_other x h1 m)

theorem quad_edge {w : ℕ} (hw : 1 ≤ w) {x : Site n} (hx : x ∈ quad n w) : x 0 ≠ -1 ∧ x 1 ≠ -1 := by
  have hn := n.pos
  obtain ⟨⟨_, a⟩, _, b⟩ := hx
  constructor <;> intro h <;> rw [last_iff] at h <;> omega

/-! ### Small plaquettes in the copies -/

variable {X : Set (Site n)} {u : Edge (Site n) → C → Q} {B : C → ZMod 2} {ts : ℝ}

theorem face_sub {w : ℕ} {x : Site n} {i j : Axis} (hij : i < j) (hx : x ∈ quad n w) (hi : x + step i ∈ quad n w) (hj : x + step j ∈ quad n w) :
    (touched ((x, ⟨(i, j), hij⟩) : Face (Per n)) : Set (Site n)) ⊆ quad n w := by
  intro y hy
  have hy' : y ∈ visits x (square i j) := List.mem_toFinset.1 hy
  have hc := quad_corner x i j (ne_of_lt hij) hx hi hj
  simp only [square, visits, Step.vec_pos, Step.vec_neg, List.mem_cons, List.not_mem_nil, or_false] at hy'
  rcases hy' with rfl | rfl | rfl | rfl | rfl
  · exact hx
  · exact hi
  · exact hc
  · rwa [show x + step i + step j + -step i = x + step j by abel]
  · rwa [show x + step i + step j + -step i + -step j = x by abel]

theorem copies_small {w : ℕ} (hw : 1 ≤ w) (h : small ts (quad n w) (Conf (std n (pat B)) u)) (t0 : 0 ≤ ts) (c : C) :
    Small (L := Lc n) (quad n w) (cp u c) (Real.sqrt (Fintype.card C) * ts) := by
  have hK : (0:ℝ) < Fintype.card C := by exact_mod_cast Fintype.card_pos
  have key : ∀ (x : Site n) (i j : Axis), i < j → x ∈ quad n w → x + step i ∈ quad n w → x + step j ∈ quad n w →
      ‖tw (L := Lc n) x i j • qt (plaq (cp u c) x i j) - 1‖ ≤ Real.sqrt (Fintype.card C) * ts := by
    intro x i j hij hx hi hj
    have h1 : (pairGroup C).chord (travel (Conf (std n (pat B)) u) x (square i j)) ≤ ts := h (x, ⟨(i, j), hij⟩) (face_sub hij hx hi hj)
    have h2 := pow_le_pow_left₀ ((pairGroup C).chord_nonneg _) h1 2
    rw [face_copies B u x (ne_of_lt hij) (quad_edge hw hx).1, chord_Phi] at h2
    refine le_of_sq_le_sq ?_ (by positivity)
    rw [mul_pow, Real.sq_sqrt hK.le]
    have h3 : 1 - a0 (cen (tt x i j) * plaq (cp u c) x i j) ≤ ∑ c, (1 - a0 (cen (tt x i j) * plaq (cp u c) x i j)) :=
      Finset.single_le_sum (f := fun c => 1 - a0 (cen (tt x i j) * plaq (cp u c) x i j))
        (fun c _ => by linarith [(abs_le.1 (YMR110x.abs_re_le (cen (tt x i j) * plaq (cp u c) x i j))).2]) (Finset.mem_univ c)
    have h4 : ‖tw (L := Lc n) x i j • qt (plaq (cp u c) x i j) - 1‖ ^ 2 = 2 * (1 - a0 (cen (tt x i j) * plaq (cp u c) x i j)) := by
      rw [one_sub_a0]; unfold dq; rw [qt_cen, qt_one]; ring
    rw [h4]
    calc 2 * (1 - a0 (cen (tt x i j) * plaq (cp u c) x i j)) ≤ 2 * ∑ c, (1 - a0 (cen (tt x i j) * plaq (cp u c) x i j)) := by linarith
      _ = Fintype.card C * (2 / Fintype.card C * ∑ c, (1 - a0 (cen (tt x i j) * plaq (cp u c) x i j))) := by field_simp
      _ ≤ Fintype.card C * ts ^ 2 := mul_le_mul_of_nonneg_left h2 hK.le
  intro x i j hij hx hi hj
  rcases lt_or_gt_of_ne hij with h1 | h1
  · exact key x i j h1 hx hi hj
  · have h2 := key x j i h1 hx hj hi
    have e : tw (L := Lc n) x i j • qt (plaq (cp u c) x i j) - 1 = star (tw (L := Lc n) x j i • qt (plaq (cp u c) x j i) - 1) := by
      rw [star_sub, star_one, ← qt_swap]
    rw [e, Quaternion.norm_star]; exact h2

/-! ### The measure of a ball of moves -/

/-- A small ball in the product of the copies. -/
def bal (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C] (s : ℝ) : Set (C → Q) := {v | (pairGroup C).chord (Phi v 1) ≤ s}

theorem bal_meas (s : ℝ) : MeasurableSet (bal C s) :=
  measurableSet_le ((show Continuous (pairGroup C).chord by fun_prop).comp (Phi_cont 1)).measurable measurable_const

theorem bal_lower (C : Type) [AddCommGroup C] [Fintype C] [DecidableEq C] :
    ∃ a₁ : ℝ, 0 < a₁ ∧ ∀ s : ℝ, 0 < s → s ≤ 1 → a₁ * s ^ (pairGroup C).lieDim ≤ (nu C).real (bal C s) := by
  obtain ⟨a₁, _, h0, _, h⟩ := YM.Next.Rank.shell_volume (pairGroup C)
  refine ⟨a₁, h0, fun s hs h1 => ((h s hs).1 h1).trans ?_⟩
  have hsh : MeasurableSet ((pairGroup C).shell s) := (pairGroup C).shell_meas s
  have hsub : (pairGroup C).shell s ⊆ fib (1 : Lab C) := by
    intro g hg
    have h2 : (pairGroup C).chord g ≤ s := hg
    obtain ⟨w, hw, _⟩ := small_copies (by nlinarith) h2
    change comp C g = 1
    rw [hw, comp_Phi]
  have e1 : (pairGroup C).probHaar ((pairGroup C).shell s) = (cL C)⁻¹ * nu C (bal C s) := by
    rw [← inter_eq_left.2 hsub, ← Measure.restrict_apply hsh, haar_comp, Measure.smul_apply, smul_eq_mul,
      Measure.map_apply (Phi_cont 1).measurable hsh]
    rfl
  unfold Measure.real
  rw [e1]
  refine ENNReal.toReal_mono (measure_ne_top _ _) ?_
  calc (cL C)⁻¹ * nu C (bal C s) ≤ 1 * nu C (bal C s) := by
        refine mul_le_mul_left ?_ _
        exact ENNReal.inv_le_one.2 (by unfold cL; exact_mod_cast Fintype.card_pos)
    _ = _ := one_mul _

theorem right_nu (g : C → Q) : MeasurePreserving (fun (w : C → Q) c => w c * g c) (nu C) (nu C) := by
  unfold nu
  exact measurePreserving_pi (fun _ => haar) (fun _ => haar) (f := fun c u => u * g c) fun c => measurePreserving_mul_right haar _

/-- The ball of moves around `v₁`. -/
def bals (s : ℝ) (v₁ : Edge (Site n) → C → Q) : Set (Edge (Site n) → C → Q) := {v | ∀ e, (fun c => v e c * (v₁ e c)⁻¹) ∈ bal C s}

theorem bals_eq (s : ℝ) (v₁ : Edge (Site n) → C → Q) :
    bals s v₁ = univ.pi fun e => (fun (w : C → Q) c => w c * (v₁ e c)⁻¹) ⁻¹' bal C s := by ext v; simp [bals]

theorem bals_meas (s : ℝ) (v₁ : Edge (Site n) → C → Q) : MeasurableSet (bals s v₁) := by
  rw [bals_eq]; exact MeasurableSet.univ_pi fun e => (right_nu _).measurable (bal_meas s)

theorem ball_nus (s : ℝ) (v₁ : Edge (Site n) → C → Q) :
    (nus C n).real (bals s v₁) = (nu C).real (bal C s) ^ Fintype.card (Edge (Site n)) := by
  unfold Measure.real nus
  rw [bals_eq, Measure.pi_pi, ENNReal.toReal_prod]
  have h : ∀ e : Edge (Site n), nu C ((fun (w : C → Q) c => w c * (v₁ e c)⁻¹) ⁻¹' bal C s) = nu C (bal C s) := fun e =>
    (right_nu fun c => (v₁ e c)⁻¹).measure_preimage (bal_meas s).nullMeasurableSet
  simp only [h]
  rw [Finset.prod_const, Finset.card_univ]

theorem bal_near {s ε : ℝ} (hε : Real.sqrt (Fintype.card C) * s ≤ ε) (s0 : 0 ≤ s) {g : C → Q} (h : g ∈ bal C s) (c : C) : ‖qt (g c) - 1‖ ≤ ε := by
  have hK : (0:ℝ) < Fintype.card C := by exact_mod_cast Fintype.card_pos
  refine le_trans ?_ hε
  have h1 : (pairGroup C).chord (Phi g 1) ≤ s := h
  have h2 := pow_le_pow_left₀ ((pairGroup C).chord_nonneg _) h1 2
  rw [chord_Phi] at h2
  refine le_of_sq_le_sq ?_ (by positivity)
  rw [mul_pow, Real.sq_sqrt hK.le]
  have h3 : 1 - a0 (g c) ≤ ∑ c, (1 - a0 (g c)) :=
    Finset.single_le_sum (f := fun c => 1 - a0 (g c)) (fun c _ => by linarith [(abs_le.1 (YMR110x.abs_re_le (g c))).2]) (Finset.mem_univ c)
  have h4 : ‖qt (g c) - 1‖ ^ 2 = 2 * (1 - a0 (g c)) := by rw [one_sub_a0]; unfold dq; rw [qt_one]; ring
  rw [h4]
  calc 2 * (1 - a0 (g c)) ≤ 2 * ∑ c, (1 - a0 (g c)) := by linarith
    _ = Fintype.card C * (2 / Fintype.card C * ∑ c, (1 - a0 (g c))) := by field_simp
    _ ≤ Fintype.card C * s ^ 2 := mul_le_mul_of_nonneg_left h2 hK.le

/-! ### The action of the window -/

variable {R : PathData (pairGroup C)} {cl : Clip} {p : BudgetPoint} {σ A Λ β : ℝ} {r w q : ℕ}

theorem ctr_ball (hq : 2 * (r + 8) ≤ q) {i : Signed × Site n} (hi : ¬ Disjoint (ball (ctr i) (r + 8) : Set (Site n)) (quad n (w + q))) :
    (ball (i.1.act i.2) (r + 8) : Set (Site n)) ⊆ quad n w := by
  intro x hx
  obtain ⟨z, hz, hz'⟩ := Set.not_disjoint_iff.1 hi
  refine quad_margin hz' ?_
  have h1 : separation (ctr i) z ≤ r + 8 := mem_ball.1 hz
  have h2 : separation (ctr i) x ≤ r + 8 := mem_ball.1 hx
  have h3 := separation_triangle z (ctr i) x
  rw [separation_comm z (ctr i)] at h3
  omega

theorem sum_count {K : ℝ} (hK : 0 ≤ K) (F : Finset (Signed × Site n)) :
    ∑ _i ∈ F, (Fintype.card Signed : ℝ)⁻¹ * K ≤ Fintype.card (Site n) * K := by
  have h1 : (0:ℝ) < Fintype.card Signed := by exact_mod_cast Fintype.card_pos
  rw [Finset.sum_const, nsmul_eq_mul]
  calc (F.card : ℝ) * ((Fintype.card Signed : ℝ)⁻¹ * K) ≤ (Fintype.card (Signed × Site n) : ℝ) * ((Fintype.card Signed : ℝ)⁻¹ * K) :=
        mul_le_mul_of_nonneg_right (by exact_mod_cast Finset.card_le_univ F) (by positivity)
    _ = _ := by rw [Fintype.card_prod]; push_cast; field_simp

theorem Ein_upper (h : Weak R σ A Λ) (hm : R.metric_zero cl) (hβ : 0 ≤ β) (hq : 2 * (r + 8) ≤ q) {W : Config (pairGroup C) n}
    {M : Site n → Axis → Axis → (pairGroup C).Color} {m δ T : ℝ} (hS : Slow (quad n w) W M m δ) (m0 : 0 ≤ m) (hU : SmallOn (quad n w) W T) (T0 : 0 ≤ T)
    (hT : T ≤ p.threshold) (h0 : 0 ≤ siteCost σ A Λ β r m δ T) :
    Ein (quad n (w + q)) r R cl p β W ≤ Fintype.card (Site n) * siteCost σ A Λ β r m δ T :=
  (Finset.sum_le_sum fun i hi => piece_upper h hm hβ hS m0 hU T0 hT i (ctr_ball hq (Finset.mem_filter.1 hi).2)).trans (sum_count h0 _)

theorem Ein_lower (h : Weak R σ A Λ) (hβ : 0 ≤ β) (hq : 2 * (r + 8) ≤ q) {W : Config (pairGroup C) n} {T : ℝ} (hU : SmallOn (quad n w) W T)
    (T0 : 0 ≤ T) (h0 : 0 ≤ restCost A Λ β T) : -(Fintype.card (Site n) * restCost A Λ β T) ≤ Ein (quad n (w + q)) r R cl p β W := by
  have h1 : ∑ _i ∈ Finset.univ.filter (fun i : Signed × Site n => ¬ Disjoint (ball (ctr i) (r + 8) : Set (Site n)) (quad n (w + q))),
      -((Fintype.card Signed : ℝ)⁻¹ * restCost A Λ β T) ≤ Ein (quad n (w + q)) r R cl p β W :=
    Finset.sum_le_sum fun i hi => piece_lower h hβ hU T0 i (ctr_ball hq (Finset.mem_filter.1 hi).2)
  rw [Finset.sum_neg_distrib] at h1
  have h2 := sum_count h0 (Finset.univ.filter (fun i : Signed × Site n => ¬ Disjoint (ball (ctr i) (r + 8) : Set (Site n)) (quad n (w + q))))
  linarith

/-! ### The means over the moves -/

variable {Y : Set (Site n)} {E : Config (pairGroup C) n → ℝ} {t c : ℝ} {Γ : Finset (Edge (Site n))}

theorem zz_le {K : ℝ} (hE : Win1 X E) (h : ∀ W, small ts X W → -K ≤ E W) (V : Config (pairGroup C) n) : zz Y (wt ts X E) V ≤ Real.exp K := by
  have h1 : ∀ W, wt ts X E W ≤ Real.exp K := by
    intro W
    unfold wt ind
    split_ifs with hs
    · rw [one_mul]; exact Real.exp_le_exp.2 (by linarith [h W hs])
    · rw [zero_mul]; exact (Real.exp_pos _).le
  unfold zz
  calc ∫ v, wt ts X E (move Y v V) ∂nus C n ≤ ∫ _v, Real.exp K ∂nus C n := by
        refine integral_mono ?_ (integrable_const _) fun v => h1 _
        exact ((wt_bd hE).comp ((move_cont Y).measurable.comp measurable_prodMk_right)).integrable _
    _ = Real.exp K := by simp

theorem zz_ge {K : ℝ} (hE : Win1 X E) {S : Set (Edge (Site n) → C → Q)} (hS : MeasurableSet S) {V : Config (pairGroup C) n}
    (h : ∀ v ∈ S, small t X (move Y v V) ∧ E (move Y v V) ≤ K) : (nus C n).real S * Real.exp (-K) ≤ zz Y (wt t X E) V := by
  have h1 : ∀ v, S.indicator (fun _ => Real.exp (-K)) v ≤ wt t X E (move Y v V) := by
    intro v
    by_cases hv : v ∈ S
    · obtain ⟨h2, h3⟩ := h v hv
      rw [indicator_of_mem hv]
      unfold wt ind
      rw [if_pos h2, one_mul]
      exact Real.exp_le_exp.2 (by linarith)
    · rw [indicator_of_notMem hv]; exact wt_nonneg _
  unfold zz
  calc (nus C n).real S * Real.exp (-K) = ∫ v, S.indicator (fun _ => Real.exp (-K)) v ∂nus C n := by
        rw [integral_indicator_const _ hS, smul_eq_mul]
    _ ≤ _ := integral_mono ((integrable_const _).indicator hS)
        (((wt_bd hE).comp ((move_cont Y).measurable.comp measurable_prodMk_right)).integrable _) h1

/-- The marked field, in the copies. -/
def mk (Γ : Finset (Edge (Site n))) (k : C) (u : Edge (Site n) → C → Q) : Edge (Site n) → C → Q := fun e c => if e ∈ Γ then sk k c * u e c else u e c

theorem mark_Conf (k : C) (x : Links (Per n) (Lab C)) : mark Γ (fun _ => k) (Conf x u) = Conf x (mk Γ k u) := by
  funext e
  unfold mark Conf mk
  by_cases h : e ∈ Γ
  · rw [dif_pos h, Phi_one_mul]
    congr 1; funext c; rw [if_pos h]
  · rw [dif_neg h]
    congr 1; funext c; rw [if_neg h]

/-! ### The cost of the vortex -/

/-- The new field of the copies. -/
def newf (k : C) (U' : YMR110x.Field (Lc n)) (u₀ : Edge (Site n) → C → Q) : Edge (Site n) → C → Q := fun e c => if c = k then U' e else u₀ e c

theorem newf_same (k : C) (U' : YMR110x.Field (Lc n)) (u₀ : Edge (Site n) → C → Q) : cp (newf k U' u₀) k = U' := by
  funext e; unfold cp newf; rw [if_pos rfl]
theorem newf_other {k c : C} (h : c ≠ k) (U' : YMR110x.Field (Lc n)) (u₀ : Edge (Site n) → C → Q) : cp (newf k U' u₀) c = cp u₀ c := by
  funext e; unfold cp newf; rw [if_neg h]

/-- The numbers of the vortex lemma. -/
structure Core (n : Side) (a₀ a b₀ b : ℕ) (Rv ρ τ : ℝ) : Prop where
  a1 : 0 < a
  b1 : 0 < b
  ra : 1 / (a:ℝ) ≤ ρ
  rb : 1 / (b:ℝ) ≤ ρ
  rn : Real.pi / (n.val : ℝ) ≤ ρ
  R1 : 1 ≤ Rv
  Rr : (n.val : ℝ) * ρ ≤ Rv
  t0 : 0 ≤ τ
  t1 : τ ≤ 1/4
  t2 : (n.val : ℝ) ^ 2 * τ ≤ 1/20
  t3 : 4 * ((n.val : ℝ) * τ) + 4 * (KF * ρ) ≤ 1/128

/-- **The new field**: small plaquettes, a slowly changing curvature in one copy, and outside the core the given field with the line of signs. -/
theorem new_copies {a₀ a b₀ b : ℕ} {Rv ρ τ : ℝ} (h : Core n a₀ a b₀ b Rv ρ τ) (hw : 1 ≤ w) (hts : Real.sqrt (Fintype.card C) * ts ≤ τ) (ts0 : 0 ≤ ts)
    {u₀ : Edge (Site n) → C → Q} (hs : small ts (quad n w) (Conf (std n (pat B)) u₀)) (k : C) :
    ∃ (U' : YMR110x.Field (Lc n)) (M : Site n → Axis → Axis → ℍ[ℝ]),
      Copies (quad n w) (newf k U' u₀) k M τ (CV Rv * (ρ ^ 2 + τ)) (CV Rv * (ρ ^ 3 + τ)) ∧
      ∀ (x : Site n) (i : Axis), x ∈ quad n w → x + step i ∈ quad n w → ¬ (core (L := Lc n) a₀ a b₀ b x ∧ core (L := Lc n) a₀ a b₀ b (x + step i)) →
        U' (x, i) = line (L := Lc n) a₀ a b₀ b x i * u₀ (x, i) k := by
  have hsm : ∀ c, Small (L := Lc n) (quad n w) (cp u₀ c) τ := fun c x i j hij hx hi hj => (copies_small hw hs ts0 c x i j hij hx hi hj).trans hts
  have W : Win (L := Lc n) (quad n w) (cp u₀ k) a b (n.val : ℝ) ρ τ :=
    { thick := quad_thick w
      corner := quad_corner
      small := hsm k
      t0 := h.t0
      A0 := h.a1
      B0 := h.b1
      edge0 := fun x hx => (quad_edge hw hx).1
      edge1 := fun x hx => (quad_edge hw hx).2
      l2 := le_rfl
      l3 := le_rfl
      rA := h.ra
      rB := h.rb
      r2 := h.rn
      r3 := h.rn
      lt := h.t2 }
  obtain ⟨U', M, _, h2, h3, _, h5⟩ := vortex h.R1 W h.Rr h.t3 h.t1 a₀ b₀
  refine ⟨U', M, ⟨fun c hc x i j hij hx hi hj => ?_, fun x i j hij hx hi hj => ?_, fun x i j l _ hx hi hj hl hli hlj => ?_⟩, fun x i hx hi hc => h2 x i hx hi hc⟩
  · rw [newf_other hc]; exact hsm c x i j hij hx hi hj
  · rw [newf_same]; exact h3 x i j hij hx hi hj
  · rw [newf_same]; exact h5 x i j l hx hi hj hl hli hlj

theorem small_mono {t t' : ℝ} (h : t ≤ t') {U : Config (pairGroup C) n} (hU : small t X U) : small t' X U := fun f hf => (hU f hf).trans h

/-- **Lemma 2 of the note, as an inequality between numbers.** -/
theorem below_of (hR : Weak R σ A Λ) (hm : R.metric_zero cl) (hβ : 0 ≤ β) (hr : 2 ≤ p.threshold * Real.exp (r / cl.relaxation)) (hq : 2 * (r + 8) ≤ q)
    (hw : 1 ≤ w) {a₀ a b₀ b : ℕ} {Rv ρ τ : ℝ} (h : Core n a₀ a b₀ b Rv ρ τ)
    (hcore : ∀ x : Site n, core (L := Lc n) a₀ a b₀ b x → x ∈ quad n (w + q))
    (hΓ : ∀ e : Edge (Site n), inL (quad n w) e → ¬ inL (quad n (w + q)) e → (e ∈ Γ ↔ e.2 = 0 ∧ (e.1 0).val = a₀ + a ∧ b₀ + b ≤ (e.1 1).val))
    (hts : Real.sqrt (Fintype.card C) * ts ≤ τ) (ts0 : 0 ≤ ts) {s ε m δ T q₀ K₂ K₃ : ℝ} (s0 : 0 ≤ s) (hε : Real.sqrt (Fintype.card C) * s ≤ ε)
    (hK2 : CV Rv * (ρ ^ 2 + τ) + 4 * ε ≤ K₂) (hK3 : CV Rv * (ρ ^ 3 + τ) + 4 * ε ≤ K₃) (hK : CV Rv * (ρ ^ 2 + τ) ≤ 2)
    (T0 : 0 ≤ T) (hT : T ≤ p.threshold) (h1 : (τ + 4 * ε) ^ 2 + K₂ ^ 2 / Fintype.card C ≤ T ^ 2)
    (m0 : 0 ≤ m) (h2 : K₂ ^ 2 / Fintype.card C ≤ m ^ 2) (d0 : 0 ≤ δ) (h3 : (τ + 4 * ε) ^ 2 + K₃ ^ 2 / Fintype.card C ≤ δ ^ 2)
    (A0 : 0 ≤ A) (Λ0 : 0 ≤ Λ) (q0 : 0 ≤ q₀) (hq₀ : q₀ ≤ (nu C).real (bal C s)) (c0 : 0 ≤ c)
    (hc : c * Real.exp (Fintype.card (Site n) * restCost A Λ β ts) ≤
      q₀ ^ Fintype.card (Edge (Site n)) * Real.exp (-(Fintype.card (Site n) * siteCost σ A Λ β r m δ T))) :
    Below (C := C) c p.threshold ts (quad n w) (quad n (w + q)) Γ (Ein (quad n (w + q)) r R cl p β) := by
  intro B k u
  have hE := win_Ein (n := n) (w := w) (β := β) hR hr hq
  have r1 : 0 ≤ restCost A Λ β ts := by unfold restCost; positivity
  have r2 : 0 ≤ siteCost σ A Λ β r m δ T := by unfold siteCost restCost; positivity
  have hX : ∀ x ∈ quad n w, x 0 ≠ -1 := fun x hx => (quad_edge hw hx).1
  by_cases hex : ∃ v₀, small ts (quad n w) (move (quad n (w + q)) v₀ (mark Γ (fun _ => k) (Conf (std n (pat B)) u)))
  swap
  · have h0 : zz (quad n (w + q)) (wt ts (quad n w) (Ein (quad n (w + q)) r R cl p β)) (mark Γ (fun _ => k) (Conf (std n (pat B)) u)) = 0 := by
      unfold zz
      have : ∀ v, wt ts (quad n w) (Ein (quad n (w + q)) r R cl p β) (move (quad n (w + q)) v (mark Γ (fun _ => k) (Conf (std n (pat B)) u))) = 0 := fun v => by
        unfold wt ind; rw [if_neg fun hh => hex ⟨v, hh⟩, zero_mul]
      simp only [this, integral_zero]
    rw [h0, mul_zero]
    exact zz_nonneg wt_nonneg _
  obtain ⟨v₀, hv₀⟩ := hex
  rw [mark_Conf, move_Conf] at hv₀
  obtain ⟨u₀, hu₀⟩ : ∃ u₀, u₀ = mv (quad n (w + q)) v₀ (mk Γ k u) := ⟨_, rfl⟩
  rw [← hu₀] at hv₀
  obtain ⟨U', M, hcop, hline⟩ := new_copies h hw hts ts0 hv₀ k
  obtain ⟨u₁, hu₁⟩ : ∃ u₁, u₁ = newf k U' u₀ := ⟨_, rfl⟩
  rw [← hu₁] at hcop
  -- outside the inner window the new field is the given one
  have hout : ∀ (x : Site n) (i : Axis), x ∈ quad n w → x + step i ∈ quad n w → ¬ inL (quad n (w + q)) (x, i) → ∀ c, u₁ (x, i) c = u (x, i) c := by
    intro x i hx hi hY c'
    have e0 : u₀ (x, i) = mk Γ k u (x, i) := by rw [hu₀]; unfold mv; rw [if_neg hY]
    by_cases hck : c' = k
    · subst hck
      have e1 := hline x i hx hi fun hh => hY ⟨hcore _ hh.1, hcore _ hh.2⟩
      rw [hu₁]; unfold newf; rw [if_pos rfl, e1, e0]
      have hg := hΓ (x, i) ⟨hx, hi⟩ hY
      unfold line mk
      by_cases hG : (x, i) ∈ Γ
      · rw [if_pos (hg.1 hG), if_pos hG, sk_same, ← cen_mone, ← mul_assoc, cen_sq, one_mul]
      · rw [if_neg fun hh => hG (hg.2 hh), if_neg hG, one_mul]
    · rw [hu₁]; unfold newf; rw [if_neg hck, e0]
      unfold mk
      split_ifs
      · rw [sk_other hck, one_mul]
      · rfl
  -- the ball of moves
  obtain ⟨v₁, hv₁⟩ : ∃ v₁ : Edge (Site n) → C → Q, v₁ = fun e c => u₁ e c * (u e c)⁻¹ := ⟨_, rfl⟩
  have ε0 : 0 ≤ ε := (by positivity : (0:ℝ) ≤ Real.sqrt (Fintype.card C) * s).trans hε
  have hball : ∀ v ∈ bals s v₁, small p.threshold (quad n w) (move (quad n (w + q)) v (Conf (std n (pat B)) u)) ∧
      Ein (quad n (w + q)) r R cl p β (move (quad n (w + q)) v (Conf (std n (pat B)) u)) ≤ Fintype.card (Site n) * siteCost σ A Λ β r m δ T := by
    intro v hv
    rw [move_Conf]
    have hclose : Close (quad n w) u₁ (mv (quad n (w + q)) v u) ε := by
      intro x i hx hi c'
      unfold mv
      split_ifs with hY
      · have e1 : v (x, i) c' * u (x, i) c' = (v (x, i) c' * (v₁ (x, i) c')⁻¹) * u₁ (x, i) c' := by rw [hv₁]; group
        change ‖qt (v (x, i) c' * u (x, i) c') - qt (u₁ (x, i) c')‖ ≤ ε
        rw [e1]
        exact mul_near _ _ (bal_near hε s0 (hv (x, i)) c')
      · rw [hout x i hx hi hY, sub_self, norm_zero]; exact ε0
    have hcop' := hcop.move hclose ε0 quad_corner (by linarith)
    have hcop2 : Copies (quad n w) (mv (quad n (w + q)) v u) k M (τ + 4 * ε) K₂ K₃ :=
      ⟨hcop'.other, fun x i j hij hx hi hj => ⟨(hcop'.main x i j hij hx hi hj).1.trans hK2, (hcop'.main x i j hij hx hi hj).2.1.trans hK3,
        (hcop'.main x i j hij hx hi hj).2.2.trans hK2⟩, fun x i j l hij hx hi hj hl hli hlj => (hcop'.slow x i j l hij hx hi hj hl hli hlj).trans hK3⟩
    have t0' : 0 ≤ τ + 4 * ε := by linarith [h.t0]
    have a1 := hcop2.small_on (B := B) hX t0' T0 h1
    have a2 := hcop2.slow_field (B := B) hX m0 d0 h2 h3
    exact ⟨small_mono hT a1, Ein_upper hR hm hβ hq a2 m0 a1 T0 hT r2⟩
  have low := zz_ge hE (bals_meas s v₁) hball
  have up := zz_le (Y := quad n (w + q)) hE (fun W hW => Ein_lower (cl := cl) (p := p) (q := q) hR hβ hq hW ts0 r1)
    (mark Γ (fun _ => k) (Conf (std n (pat B)) u))
  rw [ball_nus] at low
  calc c * zz (quad n (w + q)) (wt ts (quad n w) (Ein (quad n (w + q)) r R cl p β)) (mark Γ (fun _ => k) (Conf (std n (pat B)) u))
      ≤ c * Real.exp (Fintype.card (Site n) * restCost A Λ β ts) := mul_le_mul_of_nonneg_left up c0
    _ ≤ q₀ ^ Fintype.card (Edge (Site n)) * Real.exp (-(Fintype.card (Site n) * siteCost σ A Λ β r m δ T)) := hc
    _ ≤ (nu C).real (bal C s) ^ Fintype.card (Edge (Site n)) * Real.exp (-(Fintype.card (Site n) * siteCost σ A Λ β r m δ T)) :=
        mul_le_mul_of_nonneg_right (pow_le_pow_left₀ q0 hq₀ _) (Real.exp_pos _).le
    _ ≤ _ := low
end YMR110sd
#print axioms YMR110sd.bal_lower
#print axioms YMR110sd.below_of
