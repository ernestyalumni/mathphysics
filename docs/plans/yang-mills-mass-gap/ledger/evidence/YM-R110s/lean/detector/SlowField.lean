import CutAction
import YM.Work.H03
/-!
# YM-R110sd, Lemma 2, first part: fields whose curvature changes slowly

`Slow D U M m δ`: on `D` the curvature of the plaquettes of `U` is within `δ` of `M`, `‖M‖ ≤ m`, and the transport of `M` along one link
changes it by at most `δ`.

* `near_dir`: the same for squares with steps in all directions, with `4 δ`;  `far_walk`: transport along a path;
* **`slot_near`**: one term of the current `ell` in a reflected and permuted field.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson MeasureTheory Set
open scoped BigOperators Classical

variable {G : Gauge} {n : Side}

/-- The sign of a step. -/
def sgd (d : Step) : ℝ := if d.neg then -1 else 1

theorem sgd_rev (d : Step) : sgd d.rev = -sgd d := by rcases d with ⟨i, h | h⟩ <;> simp [sgd, Step.rev]
theorem sgd_pos (i : Axis) : sgd (posDir i) = 1 := rfl
theorem sgd_abs (d : Step) : |sgd d| = 1 := by rcases d with ⟨i, h | h⟩ <;> simp [sgd]

structure Slow (D : Set (Site n)) (U : Config G n) (M : Site n → Axis → Axis → G.Color) (m δ : ℝ) : Prop where
  d0 : 0 ≤ δ
  anti : ∀ x i j, M x j i = -M x i j
  near : ∀ x i j, i ≠ j → (ball x 3 : Set (Site n)) ⊆ D → ‖G.curvature (travel U x (square i j)) - M x i j‖ ≤ δ
  bound : ∀ x ∈ D, ∀ i j, ‖M x i j‖ ≤ m
  slow : ∀ x i j k, i ≠ j → (ball x 3 : Set (Site n)) ⊆ D → ‖G.adjoint (U (x, k)) (M (x + step k) i j) - M x i j‖ ≤ δ

variable {D : Set (Site n)} {U : Config G n} {M : Site n → Axis → Axis → G.Color} {m δ : ℝ}

theorem ball_sub {x : Site n} {a b : ℕ} (hab : a ≤ b) (h : (ball x b : Set (Site n)) ⊆ D) : (ball x a : Set (Site n)) ⊆ D :=
  fun _ hy => h (mem_ball.2 ((mem_ball.1 hy).trans hab))

theorem ball_next {x y : Site n} {a b : ℕ} (hy : separation x y ≤ 1) (hab : a + 1 ≤ b) (h : (ball x b : Set (Site n)) ⊆ D) :
    (ball y a : Set (Site n)) ⊆ D := by
  intro z hz
  have h1 : separation y z ≤ a := mem_ball.1 hz
  have h2 := separation_triangle x y z
  exact h (mem_ball.2 (by omega))

theorem self_mem {x : Site n} {a : ℕ} (h : (ball x a : Set (Site n)) ⊆ D) : x ∈ D :=
  h (mem_ball.2 (by rw [separation_self]; exact Nat.zero_le _))

theorem step_sep (x : Site n) (d : Step) : separation x (x + d.vec) ≤ 1 := visits_sep x [d] (x + d.vec) (by simp [visits])

theorem adj_sub (u : G.El) (a b : G.Color) : ‖G.adjoint u⁻¹ a - b‖ = ‖G.adjoint u b - a‖ := by
  have h1 : a = G.adjoint u (G.adjoint u⁻¹ a) := by rw [← G.adjoint_mul, mul_inv_cancel, G.adjoint_one]
  conv_rhs => rw [h1, ← map_sub, G.norm_adjoint]
  exact norm_sub_rev _ _

/-- The transport along one step in any direction. -/
theorem slow_step (h : Slow D U M m δ) {x : Site n} (hx : (ball x 4 : Set (Site n)) ⊆ D) (d : Step) {i j : Axis} (hij : i ≠ j) :
    ‖G.adjoint (d.read U x) (M (x + d.vec) i j) - M x i j‖ ≤ δ := by
  rcases d with ⟨k, b⟩
  cases b
  · exact h.slow x i j k hij (ball_sub (by norm_num) hx)
  · change ‖G.adjoint ((U (x - step k, k))⁻¹) (M (x + -step k) i j) - M x i j‖ ≤ δ
    rw [← sub_eq_add_neg, adj_sub]
    have h1 := h.slow (x - step k) i j k hij (ball_next (x := x) (by rw [sub_eq_add_neg]; exact step_sep x (negDir k)) (by norm_num) hx)
    rwa [sub_add_cancel] at h1

/-- The square that starts at the next corner. -/
theorem near_next (h : Slow D U M m δ) {x : Site n} (hx : (ball x 4 : Set (Site n)) ⊆ D) {a b : Step} (hab : a.dir ≠ b.dir) {K : ℝ}
    (hK : ‖G.curvature (travel U x (oriented a b)) - (sgd a * sgd b) • M x a.dir b.dir‖ ≤ K) :
    ‖G.curvature (travel U (x + a.vec) (oriented b a.rev)) - (sgd b * sgd a.rev) • M (x + a.vec) b.dir a.rev.dir‖ ≤ K + δ := by
  have e1 : (sgd b * sgd a.rev) • M (x + a.vec) b.dir a.rev.dir = (sgd a * sgd b) • M (x + a.vec) a.dir b.dir := by
    change (sgd b * sgd a.rev) • M (x + a.vec) b.dir a.dir = _
    rw [h.anti _ a.dir b.dir, sgd_rev, smul_neg, ← neg_smul]
    congr 1; ring
  have e2 : G.curvature (travel U (x + a.vec) (oriented b a.rev)) = G.adjoint (a.read U x)⁻¹ (G.curvature (travel U x (oriented a b))) := by
    rw [oriented_next, ← G.curvature_conjugate, inv_inv]
  have h1 := slow_step h hx a hab
  rw [e1, e2]
  have e3 : G.adjoint (a.read U x)⁻¹ (G.curvature (travel U x (oriented a b))) - (sgd a * sgd b) • M (x + a.vec) a.dir b.dir =
      G.adjoint (a.read U x)⁻¹ (G.curvature (travel U x (oriented a b)) - (sgd a * sgd b) • M x a.dir b.dir) +
        (sgd a * sgd b) • (G.adjoint (a.read U x)⁻¹ (M x a.dir b.dir) - M (x + a.vec) a.dir b.dir) := by
    rw [map_sub, map_smul, smul_sub]; abel
  rw [e3]
  refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
  · rw [G.norm_adjoint]; exact hK
  · rw [norm_smul, Real.norm_eq_abs, abs_mul, sgd_abs, sgd_abs, one_mul, one_mul, adj_sub]
    exact h1

/-- **The curvature of the squares with steps in all directions.** -/
theorem near_dir (h : Slow D U M m δ) {x : Site n} (hx : (ball x 7 : Set (Site n)) ⊆ D) (a b : Step) (hab : a.dir ≠ b.dir) :
    ‖G.curvature (travel U x (oriented a b)) - (sgd a * sgd b) • M x a.dir b.dir‖ ≤ 4 * δ := by
  have d0 := h.d0
  -- both steps positive
  have p1 : ∀ (x : Site n) (i j : Axis), i ≠ j → (ball x 3 : Set (Site n)) ⊆ D →
      ‖G.curvature (travel U x (oriented (posDir i) (posDir j))) - (sgd (posDir i) * sgd (posDir j)) • M x (posDir i).dir (posDir j).dir‖ ≤ δ := by
    intro x i j hij hx
    rw [sgd_pos, sgd_pos, one_mul, one_smul]
    exact h.near x i j hij hx
  have back : ∀ (x : Site n) (j : Axis), x + (negDir j).vec + (posDir j).vec = x := fun x j => by
    rw [Step.vec_neg, Step.vec_pos]; abel
  have back' : ∀ (x : Site n) (j : Axis), x + (posDir j).vec + (negDir j).vec = x := fun x j => by
    rw [Step.vec_neg, Step.vec_pos]; abel
  have p2 : ∀ (x : Site n) (i j : Axis), i ≠ j → (ball x 5 : Set (Site n)) ⊆ D →
      ‖G.curvature (travel U x (oriented (posDir i) (negDir j))) - (sgd (posDir i) * sgd (negDir j)) • M x (posDir i).dir (negDir j).dir‖ ≤ δ + δ := by
    intro x i j hij hx
    have hx' : (ball (x + (negDir j).vec) 4 : Set (Site n)) ⊆ D := ball_next (step_sep x _) (by norm_num) hx
    have := near_next h hx' (a := posDir j) (b := posDir i) hij.symm (p1 _ j i hij.symm (ball_sub (by norm_num) hx'))
    rwa [back, Step.rev_pos] at this
  have p3 : ∀ (x : Site n) (i j : Axis), i ≠ j → (ball x 6 : Set (Site n)) ⊆ D →
      ‖G.curvature (travel U x (oriented (negDir i) (negDir j))) - (sgd (negDir i) * sgd (negDir j)) • M x (negDir i).dir (negDir j).dir‖ ≤ δ + δ + δ := by
    intro x i j hij hx
    have hx' : (ball (x + (negDir j).vec) 5 : Set (Site n)) ⊆ D := ball_next (step_sep x _) (by norm_num) hx
    have := near_next h (ball_sub (by norm_num) hx') (a := posDir j) (b := negDir i) hij.symm (p2 _ j i hij.symm hx')
    rwa [back, Step.rev_pos] at this
  have p4 : ∀ (x : Site n) (i j : Axis), i ≠ j → (ball x 7 : Set (Site n)) ⊆ D →
      ‖G.curvature (travel U x (oriented (negDir i) (posDir j))) - (sgd (negDir i) * sgd (posDir j)) • M x (negDir i).dir (posDir j).dir‖ ≤
        δ + δ + δ + δ := by
    intro x i j hij hx
    have hx' : (ball (x + (posDir j).vec) 6 : Set (Site n)) ⊆ D := ball_next (step_sep x _) (by norm_num) hx
    have := near_next h (ball_sub (by norm_num) hx') (a := negDir j) (b := negDir i) hij.symm (p3 _ j i hij.symm hx')
    rwa [back', Step.rev_neg] at this
  rcases a with ⟨i, s⟩; rcases b with ⟨j, t⟩
  cases s <;> cases t
  · exact (p1 x i j hab (ball_sub (by norm_num) hx)).trans (by linarith)
  · exact (p2 x i j hab (ball_sub (by norm_num) hx)).trans (by linarith)
  · exact (p4 x i j hab hx).trans (by linarith)
  · exact (p3 x i j hab (ball_sub (by norm_num) hx)).trans (by linarith)

/-- Transport along a path. -/
theorem far_walk (h : Slow D U M m δ) {i j : Axis} (hij : i ≠ j) (w : Walk) (x : Site n) (hx : (ball x (w.length + 4) : Set (Site n)) ⊆ D) :
    ‖G.adjoint (travel U x w) (M (stop x w) i j) - M x i j‖ ≤ w.length * δ := by
  induction w generalizing x with
  | nil => simp [travel, stop]
  | cons d w ih =>
    have h1 := ih (x + d.vec) (ball_next (step_sep x d) (by show w.length + 4 + 1 ≤ w.length + 1 + 4; omega) hx)
    have h2 := slow_step h (ball_sub (by rw [List.length_cons]; omega) hx) d hij
    have e : G.adjoint (travel U x (d :: w)) (M (stop x (d :: w)) i j) - M x i j =
        G.adjoint (d.read U x) (G.adjoint (travel U (x + d.vec) w) (M (stop (x + d.vec) w) i j) - M (x + d.vec) i j) +
          (G.adjoint (d.read U x) (M (x + d.vec) i j) - M x i j) := by
      rw [travel, stop, G.adjoint_mul, map_sub]; abel
    rw [e]
    refine (norm_add_le _ _).trans ?_
    rw [G.norm_adjoint, List.length_cons]; push_cast
    linarith

/-! ### One term of the current -/

theorem wrap_stop (w : Walk) (y : Cover) (x : Site n) : wrap n (stop y w) + x = stop (wrap n y + x) w := by
  induction w generalizing y with
  | nil => rfl
  | cons d w ih =>
    rw [stop, stop, ih, map_add, wrap_vec]
    congr 1; abel

theorem act_stop (s : Signed) (w : Walk) (x : Site n) : s.act (stop x w) = stop (s.act x) (w.map (·.rotate s)) := by
  induction w generalizing x with
  | nil => rfl
  | cons d w ih => rw [stop, List.map_cons, stop, ih, Signed.act_add, Step.vec_rotate]

/-- The slowly changing field in the direction of a plaquette, after the signed permutation `s`. -/
def turnM (M : Site n → Axis → Axis → G.Color) (s : Signed) (y : Site n) (q : PlaqAxes) : G.Color :=
  (sgd ((posDir q.1.1).rotate s) * sgd ((posDir q.1.2).rotate s)) • M y (s.perm q.1.1) (s.perm q.1.2)

theorem turnM_norm (h : Slow D U M m δ) {y : Site n} (hy : y ∈ D) (s : Signed) (q : PlaqAxes) : ‖turnM M s y q‖ ≤ m := by
  unfold turnM
  rw [norm_smul, Real.norm_eq_abs, abs_mul, sgd_abs, sgd_abs, one_mul, one_mul]
  exact h.bound y hy _ _

theorem square_rotate (s : Signed) (i j : Axis) : (square i j).map (·.rotate s) = oriented ((posDir i).rotate s) ((posDir j).rotate s) := by
  rw [show square i j = oriented (posDir i) (posDir j) from rfl, oriented, oriented]
  simp [← Step.rev_rotate]

theorem affine_zero (s : Signed) (x : Site n) : affine s 0 x = s.act x := add_zero _

/-- **One term of the current is near the field `M` at the site.** -/
theorem slot_near (h : Slow D U M m δ) (a : Slot) (s : Signed) (x : Site n) (hx : (ball (s.act x) (a.walk.length + 7) : Set (Site n)) ⊆ D) :
    ‖a.atSite (Lattice.pull s 0 U) x - turnM M s (s.act x) a.plaq‖ ≤ a.length * δ := by
  have hd : (s.perm a.plaq.1.1) ≠ s.perm a.plaq.1.2 := s.perm.injective.ne a.plaq.2.ne
  have e1 : a.atSite (Lattice.pull s 0 U) x = G.adjoint (travel U (s.act x) (a.walk.map (·.rotate s)))
      (G.curvature (travel U (stop (s.act x) (a.walk.map (·.rotate s))) (oriented ((posDir a.plaq.1.1).rotate s) ((posDir a.plaq.1.2).rotate s)))) := by
    unfold Slot.atSite Slot.eval
    rw [travel_at, map_zero, zero_add, travel_pull, affine_zero]
    congr 2
    change travel (expandAt x (Lattice.pull s 0 U)) (stop 0 a.walk) (square _ _) = _
    rw [travel_at, wrap_stop, map_zero, zero_add, travel_pull, affine_zero, act_stop, square_rotate]
  obtain ⟨w, hw⟩ : ∃ w : Walk, w = a.walk.map (·.rotate s) := ⟨_, rfl⟩
  have hl : w.length = a.walk.length := by rw [hw, List.length_map]
  rw [e1, ← hw]
  have hv : ∀ (w : Walk) (y : Site n) (k : ℕ), (ball y (w.length + k) : Set (Site n)) ⊆ D → (ball (stop y w) k : Set (Site n)) ⊆ D := by
    intro w
    induction w with
    | nil => intro y k hy; exact ball_sub (Nat.le_add_left _ _) hy
    | cons d w ih =>
      intro y k hy
      exact ih (y + d.vec) k (ball_next (step_sep y d) (by rw [List.length_cons]; omega) hy)
  rw [← hl] at hx
  have h1 := near_dir h (hv w _ 7 hx) ((posDir a.plaq.1.1).rotate s) ((posDir a.plaq.1.2).rotate s) hd
  have h2 := far_walk h hd w _ (ball_sub (by omega) hx)
  have e2 : G.adjoint (travel U (s.act x) w) (G.curvature (travel U (stop (s.act x) w) (oriented ((posDir a.plaq.1.1).rotate s)
      ((posDir a.plaq.1.2).rotate s)))) - turnM M s (s.act x) a.plaq =
      G.adjoint (travel U (s.act x) w) (G.curvature (travel U (stop (s.act x) w) (oriented ((posDir a.plaq.1.1).rotate s)
        ((posDir a.plaq.1.2).rotate s))) - turnM M s (stop (s.act x) w) a.plaq) +
      (sgd ((posDir a.plaq.1.1).rotate s) * sgd ((posDir a.plaq.1.2).rotate s)) •
        (G.adjoint (travel U (s.act x) w) (M (stop (s.act x) w) (s.perm a.plaq.1.1) (s.perm a.plaq.1.2)) -
          M (s.act x) (s.perm a.plaq.1.1) (s.perm a.plaq.1.2)) := by
    unfold turnM
    rw [map_sub, map_smul, smul_sub]; abel
  rw [e2]
  refine (norm_add_le _ _).trans ?_
  rw [G.norm_adjoint, norm_smul, Real.norm_eq_abs, abs_mul, sgd_abs, sgd_abs, one_mul, one_mul]
  have h3 : (a.length : ℝ) = w.length + 4 := by rw [hl]; unfold Slot.length; push_cast; rfl
  rw [h3]
  have h1' : ‖G.curvature (travel U (stop (s.act x) w) (oriented ((posDir a.plaq.1.1).rotate s) ((posDir a.plaq.1.2).rotate s))) -
      turnM M s (stop (s.act x) w) a.plaq‖ ≤ 4 * δ := h1
  linarith
end YMR110sd
#print axioms YMR110sd.slot_near
