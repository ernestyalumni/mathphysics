import BridgeLocal
/-!
# YM-R110yb, part 2: the four windows

The directions 0, 1 are cut into halves by the sites 0 and `n/2`.  `win n w σ` is the set of the sites in the quarter `σ` at a distance of at
least `w` from the cuts; the directions 2, 3 are not restricted.  `rf σ` are the four reflections about the site 0.

* `region_win`: if `30 (J m + 5) + v ≤ w`, the conditional expectation of a function of the window `win n w σ` of level `m` reads only
  the sites of the quarter `win _ (v+1) σ` of the finer lattice, at every finer level;
* **`bk_four`**: the conditional expectation of a product of four functions, one in each quarter, is the product of the conditional
  expectations.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Push.GridApprox Sectors
open scoped BigOperators Topology

/-! ### Quarters and reflections -/

/-- The sign of a half. -/
def sgB (b : Bool) : ℤ := if b then -1 else 1

theorem sgB_true : sgB true = -1 := rfl
theorem sgB_false : sgB false = 1 := rfl

/-- The sites in the quarter `σ` at a distance of at least `w` from the cuts. -/
def win (n : Side) (w : ℕ) (σ : Bool × Bool) : Set (Site n) := {x |
  ((w:ℤ) ≤ sgB σ.1 * lift x 0 ∧ 2 * (sgB σ.1 * lift x 0) + 2 * w ≤ n.val) ∧
    (w:ℤ) ≤ sgB σ.2 * lift x 1 ∧ 2 * (sgB σ.2 * lift x 1) + 2 * w ≤ n.val}

/-- The reflections of the directions 0 and 1 about the site 0. -/
def rf (σ : Bool × Bool) : Signed := ⟨Equiv.refl _, fun i => if i = 0 then σ.1 else if i = 1 then σ.2 else false⟩

variable {n : Side}

theorem rf_act (σ : Bool × Bool) (x : Site n) (i : Axis) : (rf σ).act x i = if (rf σ).flip i then - x i else x i :=
  Signed.act_at (rf σ) x i

theorem win_mono {w w' : ℕ} (h : w ≤ w') (σ : Bool × Bool) : win n w' σ ⊆ win n w σ := by
  rintro x ⟨⟨a, b⟩, c, d⟩
  exact ⟨⟨by omega, by omega⟩, by omega, by omega⟩

theorem win_disjoint {w : ℕ} (hw : 1 ≤ w) {σ σ' : Bool × Bool} (h : σ ≠ σ') : Disjoint (win n w σ) (win n w σ') := by
  rw [Set.disjoint_left]
  rintro x ⟨⟨a, -⟩, b, -⟩ ⟨⟨a', -⟩, b', -⟩
  refine h (Prod.ext ?_ ?_)
  · rcases σ with ⟨s, t⟩; rcases σ' with ⟨s', t'⟩
    dsimp only at a a' ⊢
    cases s <;> cases s' <;> first | rfl | (simp only [sgB_true, sgB_false] at a a'; omega)
  · rcases σ with ⟨s, t⟩; rcases σ' with ⟨s', t'⟩
    dsimp only at b b' ⊢
    cases t <;> cases t' <;> first | rfl | (simp only [sgB_true, sgB_false] at b b'; omega)

/-- A coordinate whose centered lift is known. -/
theorem lift_of {x : Site n} {i : Axis} {z : ℤ} (h : x i = ((z : ℤ) : Per n)) (h1 : -(n.val : ℤ) < 2 * z) (h2 : 2 * z ≤ n.val) :
    lift x i = z :=
  (ZMod.valMinAbs_spec _ _).mpr ⟨h, by constructor <;> linarith⟩

theorem lift_cast (x : Site n) (i : Axis) : x i = ((lift x i : ℤ) : Per n) := (ZMod.coe_valMinAbs (x i)).symm

/-- The reflection `σ` maps the first quarter to the quarter `σ`. -/
theorem rf_maps {w : ℕ} (hw : 1 ≤ w) (σ : Bool × Bool) : MapsTo (affine (rf σ) (0 : Site n)) (win n w (false, false)) (win n w σ) := by
  rintro x ⟨⟨a, b⟩, c, d⟩
  dsimp only at a b c d
  rw [sgB_false, one_mul] at a b c d
  have key : ∀ (i : Axis) (s : Bool), (rf σ).flip i = s → (w:ℤ) ≤ lift x i → 2 * lift x i + 2 * w ≤ n.val →
      lift (affine (rf σ) (0 : Site n) x) i = sgB s * lift x i := by
    intro i s hs h1 h2
    have e : affine (rf σ) (0 : Site n) x i = (rf σ).act x i := by
      change (rf σ).act x i + (0 : Per n) = _; rw [add_zero]
    refine lift_of ?_ ?_ ?_
    · rw [e, rf_act, hs]
      cases s
      · rw [sgB_false, one_mul]; exact lift_cast x i
      · rw [sgB_true, neg_one_mul, Int.cast_neg, ← lift_cast x i]; rfl
    · cases s
      · rw [sgB_false]; omega
      · rw [sgB_true]; omega
    · cases s
      · rw [sgB_false]; omega
      · rw [sgB_true]; omega
  have k0 := key 0 σ.1 rfl a b
  have k1 := key 1 σ.2 rfl c d
  have sq : ∀ s : Bool, ∀ z : ℤ, sgB s * (sgB s * z) = z := by
    intro s z; cases s
    · rw [sgB_false]; ring
    · rw [sgB_true]; ring
  refine ⟨⟨?_, ?_⟩, ?_, ?_⟩
  · rw [k0, sq]; exact a
  · rw [k0, sq]; exact b
  · rw [k1, sq]; exact c
  · rw [k1, sq]; exact d

/-! ### The region of a window -/

variable {G : Gauge} (A : History G) (N p : ℕ) {m j : ℕ}

theorem anchor_self (x : Site (A.S.side m p)) : anchor A.S p (le_refl m) x = x := by
  unfold anchor Ratio.embed Schedule.toDepth
  simp only [tsub_self, Schedule.steps]
  rw [show ((1:Side).val : ℕ) = 1 from rfl, one_smul, wrap_lift]

/-- The region lies in the windows of the source around the sites of `X`. -/
theorem region_window (q : m ≤ j) (X : Set (Site (A.S.side m p))) :
    ∀ y ∈ region A p q X, ∃ x ∈ X, y ∈ window (anchor A.S p q x) (grows A.levels m 0 q) := by
  induction j, q using Nat.le_induction with
  | base =>
    intro y hy
    rw [region_self] at hy
    refine ⟨y, hy, ?_⟩
    rw [anchor_self]; exact window_home y _
  | succ j q ih =>
    intro y hy
    rw [region_next A p q X] at hy
    obtain ⟨x, hx, hxy⟩ := hy
    obtain ⟨z, hz, hzx⟩ := ih x hx
    refine ⟨z, hz, ?_⟩
    rw [grows_next A.levels m 0 q, ← anchor_next A.S p q]
    exact window_add (window_embed _ hzx) hxy

/-- The windows grow by less than `30 (J m + 5)` units of the lattice of level `m`. -/
theorem grows_lt (q : m ≤ j) {w : ℕ} (hw : 30 * (A.levels.clock.J m + 5) ≤ w) :
    grows A.levels m 0 q < (A.S.toDepth q p).count.val * w := by
  have h1 := scales_budget A.levels m 0 q
  have h2 := tail_pos A.levels j
  have h3 := A.S.embeds_scale (A.S.toDepth q p)
  have h4 := A.S.a_pos j
  have h5 : tail A.levels m ≤ A.S.a m * w := by
    unfold tail
    have : (30 * ((A.levels.clock.J m : ℝ) + 5)) ≤ w := by exact_mod_cast hw
    calc 30 * A.S.a m * ((A.levels.clock.J m : ℝ) + 5) = A.S.a m * (30 * ((A.levels.clock.J m : ℝ) + 5)) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left this (A.S.a_pos m).le
  have h6 : A.S.a j * (grows A.levels m 0 q : ℝ) < A.S.a j * (((A.S.toDepth q p).count.val * w : ℕ) : ℝ) := by
    push_cast
    rw [← mul_assoc, h3]
    have h7 : A.S.a m * ((0:ℕ):ℝ) = 0 := by push_cast; ring
    linarith
  exact_mod_cast lt_of_mul_lt_mul_left h6 h4.le

/-- **The conditional expectation of a function of the window reads only the quarter, at a distance of more than `v` from the cuts.** -/
theorem region_win (q : m ≤ j) {w v : ℕ} (hw : 30 * (A.levels.clock.J m + 5) + v ≤ w) (σ : Bool × Bool) :
    region A p q (win (A.S.side m p) w σ) ⊆ win (A.S.side j p) (v+1) σ := by
  intro y hy
  obtain ⟨x, ⟨⟨a, b⟩, c, d⟩, z, hz, hzy⟩ := region_window A p q _ y hy
  have hr : grows A.levels m 0 q + v < (A.S.toDepth q p).count.val * w := by
    have h1 := grows_lt A p q (w := w - v) (by omega)
    have h2 : 1 ≤ (A.S.toDepth q p).count.val := (A.S.toDepth q p).count.pos
    calc grows A.levels m 0 q + v < (A.S.toDepth q p).count.val * (w - v) + v := by omega
      _ ≤ (A.S.toDepth q p).count.val * (w - v) + (A.S.toDepth q p).count.val * v :=
          Nat.add_le_add_left (Nat.le_mul_of_pos_left v h2) _
      _ = (A.S.toDepth q p).count.val * w := by rw [← Nat.mul_add, Nat.sub_add_cancel (by omega)]
  set r := grows A.levels m 0 q
  set D := (A.S.toDepth q p).count.val with hD
  have hs : (A.S.side j p).val = (A.S.side m p).val * D := (A.S.toDepth q p).exact_size
  obtain ⟨z1, z2⟩ := box_test.mp (show z ∈ box r from hz)
  have hy' : ∀ i, y i = ((z i + D * lift x i : ℤ) : Per (A.S.side j p)) := by
    intro i
    have h1 := congrFun hzy i
    rw [← h1]
    change ((z i : ℤ) : Per (A.S.side j p)) + ((((A.S.toDepth q p).count.val • lift x) i : ℤ) : Per (A.S.side j p)) = _
    rw [Pi.smul_apply, nsmul_eq_mul]; push_cast; rfl
  have hD0 : (0:ℤ) ≤ D := Int.natCast_nonneg D
  have hr' : (r:ℤ) + v + 1 ≤ D * w := by exact_mod_cast hr
  have hs' : ((A.S.side j p).val : ℤ) = (A.S.side m p).val * D := by exact_mod_cast hs
  have key : ∀ (i : Axis) (s : Bool), (w:ℤ) ≤ sgB s * lift x i → 2 * (sgB s * lift x i) + 2 * w ≤ (A.S.side m p).val →
      ((v+1:ℕ):ℤ) ≤ sgB s * lift y i ∧ 2 * (sgB s * lift y i) + 2 * ((v+1:ℕ):ℤ) ≤ (A.S.side j p).val := by
    intro i s h1 h2
    have t1 := mul_le_mul_of_nonneg_left h1 hD0
    have t2 := mul_le_mul_of_nonneg_left h2 hD0
    have z1' := z1 i
    have z2' := z2 i
    have e : lift y i = z i + D * lift x i := by
      refine lift_of (hy' i) ?_ ?_
      · cases s
        · rw [sgB_false] at t1 t2; rw [hs']; linarith
        · rw [sgB_true] at t1 t2; rw [hs']; linarith
      · cases s
        · rw [sgB_false] at t1 t2; rw [hs']; linarith
        · rw [sgB_true] at t1 t2; rw [hs']; linarith
    rw [e, hs']
    cases s
    · rw [sgB_false] at t1 t2 ⊢; push_cast; constructor <;> linarith
    · rw [sgB_true] at t1 t2 ⊢; push_cast; constructor <;> linarith
  exact ⟨key 0 σ.1 a b, key 1 σ.2 c d⟩

/-! ### Four windows -/

theorem interior_pull {w : ℕ} (hw : 1 ≤ w) (σ : Bool × Bool) {φ : Config G n → ℝ} (h : Interior (win n w (false, false)) (cx φ)) :
    Interior (win n w σ) (cx fun V => φ (pull (rf σ) 0 V)) :=
  h.unchanged (rf σ) 0 (rf_maps hw σ)

theorem env_pull (s : Signed) {φ : Config G n → ℝ} (h : Envelope φ) : Envelope fun V : Config G n => φ (pull s 0 V) := by
  obtain ⟨C, hC⟩ := h.cost
  exact ⟨h.meas.comp (continuous_pull s 0).measurable, C, fun V => hC _⟩

/-- The conditional expectation of a function of the first window is a function of the first quarter. -/
theorem bk_win (q : m ≤ N) {w v : ℕ} (hw : 30 * (A.levels.clock.J m + 5) + v ≤ w) {φ : Config G (A.S.side m p) → ℝ} (h : Envelope φ)
    (hF : Interior (win (A.S.side m p) w (false, false)) (cx φ)) :
    Interior (win (A.S.side N p) (v+1) (false, false)) (cx (bk A N p q φ)) :=
  (bk_interior A N p q h hF).enlarges (region_win A p q hw _)

/-- **Four functions, one in each quarter.** -/
theorem bk_four (q : m ≤ N) {w : ℕ} (hw : 30 * (A.levels.clock.J m + 5) ≤ w) (φ : Bool × Bool → Config G (A.S.side m p) → ℝ)
    (h : ∀ σ, Envelope (φ σ)) (hF : ∀ σ, Interior (win (A.S.side m p) w (false, false)) (cx (φ σ))) (U : Config G (A.S.side N p)) :
    bk A N p q (fun V => ∏ σ, φ σ (pull (rf σ) 0 V)) U = ∏ σ, bk A N p q (φ σ) (pull (rf σ) 0 U) := by
  have hw1 : 1 ≤ w := by omega
  rw [bk_prod A N p q Finset.univ (fun σ => win (A.S.side m p) w σ) (fun σ V => φ σ (pull (rf σ) 0 V)) (fun σ => env_pull (rf σ) (h σ))
    (fun σ _ => interior_pull hw1 σ (hF σ)) (fun j h1 _ σ _ σ' _ hne =>
      (win_disjoint le_rfl hne).mono (region_win A p h1 (v := 0) hw σ) (region_win A p h1 (v := 0) hw σ')) U]
  exact Finset.prod_congr rfl fun σ _ => bk_pull A N p q (rf σ) (h σ) U
end YM.Bridge
#print axioms YM.Bridge.region_win
#print axioms YM.Bridge.bk_four
