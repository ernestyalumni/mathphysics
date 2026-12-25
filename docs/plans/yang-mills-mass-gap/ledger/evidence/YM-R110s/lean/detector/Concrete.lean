import VortexCost
import Sixteen
/-!
# YM-R110sd, Section 4: a concrete window

`o = w + q` is the first coordinate of the inner window, the core of the vortex starts at `(o, o)` and has the sides `a`.  The line of signs
goes up from the plaquette at `(o + a, o + a - 1)`.

* `gam`: the part of the line in the window outside its inner part; `gam_mem`: which links these are;
* `chain_gam`: it is connected through the directions 1, 2, 3;
* **`frame_of`**: the structure `Frame`, if the inequality between numbers of `below_of` holds.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs MeasureTheory Set Function
open YM.Flats (std)
open scoped BigOperators Classical

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side} {w q a : ℕ}

/-- The numbers of the window: the core with one more site on each side fits into the inner window. -/
structure Fit (n : Side) (w q a : ℕ) : Prop where
  w1 : 1 ≤ w
  q1 : 1 ≤ q
  a1 : 1 ≤ a
  fit : 2 * (w + q + a + 1) + 2 * (w + q) ≤ n.val

/-- The column of the line. -/
def cA (n : Side) (w q a : ℕ) : Per n := ((w + q + a : ℕ) : Per n)
/-- The row of the plaquette at the end of the line. -/
def cB (n : Side) (w q a : ℕ) : Per n := ((w + q + a - 1 : ℕ) : Per n)

theorem Fit.valA (h : Fit n w q a) : (cA n w q a).val = w + q + a := by
  unfold cA; exact ZMod.val_natCast_of_lt (by have := h.fit; omega)
theorem Fit.valB (h : Fit n w q a) : (cB n w q a).val = w + q + a - 1 := by
  unfold cB; exact ZMod.val_natCast_of_lt (by have := h.fit; omega)

/-- The line in the window outside the inner window. -/
def gam (n : Side) (w q a : ℕ) : Finset (Edge (Site n)) :=
  Finset.univ.filter fun e => inL (quad n w) e ∧ ¬ inL (quad n (w + q)) e ∧ lam (cA n w q a) (cB n w q a) e = 1

theorem lam_iff (h : Fit n w q a) {e : Edge (Site n)} (he : inL (quad n w) e) :
    lam (cA n w q a) (cB n w q a) e = 1 ↔ e.2 = 0 ∧ (e.1 0).val = w + q + a ∧ w + q + a ≤ (e.1 1).val := by
  have hA := h.valA
  have hB := h.valB
  have ha := h.a1
  have z1 : (0 : ZMod 2) ≠ 1 := by decide
  unfold lam
  by_cases h0 : e.2 = 0
  · rw [if_pos h0]
    unfold dl jump
    rw [sub_zero, sub_zero, hB]
    by_cases h1 : e.1 0 = cA n w q a
    · rw [if_pos h1, one_mul, h1, hA]
      by_cases h2 : w + q + a - 1 < (e.1 1).val
      · rw [if_pos h2]; exact ⟨fun _ => ⟨h0, rfl, by omega⟩, fun _ => rfl⟩
      · rw [if_neg h2]; exact ⟨fun h3 => absurd h3 z1, fun h3 => absurd h3.2.2 (by omega)⟩
    · rw [if_neg h1, zero_mul]
      exact ⟨fun h3 => absurd h3 z1, fun h3 => absurd (ZMod.val_injective _ (h3.2.1.trans hA.symm)) h1⟩
  · rw [if_neg h0]
    refine ⟨fun h3 => ?_, fun h3 => absurd h3.1 h0⟩
    split_ifs at h3 with h1
    · have h4 : dl (e.1 1) (-1) = 0 := if_neg (quad_edge h.w1 he.1).2
      rw [h4, zero_mul] at h3
      exact absurd h3 z1
    · exact absurd h3 z1

/-- The sites from which the line goes in the direction 0. -/
def OnL (n : Side) (w q a : ℕ) (x : Site n) : Prop :=
  (x 0).val = w + q + a ∧ n.val < 2 * (x 1).val + 2 * (w + q) ∧ 2 * (x 1).val + 2 * w ≤ n.val

theorem next_val (h : Fit n w q a) {x : Site n} (hx : (x 0).val = w + q + a) : ((x + step 0 : Site n) 0).val = w + q + a + 1 := by
  have hf := h.fit
  rw [step_same]
  have := val_step (x := x 0) (a := 0) (by rw [sub_zero]; omega)
  rw [sub_zero, sub_zero] at this
  omega

theorem quad_iff {w : ℕ} (x : Site n) : x ∈ quad n w ↔ (w ≤ (x 0).val ∧ 2 * (x 0).val + 2 * w ≤ n.val) ∧ w ≤ (x 1).val ∧ 2 * (x 1).val + 2 * w ≤ n.val :=
  Iff.rfl

/-- A link in the direction 0 lies in the window of width `w'`. -/
theorem inL_iff (h : Fit n w q a) {w' : ℕ} {x : Site n} (hx : (x 0).val = w + q + a) :
    inL (quad n w') (x, (0 : Axis)) ↔ (w' ≤ w + q + a ∧ 2 * (w + q + a + 1) + 2 * w' ≤ n.val) ∧ w' ≤ (x 1).val ∧ 2 * (x 1).val + 2 * w' ≤ n.val := by
  have s1 : ((x + step 0 : Site n) 1) = x 1 := step_other x (by decide)
  have h3 := next_val h hx
  change (x ∈ quad n w' ∧ (x + step 0 : Site n) ∈ quad n w') ↔ _
  rw [quad_iff, quad_iff, s1, h3, hx]
  omega

theorem gam_mem (h : Fit n w q a) (x : Site n) : (x, (0 : Axis)) ∈ gam n w q a ↔ OnL n w q a x := by
  have hf := h.fit
  have hq := h.q1
  unfold gam
  rw [Finset.mem_filter]
  constructor
  · rintro ⟨_, hX, hY, hl⟩
    obtain ⟨_, h1, h2⟩ := (lam_iff h hX).1 hl
    change (x 0).val = w + q + a at h1
    change w + q + a ≤ (x 1).val at h2
    rw [inL_iff h h1] at hX hY
    exact ⟨h1, by omega, by omega⟩
  · rintro ⟨h1, h2, h3⟩
    have hX : inL (quad n w) (x, (0 : Axis)) := by rw [inL_iff h h1]; omega
    refine ⟨Finset.mem_univ _, hX, ?_, (lam_iff h hX).2 ⟨rfl, h1, ?_⟩⟩
    · rw [inL_iff h h1]; omega
    · change w + q + a ≤ (x 1).val; omega

theorem gam_dir (h : Fit n w q a) {e : Edge (Site n)} (he : e ∈ gam n w q a) : e.2 = 0 := by
  unfold gam at he
  obtain ⟨_, hX, _, hl⟩ := Finset.mem_filter.1 he
  exact ((lam_iff h hX).1 hl).1

theorem line_gam (h : Fit n w q a) : Line (quad n w) (quad n (w + q)) (gam n w q a) (cA n w q a) (cB n w q a) where
  edge := fun _ hx => quad_edge h.w1 hx
  gam := fun e => by unfold gam; simp

/-! ### The line is connected -/

theorem walk_same (x : Site n) (k : Axis) (m : ℕ) : (x + m • step k : Site n) k = x k + (m : Per n) := by simp [step]
theorem walk_other (x : Site n) {j k : Axis} (h : j ≠ k) (m : ℕ) : (x + m • step k : Site n) j = x j := by simp [step, Pi.single_eq_of_ne h]

/-- The base point. -/
def base (n : Side) (w q a : ℕ) : Site n := fun i => if i = 0 then ((w + q + a : ℕ) : Per n) else if i = 1 then ((n.val / 2 - w : ℕ) : Per n) else 0

theorem base_on (h : Fit n w q a) : OnL n w q a (base n w q a) := by
  have hf := h.fit
  have hq := h.q1
  have hn := n.pos
  have e0 : (base n w q a 0).val = w + q + a := by
    change ((w + q + a : ℕ) : Per n).val = _; exact ZMod.val_natCast_of_lt (by omega)
  have e1 : (base n w q a 1).val = n.val / 2 - w := by
    change ((n.val / 2 - w : ℕ) : Per n).val = _; exact ZMod.val_natCast_of_lt (by omega)
  unfold OnL
  rw [e0, e1]
  omega

theorem walk_const {α : Type*} {G : Site n → α} {j : Axis} (hG : ∀ x : Site n, OnL n w q a x → OnL n w q a (x + step j) → G (x + step j) = G x) (x : Site n) :
    ∀ m : ℕ, (∀ i ≤ m, OnL n w q a (x + i • step j)) → G (x + m • step j) = G x := by
  intro m
  induction m with
  | zero => intro _; rw [zero_smul, add_zero]
  | succ m ih =>
    intro hm
    have e : (x + (m + 1) • step j : Site n) = x + m • step j + step j := by rw [succ_nsmul, add_assoc]
    rw [e, hG _ (hm m (Nat.le_succ m)) (e ▸ hm (m + 1) le_rfl)]
    exact ih fun i hi => hm i (hi.trans (Nat.le_succ m))

theorem on_const {α : Type*} (h : Fit n w q a) {G : Site n → α}
    (hG : ∀ (x : Site n) (j : Axis), 0 < j → OnL n w q a x → OnL n w q a (x + step j) → G (x + step j) = G x) {x : Site n} (hx : OnL n w q a x) :
    G x = G (base n w q a) := by
  have hf := h.fit
  have hn := n.pos
  obtain ⟨h0, h1, h2⟩ := hx
  -- up along the direction 1
  obtain ⟨m1, hm1⟩ : ∃ m1, m1 = n.val / 2 - w - (x 1).val := ⟨_, rfl⟩
  have s1 : ∀ i ≤ m1, OnL n w q a (x + i • step 1) := by
    intro i hi
    have e0 : (x + i • step 1 : Site n) 0 = x 0 := walk_other x (by decide) i
    have e1 : ((x + i • step 1 : Site n) 1).val = (x 1).val + i := by
      rw [walk_same]
      have hi' : (i : Per n).val = i := ZMod.val_natCast_of_lt (by omega)
      rw [ZMod.val_add_of_lt (by rw [hi']; omega), hi']
    unfold OnL; rw [e0, e1]; omega
  have g1 := walk_const (fun y => hG y 1 (by decide)) x m1 s1
  obtain ⟨y, hy⟩ : ∃ y : Site n, y = x + m1 • step 1 := ⟨_, rfl⟩
  have hy' : OnL n w q a y := hy ▸ s1 m1 le_rfl
  rw [← hy] at g1
  have s2 : ∀ (z : Site n) (j : Axis), 2 ≤ j → OnL n w q a z → ∀ i : ℕ, OnL n w q a (z + i • step j) := by
    intro z j hj hz i
    have e0 : (z + i • step j : Site n) 0 = z 0 := walk_other z (by rintro rfl; exact absurd hj (by decide)) i
    have e1 : (z + i • step j : Site n) 1 = z 1 := walk_other z (by rintro rfl; exact absurd hj (by decide)) i
    unfold OnL; rw [e0, e1]; exact hz
  have g2 := walk_const (fun z => hG z 2 (by decide)) y (0 - y 2).val fun i _ => s2 y 2 le_rfl hy' i
  obtain ⟨z, hz⟩ : ∃ z : Site n, z = y + (0 - y 2).val • step 2 := ⟨_, rfl⟩
  have hz' : OnL n w q a z := hz ▸ s2 y 2 le_rfl hy' _
  rw [← hz] at g2
  have g3 := walk_const (fun z => hG z 3 (by decide)) z (0 - z 3).val fun i _ => s2 z 3 (by decide) hz' i
  rw [← g1, ← g2, ← g3]
  congr 1
  have hcast : ∀ b : Per n, ((b.val : ℕ) : Per n) = b := fun b => ZMod.natCast_zmod_val b
  have hx0 : x 0 = ((w + q + a : ℕ) : Per n) := by rw [← hcast (x 0), h0]
  have hx1 : x 1 + (m1 : Per n) = ((n.val / 2 - w : ℕ) : Per n) := by
    rw [← hcast (x 1), ← Nat.cast_add]; congr 1; omega
  funext i
  have ax : ∀ i : Axis, i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 := by decide
  unfold base
  rcases ax i with rfl | rfl | rfl | rfl
  · rw [walk_other z (by decide), hz, walk_other y (by decide), hy, walk_other x (by decide), if_pos rfl]; exact hx0
  · rw [walk_other z (by decide), hz, walk_other y (by decide), hy, walk_same, if_neg (by decide), if_pos rfl]; exact hx1
  · rw [walk_other z (by decide), hz, walk_same, if_neg (by decide), if_neg (by decide), hcast]; ring
  · rw [walk_same, if_neg (by decide), if_neg (by decide), hcast]; ring

/-- **The line is connected.** -/
theorem chain_gam (h : Fit n w q a) : Chain (C := C) (quad n w) (quad n (w + q)) (gam n w q a) where
  dir := fun _ he => gam_dir h he
  inX := fun e he => (Finset.mem_filter.1 he).2.1
  out := by
    rintro ⟨x, i⟩ he
    have hi : i = 0 := gam_dir h he
    subst hi
    obtain ⟨h1, h2, _⟩ := (gam_mem h x).1 he
    have s1 : ((x + step 0 : Site n) 1) = x 1 := step_other x (by decide)
    constructor
    · intro hh
      change x ∈ quad n (w + q) at hh
      rw [quad_iff] at hh; omega
    · intro hh
      change (x + step 0 : Site n) ∈ quad n (w + q) at hh
      rw [quad_iff, s1] at hh; omega
  conn := by
    intro F hF
    let G : Site n → Option C := fun x => if hh : (x, (0 : Axis)) ∈ gam n w q a then some (F ⟨_, hh⟩) else none
    have hG : ∀ (x : Site n) (j : Axis), 0 < j → OnL n w q a x → OnL n w q a (x + step j) → G (x + step j) = G x := by
      intro x j hj h1 h2
      have m1 := (gam_mem h x).2 h1
      have m2 := (gam_mem h (x + step j)).2 h2
      show (if hh : (x + step j, (0 : Axis)) ∈ gam n w q a then some (F ⟨_, hh⟩) else none) = (if hh : (x, (0 : Axis)) ∈ gam n w q a then some (F ⟨_, hh⟩) else none)
      rw [dif_pos m1, dif_pos m2, hF x j hj m1 m2]
    have mb := (gam_mem h (base n w q a)).2 (base_on h)
    refine ⟨F ⟨_, mb⟩, funext ?_⟩
    rintro ⟨⟨x, i⟩, he⟩
    have hi : i = 0 := gam_dir h he
    subst hi
    have h3 := on_const h hG ((gam_mem h x).1 he)
    change (if hh : (x, (0 : Axis)) ∈ gam n w q a then some (F ⟨_, hh⟩) else none) =
      (if hh : (base n w q a, (0 : Axis)) ∈ gam n w q a then some (F ⟨_, hh⟩) else none) at h3
    rw [dif_pos he, dif_pos mb] at h3
    exact Option.some_injective _ h3

theorem gam_nonempty (h : Fit n w q a) : Nonempty (gam n w q a) := ⟨⟨_, (gam_mem h (base n w q a)).2 (base_on h)⟩⟩

/-! ### The frame -/

variable {R : PathData (pairGroup C)} {cl : Clip} {p : BudgetPoint} {σ A Λ β c ts : ℝ} {r : ℕ}

/-- **The window with all its properties.** -/
theorem frame_of (h : Fit n w q a) (hR : Weak R σ A Λ) (hm : R.metric_zero cl) (hβ : 0 ≤ β) (hr : 2 ≤ p.threshold * Real.exp (r / cl.relaxation))
    (hq : 2 * (r + 8) ≤ q) {Rv ρ τ : ℝ} (hc : Core n (w + q) a (w + q) a Rv ρ τ) (hthr : ts ≤ p.threshold)
    (hfar : Fintype.card C * (p.threshold ^ 2 + ts ^ 2) < 4)
    (hts : Real.sqrt (Fintype.card C) * ts ≤ τ) (ts0 : 0 ≤ ts) {s ε m δ T q₀ K₂ K₃ : ℝ} (s0 : 0 ≤ s) (hε : Real.sqrt (Fintype.card C) * s ≤ ε)
    (hK2 : CV Rv * (ρ ^ 2 + τ) + 4 * ε ≤ K₂) (hK3 : CV Rv * (ρ ^ 3 + τ) + 4 * ε ≤ K₃) (hK : CV Rv * (ρ ^ 2 + τ) ≤ 2)
    (T0 : 0 ≤ T) (hT : T ≤ p.threshold) (h1 : (τ + 4 * ε) ^ 2 + K₂ ^ 2 / Fintype.card C ≤ T ^ 2)
    (m0 : 0 ≤ m) (h2 : K₂ ^ 2 / Fintype.card C ≤ m ^ 2) (d0 : 0 ≤ δ) (h3 : (τ + 4 * ε) ^ 2 + K₃ ^ 2 / Fintype.card C ≤ δ ^ 2)
    (A0 : 0 ≤ A) (Λ0 : 0 ≤ Λ) (q0 : 0 ≤ q₀) (hq₀ : q₀ ≤ (nu C).real (bal C s)) (c0 : 0 ≤ c)
    (hcost : c * Real.exp (Fintype.card (Site n) * restCost A Λ β ts) ≤
      q₀ ^ Fintype.card (Edge (Site n)) * Real.exp (-(Fintype.card (Site n) * siteCost σ A Λ β r m δ T))) :
    Frame R cl p σ A Λ β r w q (gam n w q a) (cA n w q a) (cB n w q a) c ts where
  weak := hR
  range := hr
  one := h.w1
  margin := hq
  size := by have := h.fit; omega
  core := by
    intro z h0 h1
    have hf := h.fit
    have ha := h.a1
    have hA := h.valA
    have hB := h.valB
    rw [← h0] at hA
    rw [← h1] at hB
    exact ⟨⟨by omega, by omega⟩, by omega, by omega⟩
  line := line_gam h
  pos := c0
  thr := hthr
  const := const_of_chain (chain_gam h) hfar
  below := by
    refine below_of hR hm hβ hr hq h.w1 hc (fun x hx => ?_) (fun e he hY => ?_) hts ts0 s0 hε hK2 hK3 hK T0 hT h1 m0 h2 d0 h3 A0 Λ0 q0 hq₀ c0 hcost
    · obtain ⟨b1, b2, b3, b4⟩ := hx
      have hf := h.fit
      exact ⟨⟨by omega, by omega⟩, by omega, by omega⟩
    · rw [← lam_iff h he]
      unfold gam
      rw [Finset.mem_filter]
      exact ⟨fun h' => h'.2.2.2, fun h' => ⟨Finset.mem_univ _, he, hY, h'⟩⟩
end YMR110sd
#print axioms YMR110sd.chain_gam
#print axioms YMR110sd.frame_of
