import BridgeFields
/-!
# YM-R110yb, part 2: the flipped stacks as a change of the flux

After the reflection `σ` the stack of the detector sits at the place `(plS σ.1, plS σ.2)`, with `plS = 1` or `-2`.  The change of
variables `U ↦ cen (zet σ) U` moves the flipped plaquettes from there to the corner `(-1, -1)`, that is, it changes the class of the
copy.  The links that it touches do not lie in the quarters at a distance of at least 2 from the cuts.

* `action_flip`: one flip and the action;  `flips`: any set of flips under the integral;
* **`sector_four`**: the integral over the box of the detector with four functions, one in each quarter, and with the flipped stacks of
  the copies `a σ`, `σ ∈ T`, is the integral over the sector whose fluxes are in the copies that occur an odd number of times in `a`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Sectors
open YM.Sheets (Q cen cen_zero cen_add cen_comm cen_inv a0_cen sg sg_zero sg_one)
open YM.Flats (std)
open YM.Pairs (Lab pairGroup comp Phi KK Conf cls pat)
open YMR110x (a0 Box Field plaq sign action links sd pt six sign_01 sign_23 sign_other a0_inv a0_conj)
open YMR110x.Det (FK FI cw sl stackAt plaq_at)
open scoped BigOperators

variable {n : Side} {K : ℕ}

theorem two2 (a : ZMod 2) : a + a = 0 := by revert a; decide

/-! ### The place of the stack -/

/-- The place of the stack after the reflection. -/
def plS (s : Bool) : Per n := if s then -2 else 1

/-- The plaquettes of the stack in the reflected field. -/
theorem mir_stack (σ : Bool × Bool) (U : Field (LS n)) (c : Per n × Per n) :
    a0 (plaq (mir σ U) (pt (1 : Per n) (sl (1 : Per n) c)) 0 1) = a0 (plaq U (pt (plS σ.1 : Per n) (sl (plS σ.2 : Per n) c)) 0 1) := by
  have f1 : -(1 : Per n) - 1 = -2 := by ring
  have f2 : -((1 : Per n) + 1) = -2 := by ring
  have f3 : (-2 : Per n) + 1 = -1 := by ring
  have g1 : ∀ x w z y : Q, a0 (x⁻¹ * y * (z⁻¹)⁻¹ * w⁻¹) = a0 (x * w * z⁻¹ * y⁻¹) := fun x w z y => by
    rw [← a0_inv (x * w * z⁻¹ * y⁻¹), ← a0_conj x⁻¹ (x * w * z⁻¹ * y⁻¹)⁻¹]
    congr 1; group
  have g2 : ∀ x w z y : Q, a0 (z * w⁻¹ * x⁻¹ * (y⁻¹)⁻¹) = a0 (x * w * z⁻¹ * y⁻¹) := fun x w z y => by
    rw [← a0_inv (x * w * z⁻¹ * y⁻¹), ← a0_conj y⁻¹ (x * w * z⁻¹ * y⁻¹)⁻¹]
    congr 1; group
  have g3 : ∀ x w z y : Q, a0 (z⁻¹ * y⁻¹ * (x⁻¹)⁻¹ * (w⁻¹)⁻¹) = a0 (x * w * z⁻¹ * y⁻¹) := fun x w z y => by
    rw [← a0_conj (y * z)⁻¹ (x * w * z⁻¹ * y⁻¹)]
    congr 1; group
  rw [plaq_at, plaq_at, mir_0, mir_1, mir_0, mir_1]
  rcases σ with ⟨s, t⟩
  cases s <;> cases t
  · rfl
  · simp only [plS, sgn, Bool.false_eq_true, ↓reduceIte, f1, f2, f3]; exact g2 _ _ _ _
  · simp only [plS, sgn, Bool.false_eq_true, ↓reduceIte, f1, f2, f3]; exact g1 _ _ _ _
  · simp only [plS, sgn, ↓reduceIte, f1, f2, f3]; exact g3 _ _ _ _

/-! ### The signs of the links -/

theorem num_eq (hn : 4 ≤ n.val) {a b : ℤ} (h : ((a : ℤ) : Per n) = ((b : ℤ) : Per n)) (h1 : |b - a| < 4) : a = b := by
  have h2 := (ZMod.intCast_eq_intCast_iff_dvd_sub a b n.val).1 h
  have h3 := Int.eq_zero_of_abs_lt_dvd h2 (lt_of_lt_of_le h1 (by exact_mod_cast hn))
  omega

theorem ne_10 (hn : 4 ≤ n.val) : (1 : Per n) ≠ 0 := fun h =>
  absurd (num_eq hn (a := 1) (b := 0) (by push_cast; exact h) (by norm_num)) (by norm_num)
theorem ne_1n (hn : 4 ≤ n.val) : (1 : Per n) ≠ -1 := fun h =>
  absurd (num_eq hn (a := 1) (b := -1) (by push_cast; exact h) (by norm_num)) (by norm_num)
theorem ne_0n (hn : 4 ≤ n.val) : (0 : Per n) ≠ -1 := fun h =>
  absurd (num_eq hn (a := 0) (b := -1) (by push_cast; exact h) (by norm_num)) (by norm_num)
theorem ne_21 (hn : 4 ≤ n.val) : (-2 : Per n) ≠ -1 := fun h =>
  absurd (num_eq hn (a := -2) (b := -1) (by push_cast; exact h) (by norm_num)) (by norm_num)
theorem ne_12 (hn : 4 ≤ n.val) : (1 : Per n) ≠ -2 := fun h =>
  absurd (num_eq hn (a := 1) (b := -2) (by push_cast; exact h) (by norm_num)) (by norm_num)

theorem plS_ne (hn : 4 ≤ n.val) (s : Bool) : (plS s : Per n) ≠ -1 := by
  cases s
  · exact ne_1n hn
  · exact ne_21 hn

theorem plS_inj (hn : 4 ≤ n.val) {s t : Bool} (h : (plS s : Per n) = plS t) : s = t := by
  cases s <;> cases t
  · rfl
  · exact absurd h (ne_12 hn)
  · exact absurd h.symm (ne_12 hn)
  · rfl

/-- The signs along an axis. -/
def eta (s : Bool) (x : Per n) : ZMod 2 := if s then (if x = -1 then 1 else 0) else (if x = 0 ∨ x = 1 then 1 else 0)

theorem eta_step (hn : 4 ≤ n.val) (s : Bool) (x : Per n) :
    eta s x + eta s (x + 1) = (if x = plS s then 1 else 0) + if x = -1 then 1 else 0 := by
  have h11 : (1 : ZMod 2) + 1 = 0 := by decide
  cases s
  · change (if x = 0 ∨ x = 1 then (1 : ZMod 2) else 0) + (if x + 1 = 0 ∨ x + 1 = 1 then 1 else 0) =
      (if x = 1 then 1 else 0) + if x = -1 then 1 else 0
    have e1 : x + 1 = 0 ↔ x = -1 := eq_neg_iff_add_eq_zero.symm
    have e2 : x + 1 = 1 ↔ x = 0 := ⟨fun h => by linear_combination h, fun h => by rw [h, zero_add]⟩
    rw [if_congr (or_congr e1 e2) rfl rfl]
    by_cases h0 : x = 0
    · have h1 : x ≠ 1 := fun h => ne_10 hn (h.symm.trans h0)
      have h2 : x ≠ -1 := fun h => ne_0n hn (h0.symm.trans h)
      rw [if_pos (Or.inl h0), if_pos (Or.inr h0), if_neg h1, if_neg h2, h11, add_zero]
    · by_cases h1 : x = 1
      · have h2 : x ≠ -1 := fun h => ne_1n hn (h1.symm.trans h)
        rw [if_pos (Or.inr h1), if_neg (not_or.2 ⟨h2, h0⟩), if_pos h1, if_neg h2]
      · rw [if_neg (not_or.2 ⟨h0, h1⟩), if_neg h1]
        by_cases h2 : x = -1
        · rw [if_pos (Or.inl h2), if_pos h2]
        · rw [if_neg (not_or.2 ⟨h2, h0⟩), if_neg h2]
  · change (if x = -1 then (1 : ZMod 2) else 0) + (if x + 1 = -1 then 1 else 0) = (if x = -2 then 1 else 0) + if x = -1 then 1 else 0
    have e1 : x + 1 = -1 ↔ x = -2 := ⟨fun h => by linear_combination h, fun h => by rw [h]; ring⟩
    rw [if_congr e1 rfl rfl, add_comm]

/-- The signs of the links: two lines that end at the corner. -/
def zc (σ : Bool × Bool) (i : Fin 4) (a b : Per n) : ZMod 2 :=
  if i = 0 then (if a = -1 then eta σ.2 b else 0) else if i = 1 then (if b = plS σ.2 then eta σ.1 a else 0) else 0

def zet (σ : Bool × Bool) (q : Box (LS n) × Fin 4) : ZMod 2 := zc σ q.2 (q.1 0) (q.1 1)

/-- The coordinates 0 and 1 of a site of the box. -/
def c0 (x : Box (LS n)) : Per n := x 0
def c1 (x : Box (LS n)) : Per n := x 1

theorem sign_c (b : Bool) (x : Box (LS n)) : sign b x 0 1 = if b = true ∧ c0 x = -1 ∧ c1 x = -1 then -1 else 1 := sign_01 b x

/-- The field with changed signs. -/
def tw (ζ : Box (LS n) × Fin 4 → ZMod 2) (U : Field (LS n)) : Field (LS n) := fun q => cen (ζ q) * U q

theorem plaq_tw (ζ : Box (LS n) × Fin 4 → ZMod 2) (U : Field (LS n)) (x : Box (LS n)) (i j : Fin 4) : plaq (tw ζ U) x i j =
    cen (ζ (x, i) + ζ (x + YMR110x.e i, j) + ζ (x + YMR110x.e j, i) + ζ (x, j)) * plaq U x i j := by
  have k : ∀ (a b c d : ZMod 2) (u v w z : Q), cen a * u * (cen b * v) * (cen c * w)⁻¹ * (cen d * z)⁻¹ =
      cen (a + b + c + d) * (u * v * w⁻¹ * z⁻¹) := by
    intro a b c d u v w z
    have hc : ∀ (a : ZMod 2) (u : Q), u * cen a = cen a * u := fun a u => (cen_comm a u).symm
    rw [cen_add, cen_add, cen_add, mul_inv_rev, mul_inv_rev, cen_inv, cen_inv]
    calc cen a * u * (cen b * v) * (w⁻¹ * cen c) * (z⁻¹ * cen d) = cen a * (u * cen b) * v * (w⁻¹ * cen c) * (z⁻¹ * cen d) := by
          simp only [mul_assoc]
      _ = cen a * (cen b * u) * v * (cen c * w⁻¹) * (cen d * z⁻¹) := by rw [hc b u, hc c w⁻¹, hc d z⁻¹]
      _ = cen a * cen b * ((u * v) * cen c) * w⁻¹ * (cen d * z⁻¹) := by simp only [mul_assoc]
      _ = cen a * cen b * (cen c * (u * v)) * w⁻¹ * (cen d * z⁻¹) := by rw [hc c (u * v)]
      _ = cen a * cen b * cen c * ((u * v * w⁻¹) * cen d) * z⁻¹ := by simp only [mul_assoc]
      _ = cen a * cen b * cen c * (cen d * (u * v * w⁻¹)) * z⁻¹ := by rw [hc d (u * v * w⁻¹)]
      _ = _ := by simp only [mul_assoc]
  exact k _ _ _ _ _ _ _ _

/-- The signs around a plaquette in the plane of the directions 0, 1. -/
theorem zc_sum (hn : 4 ≤ n.val) (σ : Bool × Bool) (a b : Per n) : zc σ 0 a b + zc σ 1 (a + 1) b + zc σ 0 a (b + 1) + zc σ 1 a b =
    (if a = plS σ.1 ∧ b = plS σ.2 then 1 else 0) + if a = -1 ∧ b = -1 then 1 else 0 := by
  have e : zc σ 0 a b + zc σ 1 (a + 1) b + zc σ 0 a (b + 1) + zc σ 1 a b = (if a = -1 then eta σ.2 b else 0) +
      (if b = plS σ.2 then eta σ.1 (a + 1) else 0) + (if a = -1 then eta σ.2 (b + 1) else 0) + if b = plS σ.2 then eta σ.1 a else 0 := rfl
  rw [e]
  have h1 := eta_step hn σ.2 b
  have h2 := eta_step hn σ.1 a
  have h11 : (1 : ZMod 2) + 1 = 0 := by decide
  by_cases pa : a = -1 <;> by_cases pb : b = plS σ.2
  · have r2 : (if a = -1 ∧ b = -1 then (1 : ZMod 2) else 0) = if b = -1 then 1 else 0 := if_congr (and_iff_right pa) rfl rfl
    have r1 : (if a = plS σ.1 ∧ b = plS σ.2 then (1 : ZMod 2) else 0) = if a = plS σ.1 then 1 else 0 := if_congr (and_iff_left pb) rfl rfl
    rw [if_pos pb] at h1
    rw [if_pos pa] at h2
    rw [r1, r2, if_pos pa, if_pos pa, if_pos pb, if_pos pb]
    linear_combination h1 + h2 + h11
  · have r2 : (if a = -1 ∧ b = -1 then (1 : ZMod 2) else 0) = if b = -1 then 1 else 0 := if_congr (and_iff_right pa) rfl rfl
    rw [if_neg pb] at h1
    rw [r2, if_neg (fun h : a = plS σ.1 ∧ b = plS σ.2 => pb h.2), if_pos pa, if_pos pa, if_neg pb, if_neg pb]
    linear_combination h1
  · have r1 : (if a = plS σ.1 ∧ b = plS σ.2 then (1 : ZMod 2) else 0) = if a = plS σ.1 then 1 else 0 := if_congr (and_iff_left pb) rfl rfl
    rw [if_neg pa] at h2
    rw [r1, if_neg (fun h : a = -1 ∧ b = -1 => pa h.1), if_neg pa, if_neg pa, if_pos pb, if_pos pb]
    linear_combination h2
  · rw [if_neg (fun h : a = plS σ.1 ∧ b = plS σ.2 => pb h.2), if_neg (fun h : a = -1 ∧ b = -1 => pa h.1), if_neg pa, if_neg pa,
      if_neg pb, if_neg pb]
    ring

/-- The signs change the plaquettes at the place of the stack and at the corner. -/
theorem dz_01 (hn : 4 ≤ n.val) (σ : Bool × Bool) (x : Box (LS n)) : zet σ (x, 0) + zet σ (x + YMR110x.e 0, 1) +
    zet σ (x + YMR110x.e 1, 0) + zet σ (x, 1) = (if c0 x = plS σ.1 ∧ c1 x = plS σ.2 then 1 else 0) +
      if c0 x = -1 ∧ c1 x = -1 then 1 else 0 := by
  have h := zc_sum hn σ (c0 x) (c1 x)
  have a1 : c0 (x + YMR110x.e 0) = c0 x + 1 := by
    have h1 : (Pi.single 0 1 : Box (LS n)) 0 = 1 := Pi.single_eq_same _ _
    exact congrArg (fun a : Per n => c0 x + a) h1
  have a2 : c1 (x + YMR110x.e 0) = c1 x := by
    have h1 : (Pi.single 0 1 : Box (LS n)) 1 = 0 := Pi.single_eq_of_ne (by decide) _
    exact (congrArg (fun a : Per n => c1 x + a) h1).trans (add_zero _)
  have a3 : c0 (x + YMR110x.e 1) = c0 x := by
    have h1 : (Pi.single 1 1 : Box (LS n)) 0 = 0 := Pi.single_eq_of_ne (by decide) _
    exact (congrArg (fun a : Per n => c0 x + a) h1).trans (add_zero _)
  have a4 : c1 (x + YMR110x.e 1) = c1 x + 1 := by
    have h1 : (Pi.single 1 1 : Box (LS n)) 1 = 1 := Pi.single_eq_same _ _
    exact congrArg (fun a : Per n => c1 x + a) h1
  have e1 : zet σ (x + YMR110x.e 0, 1) = zc σ 1 (c0 x + 1) (c1 x) := congrArg₂ (zc σ 1) a1 a2
  have e2 : zet σ (x + YMR110x.e 1, 0) = zc σ 0 (c0 x) (c1 x + 1) := congrArg₂ (zc σ 0) a3 a4
  rw [e1, e2]
  exact h

/-- The other plaquettes are not changed. -/
theorem dz_else (σ : Bool × Bool) (x : Box (LS n)) (i : Fin 4) {j : Fin 4} (hj : j = 2 ∨ j = 3) : zet σ (x, i) +
    zet σ (x + YMR110x.e i, j) + zet σ (x + YMR110x.e j, i) + zet σ (x, j) = 0 := by
  have h1 : ∀ y : Box (LS n), zet σ (y, j) = 0 := by rcases hj with rfl | rfl <;> intro y <;> rfl
  have h2 : zet σ (x + YMR110x.e j, i) = zet σ (x, i) := by
    have a0 : (x + YMR110x.e j : Box (LS n)) 0 = x 0 := by rcases hj with rfl | rfl <;> exact add_zero (x 0)
    have a1 : (x + YMR110x.e j : Box (LS n)) 1 = x 1 := by rcases hj with rfl | rfl <;> exact add_zero (x 1)
    change zc σ i ((x + YMR110x.e j : Box (LS n)) 0) ((x + YMR110x.e j : Box (LS n)) 1) = zc σ i (x 0) (x 1)
    rw [a0, a1]
  rw [h1, h1, h2, add_zero, add_zero]
  exact two2 _

/-! ### One flip -/

/-- The four coordinates of a site. -/
def quad : Per n × (Per n × (Per n × Per n)) ≃ Box (LS n) where
  toFun p := pt p.1 (sl p.2.1 p.2.2)
  invFun x := (x 0, x 1, (x 2, x 3))
  left_inv _ := rfl
  right_inv x := by funext i; fin_cases i <;> rfl

theorem sum_stack (P R : Per n) (H : Box (LS n) → ℝ) : (∑ c : Per n × Per n, H (pt P (sl R c))) =
    ∑ x : Box (LS n), if c0 x = P ∧ c1 x = R then H x else 0 := by
  symm
  refine ((quad (n := n)).sum_comp fun x => if c0 x = P ∧ c1 x = R then H x else 0).symm.trans ((Fintype.sum_prod_type _).trans ?_)
  have h1 : ∀ a : Per n, (∑ q : Per n × (Per n × Per n), if c0 (quad (a, q)) = P ∧ c1 (quad (a, q)) = R then H (quad (a, q)) else 0) =
      if a = P then ∑ c, H (pt P (sl R c)) else 0 := by
    intro a
    by_cases ha : a = P
    · rw [if_pos ha, Fintype.sum_prod_type, Finset.sum_eq_single R]
      · refine Finset.sum_congr rfl fun c _ => ?_
        rw [if_pos ⟨ha, rfl⟩, ← ha]; rfl
      · intro b _ hb
        exact Finset.sum_eq_zero fun c _ => if_neg fun h => hb h.2
      · intro h; exact absurd (Finset.mem_univ _) h
    · rw [if_neg ha]
      exact Finset.sum_eq_zero fun q _ => if_neg fun h => ha h.1
  exact (Finset.sum_congr rfl fun a _ => h1 a).trans ((Finset.sum_ite_eq' Finset.univ P _).trans (if_pos (Finset.mem_univ P)))

/-- **One flip**: the signs turn the flipped stack into a change of the class. -/
theorem action_flip (hn : 4 ≤ n.val) (σ : Bool × Bool) (b : Bool) (U : Field (LS n)) : action b (tw (zet σ) U) +
    2 * ∑ c : Per n × Per n, a0 (plaq (tw (zet σ) U) (pt (plS σ.1 : Per n) (sl (plS σ.2 : Per n) c)) 0 1) = action (!b) U := by
  have p01 : ∀ x, a0 (plaq (tw (zet σ) U) x 0 1) = sg ((if c0 x = plS σ.1 ∧ c1 x = plS σ.2 then 1 else 0) +
      if c0 x = -1 ∧ c1 x = -1 then 1 else 0) * a0 (plaq U x 0 1) := fun x => by
    rw [plaq_tw, a0_cen, dz_01 hn]
  have pe : ∀ (x : Box (LS n)) (i : Fin 4) {j : Fin 4}, (j = 2 ∨ j = 3) → plaq (tw (zet σ) U) x i j = plaq U x i j := fun x i j hj => by
    rw [plaq_tw, dz_else σ x i hj, cen_zero, one_mul]
  rw [sum_stack (plS σ.1) (plS σ.2) fun x => a0 (plaq (tw (zet σ) U) x 0 1)]
  unfold YMR110x.action
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [six (fun i j => 1 - sign b x i j * a0 (plaq (tw (zet σ) U) x i j)), six (fun i j => 1 - sign (!b) x i j * a0 (plaq U x i j)),
    pe x 0 (Or.inl rfl), pe x 0 (Or.inr rfl), pe x 1 (Or.inl rfl), pe x 1 (Or.inr rfl), pe x 2 (Or.inr rfl), p01, sign_c b x, sign_c (!b) x,
    sign_23, sign_23, sign_other b x (i := 0) (j := 2) (by decide) (by decide), sign_other b x (i := 0) (j := 3) (by decide) (by decide),
    sign_other b x (i := 1) (j := 2) (by decide) (by decide), sign_other b x (i := 1) (j := 3) (by decide) (by decide),
    sign_other (!b) x (i := 0) (j := 2) (by decide) (by decide), sign_other (!b) x (i := 0) (j := 3) (by decide) (by decide),
    sign_other (!b) x (i := 1) (j := 2) (by decide) (by decide), sign_other (!b) x (i := 1) (j := 3) (by decide) (by decide)]
  have key : ∀ g : ℝ, 1 - (if b = true ∧ c0 x = -1 ∧ c1 x = -1 then (-1:ℝ) else 1) * (sg ((if c0 x = plS σ.1 ∧ c1 x = plS σ.2 then 1 else 0) + if c0 x = -1 ∧ c1 x = -1 then 1 else 0) * g) +
      2 * (if c0 x = plS σ.1 ∧ c1 x = plS σ.2 then sg ((if c0 x = plS σ.1 ∧ c1 x = plS σ.2 then 1
        else 0) + if c0 x = -1 ∧ c1 x = -1 then 1 else 0) * g else 0) =
      1 - (if (!b) = true ∧ c0 x = -1 ∧ c1 x = -1 then (-1:ℝ) else 1) * g := by
    intro g
    by_cases co : c0 x = -1 ∧ c1 x = -1
    · have st : ¬(c0 x = plS σ.1 ∧ c1 x = plS σ.2) := fun h => plS_ne hn σ.1 (h.1.symm.trans co.1)
      rw [if_neg st, if_neg st, if_pos co, zero_add, sg_one]
      cases b
      · rw [if_neg (fun h : false = true ∧ c0 x = -1 ∧ c1 x = -1 => Bool.false_ne_true h.1), if_pos ⟨rfl, co⟩]; ring
      · rw [if_pos ⟨rfl, co⟩, if_neg (fun h : (!true) = true ∧ c0 x = -1 ∧ c1 x = -1 => Bool.false_ne_true h.1)]; ring
    · have s1 : (if b = true ∧ c0 x = -1 ∧ c1 x = -1 then (-1:ℝ) else 1) = 1 := if_neg fun h => co h.2
      have s2 : (if (!b) = true ∧ c0 x = -1 ∧ c1 x = -1 then (-1:ℝ) else 1) = 1 := if_neg fun h => co h.2
      rw [s1, s2, if_neg co, add_zero]
      by_cases st : c0 x = plS σ.1 ∧ c1 x = plS σ.2
      · rw [if_pos st, if_pos st, sg_one]; ring
      · rw [if_neg st, if_neg st, sg_zero]; ring
  linear_combination key (a0 (plaq U x 0 1))

/-! ### All flips under the integral -/

/-- The flipped stack in copy `k` at the place that belongs to the reflection `σ`. -/
def stk (β : ℝ) (σ : Bool × Bool) (k : Fin K) (U : FK K (LS n)) : ℝ :=
  Real.exp (-(2*β) * ∑ c : Per n × Per n, a0 (plaq (U k) (pt (plS σ.1 : Per n) (sl (plS σ.2 : Per n) c)) 0 1))

theorem stack_mir (β : ℝ) (σ : Bool × Bool) (k : Fin K) (U : FK K (LS n)) :
    stackAt (l := n.val) β 1 1 k (cw (mir σ) U) = stk β σ k U := by
  unfold YMR110x.Det.stackAt stk
  have h : ∀ c : Per n × Per n, a0 (plaq (cw (mir σ) U k) (pt ((1 : ℕ) : Per n) (sl ((1 : ℕ) : Per n) c)) 0 1) =
      a0 (plaq (U k) (pt (plS σ.1 : Per n) (sl (plS σ.2 : Per n) c)) 0 1) := fun c => by
    rw [Nat.cast_one]; exact mir_stack σ (U k) c
  rw [Finset.sum_congr rfl fun c _ => h c]

/-- The signs in copy `k`. -/
def gz (σ : Bool × Bool) (k : Fin K) : FK K (LS n) := fun j => if j = k then (fun q => cen (zet σ q)) else 1

theorem gz_same (σ : Bool × Bool) (k : Fin K) (U : FK K (LS n)) : (gz σ k * U : FK K (LS n)) k = tw (zet σ) (U k) := by
  change (if k = k then (fun q => cen (zet σ q)) else (1 : Field (LS n))) * U k = _
  rw [if_pos rfl]; rfl

theorem gz_ne (σ : Bool × Bool) {j k : Fin K} (h : j ≠ k) (U : FK K (LS n)) : (gz σ k * U : FK K (LS n)) j = U j := by
  change (if j = k then (fun q => cen (zet σ q)) else (1 : Field (LS n))) * U j = _
  rw [if_neg h, one_mul]

theorem stk_gz (hn : 4 ≤ n.val) (β : ℝ) {σ σ' : Bool × Bool} (h : σ' ≠ σ) (k j : Fin K) (U : FK K (LS n)) :
    stk β σ' j (gz σ k * U) = stk β σ' j U := by
  by_cases hj : j = k
  · subst hj
    unfold stk
    rw [gz_same]
    have h1 : ∀ c : Per n × Per n, a0 (plaq (tw (zet σ) (U j)) (pt (plS σ'.1 : Per n) (sl (plS σ'.2 : Per n) c)) 0 1) =
        a0 (plaq (U j) (pt (plS σ'.1 : Per n) (sl (plS σ'.2 : Per n) c)) 0 1) := fun c => by
      rw [plaq_tw, a0_cen, dz_01 hn]
      have n1 : ¬(c0 (pt (plS σ'.1 : Per n) (sl (plS σ'.2 : Per n) c) : Box (LS n)) = plS σ.1 ∧
          c1 (pt (plS σ'.1 : Per n) (sl (plS σ'.2 : Per n) c) : Box (LS n)) = plS σ.2) := fun h1 =>
        h (Prod.ext (plS_inj hn h1.1) (plS_inj hn h1.2))
      have n2 : ¬(c0 (pt (plS σ'.1 : Per n) (sl (plS σ'.2 : Per n) c) : Box (LS n)) = -1 ∧
          c1 (pt (plS σ'.1 : Per n) (sl (plS σ'.2 : Per n) c) : Box (LS n)) = -1) := fun h1 => plS_ne hn σ'.1 h1.1
      rw [if_neg n1, if_neg n2, add_zero, sg_zero, one_mul]
    rw [Finset.sum_congr rfl fun c _ => h1 c]
  · unfold stk; rw [gz_ne σ hj]

theorem cls_add (a : ZMod 2) : cls (a + 1) = !cls a := by revert a; decide

instance : (Measure.pi fun _ : Fin K => links (LS n)).IsMulLeftInvariant := by
  haveI i1 : (links (LS n)).IsMulLeftInvariant := by unfold YMR110x.links; infer_instance
  exact Measure.pi.isMulLeftInvariant (fun _ : Fin K => links (LS n))

/-- The stack in one copy and the weights of all copies, after the signs in this copy: its class changes by 1. -/
theorem one_flip (hn : 4 ≤ n.val) (β : ℝ) (σ : Bool × Bool) (k₀ : Fin K) {B B' : Fin K → ZMod 2} (h1 : B' k₀ = B k₀ + 1)
    (h2 : ∀ k, k ≠ k₀ → B' k = B k) (U : FK K (LS n)) :
    stk β σ k₀ (gz σ k₀ * U) * ∏ k, Real.exp (-β * action (cls (B k)) ((gz σ k₀ * U : FK K (LS n)) k)) =
      ∏ k, Real.exp (-β * action (cls (B' k)) (U k)) := by
  have m1 := (Finset.mul_prod_erase Finset.univ (fun k => Real.exp (-β * action (cls (B k)) ((gz σ k₀ * U : FK K (LS n)) k)))
    (Finset.mem_univ k₀)).symm
  have m2 := (Finset.mul_prod_erase Finset.univ (fun k => Real.exp (-β * action (cls (B' k)) (U k))) (Finset.mem_univ k₀)).symm
  have e3 : ∏ k ∈ Finset.univ.erase k₀, Real.exp (-β * action (cls (B k)) ((gz σ k₀ * U : FK K (LS n)) k)) =
      ∏ k ∈ Finset.univ.erase k₀, Real.exp (-β * action (cls (B' k)) (U k)) := by
    refine Finset.prod_congr rfl fun k hk => ?_
    have hk' : k ≠ k₀ := (Finset.mem_erase.1 hk).1
    rw [h2 k hk', gz_ne σ hk']
  have e4 : stk β σ k₀ (gz σ k₀ * U) * Real.exp (-β * action (cls (B k₀)) ((gz σ k₀ * U : FK K (LS n)) k₀)) =
      Real.exp (-β * action (cls (B' k₀)) (U k₀)) := by
    unfold stk
    rw [gz_same, ← Real.exp_add, h1, cls_add, ← action_flip hn σ (cls (B k₀)) (U k₀)]
    congr 1; ring
  refine (congrArg (stk β σ k₀ (gz σ k₀ * U) * ·) m1).trans (Eq.trans ?_ m2.symm)
  change stk β σ k₀ (gz σ k₀ * U) * (Real.exp (-β * action (cls (B k₀)) ((gz σ k₀ * U : FK K (LS n)) k₀)) *
    ∏ k ∈ Finset.univ.erase k₀, Real.exp (-β * action (cls (B k)) ((gz σ k₀ * U : FK K (LS n)) k))) =
      Real.exp (-β * action (cls (B' k₀)) (U k₀)) * ∏ k ∈ Finset.univ.erase k₀, Real.exp (-β * action (cls (B' k)) (U k))
  rw [e3, ← mul_assoc, e4]

/-- **Any set of flips**, for a function that does not see the changed links. -/
theorem flips (hn : 4 ≤ n.val) (β : ℝ) {F : FK K (LS n) → ℝ} (hF : ∀ σ k U, F (gz σ k * U) = F U) (a : Bool × Bool → Fin K)
    (T : Finset (Bool × Bool)) : ∀ B : Fin K → ZMod 2,
      (∫ U, F U * (∏ σ ∈ T, stk β σ (a σ) U) * ∏ k, Real.exp (-β * action (cls (B k)) (U k)) ∂Measure.pi fun _ : Fin K => links (LS n)) =
        ∫ U, F U * ∏ k, Real.exp (-β * action (cls ((B + ∑ σ ∈ T, Pi.single (a σ) 1 : Fin K → ZMod 2) k)) (U k))
          ∂Measure.pi fun _ : Fin K => links (LS n) := by
  induction T using Finset.induction_on with
  | empty =>
    intro B
    refine integral_congr_ae (Eventually.of_forall fun U => ?_)
    change F U * (∏ σ ∈ (∅ : Finset (Bool × Bool)), stk β σ (a σ) U) * _ = _
    rw [Finset.prod_empty, mul_one, Finset.sum_empty, add_zero]
  | insert σ T hσ ih =>
    intro B
    rw [← integral_mul_left_eq_self (μ := Measure.pi fun _ : Fin K => links (LS n)) (fun U => F U * (∏ σ' ∈ insert σ T, stk β σ' (a σ') U) *
      ∏ k, Real.exp (-β * action (cls (B k)) (U k))) (gz σ (a σ))]
    have h1 : ∀ U : FK K (LS n), F (gz σ (a σ) * U) * (∏ σ' ∈ insert σ T, stk β σ' (a σ') (gz σ (a σ) * U)) *
        (∏ k, Real.exp (-β * action (cls (B k)) ((gz σ (a σ) * U : FK K (LS n)) k))) = F U * (∏ σ' ∈ T, stk β σ' (a σ') U) *
          ∏ k, Real.exp (-β * action (cls ((B + Pi.single (a σ) 1 : Fin K → ZMod 2) k)) (U k)) := by
      intro U
      have e1 : ∏ σ' ∈ T, stk β σ' (a σ') (gz σ (a σ) * U) = ∏ σ' ∈ T, stk β σ' (a σ') U :=
        Finset.prod_congr rfl fun σ' h => stk_gz hn β (fun h' : σ' = σ => hσ (h' ▸ h)) (a σ) (a σ') U
      have e2 : stk β σ (a σ) (gz σ (a σ) * U) * ∏ k, Real.exp (-β * action (cls (B k)) ((gz σ (a σ) * U : FK K (LS n)) k)) =
          ∏ k, Real.exp (-β * action (cls ((B + Pi.single (a σ) 1 : Fin K → ZMod 2) k)) (U k)) := by
        exact one_flip hn β σ (a σ) (by rw [Pi.add_apply, Pi.single_eq_same])
          (fun k hk => by rw [Pi.add_apply, Pi.single_eq_of_ne hk, add_zero]) U
      rw [Finset.prod_insert hσ, e1, hF, ← e2]; ring
    rw [integral_congr_ae (Eventually.of_forall h1), ih (B + Pi.single (a σ) 1), Finset.sum_insert hσ, add_assoc]

/-! ### Four functions and the flips -/

/-- The signs vanish in the quarters, at a distance of at least 2 from the cuts. -/
theorem zc_win (hn : 4 ≤ n.val) (σ' : Bool × Bool) (i : Fin 4) {σ : Bool × Bool} {x : Site n} (hx : x ∈ win n 2 σ) :
    zc σ' i (x 0) (x 1) = 0 := by
  have hx0 := hx.1.1
  have ne : ∀ z : ℤ, |z| < 2 → x 0 ≠ ((z : ℤ) : Per n) := by
    intro z hz h
    have hz' := abs_lt.1 hz
    have hn' : (4:ℤ) ≤ n.val := by exact_mod_cast hn
    have h1 := lift_of (x := x) (i := 0) (z := z) h (by omega) (by omega)
    rw [h1] at hx0
    push_cast at hx0
    rcases σ with ⟨s, t⟩
    cases s
    · simp only [sgB_false] at hx0; omega
    · simp only [sgB_true] at hx0; omega
  have n1 : x 0 ≠ -1 := by have := ne (-1) (by norm_num); push_cast at this; exact this
  have n2 : x 0 ≠ 0 := by have := ne 0 (by norm_num); push_cast at this; exact this
  have n3 : x 0 ≠ 1 := by have := ne 1 (by norm_num); push_cast at this; exact this
  have h2 : eta σ'.1 (x 0) = 0 := by
    unfold eta
    rw [if_neg n1, if_neg (not_or.2 ⟨n2, n3⟩), ite_self]
  unfold zc
  rw [if_neg n1, h2, ite_self, ite_self, ite_self]

section Four
variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] (ι : C ≃ Fin K)

/-- The field of the group without flux, from the fields of the detector. -/
def conf0 (V : FK K (LS n)) : Config (pairGroup C) n := Conf (std n (pat 0)) (Psi ι V)

theorem conf0_meas : Measurable (conf0 (n := n) ι) := (Pairs.Conf_cont _).measurable.comp (Psi_cont ι).measurable

/-- A function of one quarter does not see the signs. -/
theorem conf0_gz (hn : 4 ≤ n.val) {φ : Config (pairGroup C) n → ℝ} (hφ : Interior (win n 2 (false, false)) (cx φ)) (σ σ' : Bool × Bool)
    (k : Fin K) (U : FK K (LS n)) :
    φ (Lattice.pull (rf σ) 0 (conf0 ι (gz σ' k * U))) = φ (Lattice.pull (rf σ) 0 (conf0 ι U)) := by
  have h1 := (interior_pull (w := 2) (by norm_num) σ hφ).localSites (conf0 ι (gz σ' k * U)) (conf0 ι U) fun e he _ => by
    obtain ⟨x, i⟩ := e
    refine congrArg (fun u => Phi u (std n (pat 0) (x, i))) (funext fun c => ?_)
    change (gz σ' k * U : FK K (LS n)) (ι c) (site4 x, i) = U (ι c) (site4 x, i)
    by_cases hc : ι c = k
    · rw [← hc, gz_same]
      change cen (zc σ' i (x 0) (x 1)) * _ = _
      rw [zc_win hn σ' i he, cen_zero, one_mul]
    · rw [gz_ne σ' hc]
  exact Complex.ofReal_injective h1

/-- For a function of the first quarter the reflection of the lattice is the reflection of the fields, in every sector. -/
theorem read_mir {φ : Config (pairGroup C) n → ℝ} (hφ : Interior (win n 2 (false, false)) (cx φ)) (σ : Bool × Bool) (B : C → ZMod 2)
    (V : FK K (LS n)) : φ (Lattice.pull (rf σ) 0 (Conf (std n (pat B)) (Psi ι V))) = φ (conf0 ι (cw (mir σ) V)) :=
  Complex.ofReal_injective (mirror_read (F := cx φ) ι (hφ.enlarges (win_mono (by norm_num) _)).localSites σ B V)

/-- **Four functions and any set of flipped stacks** on the box of the detector, as an integral over a sector of the group. -/
theorem sector_four (hn : 4 ≤ n.val) {φ : Bool × Bool → Config (pairGroup C) n → ℝ} (hφ : ∀ σ, Envelope (φ σ))
    (hr : ∀ σ, Interior (win n 2 (false, false)) (cx (φ σ))) (a : Bool × Bool → C) (T : Finset (Bool × Bool)) (β : ℝ) :
    KK C n * FI (β / Fintype.card C) (LS n) (fun U : FK K (LS n) => (∏ σ, φ σ (conf0 ι (cw (mir σ) U))) *
      ∏ σ ∈ T, stackAt (l := n.val) (β / Fintype.card C) 1 1 (ι (a σ)) (cw (mir σ) U)) =
    ∫ W in Good (comp C) n {pat (∑ σ ∈ T, Pi.single (a σ) 1)}, (∏ σ, φ σ (Lattice.pull (rf σ) 0 W)) * bare β W ∂prior (pairGroup C) n := by
  set β' := β / Fintype.card C with hβ'
  have hint : Integrable (fun W : Config (pairGroup C) n => (∏ σ, φ σ (Lattice.pull (rf σ) 0 W)) * bare β W) (prior (pairGroup C) n) := by
    refine (bare_integrable β).bdd_mul (Finset.measurable_prod _ fun σ _ => (env_pull (rf σ) (hφ σ)).meas).aestronglyMeasurable
      (c := ∏ σ, (hφ σ).cost.choose) (Eventually.of_forall fun W => ?_)
    rw [norm_prod]
    exact Finset.prod_le_prod (fun σ _ => norm_nonneg _) fun σ _ => (hφ σ).cost.choose_spec _
  have hgauge : ∀ t W, (∏ σ, φ σ (Lattice.pull (rf σ) 0 (Lattice.gauge t W))) * bare β (Lattice.gauge t W) =
      (∏ σ, φ σ (Lattice.pull (rf σ) 0 W)) * bare β W := by
    intro t W
    rw [bare_gauge β W t]
    congr 1
    refine Finset.prod_congr rfl fun σ _ => ?_
    exact Complex.ofReal_injective ((interior_pull (w := 2) (by norm_num) σ (hr σ)).gauge t W)
  rw [sector_psi ι _ hint hgauge]
  congr 1
  unfold YMR110x.Det.FI
  -- the left side
  have h1 : ∀ U : FK K (LS n), ((∏ σ, φ σ (conf0 ι (cw (mir σ) U))) * ∏ σ ∈ T, stackAt (l := n.val) β' 1 1 (ι (a σ)) (cw (mir σ) U)) *
      (∏ k, Real.exp (-β' * action false (U k))) = (∏ σ, φ σ (Lattice.pull (rf σ) 0 (conf0 ι U))) * (∏ σ ∈ T, stk β' σ (ι (a σ)) U) *
        ∏ k, Real.exp (-β' * action (cls ((0 : Fin K → ZMod 2) k)) (U k)) := by
    intro U
    rw [Finset.prod_congr rfl fun σ _ => (read_mir ι (hr σ) σ 0 U).symm, Finset.prod_congr rfl fun σ _ => stack_mir β' σ (ι (a σ)) U]
    rfl
  rw [integral_congr_ae (Eventually.of_forall h1), flips hn β' (F := fun U => ∏ σ, φ σ (Lattice.pull (rf σ) 0 (conf0 ι U)))
    (fun σ' k U => Finset.prod_congr rfl fun σ _ => conf0_gz ι hn (hr σ) σ σ' k U) (fun σ => ι (a σ)) T 0]
  -- the right side
  refine integral_congr_ae (Eventually.of_forall fun V => ?_)
  change _ = (∏ σ, φ σ (Lattice.pull (rf σ) 0 (Conf (std n (pat (∑ σ ∈ T, Pi.single (a σ) 1))) (Psi ι V)))) *
    bare β (Conf (std n (pat (∑ σ ∈ T, Pi.single (a σ) 1))) (Psi ι V))
  rw [bare_psi, Finset.prod_congr rfl fun σ _ => (read_mir ι (hr σ) σ _ V).trans (read_mir ι (hr σ) σ 0 V).symm]
  have h2 : ∀ k, (∑ σ ∈ T, Pi.single (a σ) 1 : C → ZMod 2) (ι.symm k) = (0 + ∑ σ ∈ T, Pi.single (ι (a σ)) 1 : Fin K → ZMod 2) k := by
    intro k
    rw [zero_add, Finset.sum_apply, Finset.sum_apply]
    refine Finset.sum_congr rfl fun σ _ => ?_
    rw [Pi.single_apply, Pi.single_apply]
    exact if_congr (Equiv.symm_apply_eq ι) rfl rfl
  refine congrArg₂ (fun u v : ℝ => u * v) rfl (Finset.prod_congr rfl fun k _ => ?_)
  rw [h2 k]
end Four
end YM.Bridge
#print axioms YM.Bridge.action_flip
#print axioms YM.Bridge.flips
#print axioms YM.Bridge.sector_four
