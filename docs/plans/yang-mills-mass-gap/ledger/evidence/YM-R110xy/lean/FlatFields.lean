import SheetSector
import Mathlib.GroupTheory.NoncommPiCoprod
/-!
# YM-R110xy: flat fields with values in a group that need not be commutative

`Γ` is any group, `h` four commuting elements.  `std n h` is the standard flat field with the holonomies `h`: `h i` on the links
in direction `i` that close the period, 1 on all others.

* `good_of_gauge`, `gauge_of_good`: a configuration has a flat field of components with the holonomies `h` *at the origin* iff its
  field of components is `gauge g (std n h)` for some `g` with `g 0 = 1`;
* `gauge_unique`: this `g` is unique.

So no conjugacy classes are needed: with the holonomies fixed at the origin, a sector consists of `|Γ|^(V-1)` pieces, whatever
`h` is.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Flats
open Set Lattice Sectors
open YM.Sheets (zval div_step const_of_steps)
open scoped BigOperators

variable {Γ : Type*} [Group Γ] {n : Side}

/-- The standard flat field with the holonomies `h`. -/
def std (n : Side) (h : Axis → Γ) : Links (Per n) Γ := fun e => if e.1 e.2 = -1 then h e.2 else 1

/-- The product of the powers of commuting elements, as a homomorphism. -/
def pwHom {h : Axis → Γ} (hc : ∀ i j, h i * h j = h j * h i) : (Axis → Multiplicative ℤ) →* Γ :=
  MonoidHom.noncommPiCoprod (fun i => zpowersHom Γ (h i)) fun i j _ x y => by
    rw [zpowersHom_apply, zpowersHom_apply]
    exact Commute.zpow_zpow (hc i j) _ _

def pw {h : Axis → Γ} (hc : ∀ i j, h i * h j = h j * h i) (a : Cover) : Γ := pwHom hc fun i => Multiplicative.ofAdd (a i)

theorem pw_zero {h : Axis → Γ} (hc : ∀ i j, h i * h j = h j * h i) : pw hc 0 = 1 := map_one (pwHom hc)

theorem pw_step {h : Axis → Γ} (hc : ∀ i j, h i * h j = h j * h i) (a : Cover) (i : Axis) (m : ℤ) :
    pw hc (a + m • step i) = pw hc a * h i ^ m := by
  have e : (fun j => Multiplicative.ofAdd ((a + m • step i : Cover) j)) =
      (fun j => Multiplicative.ofAdd (a j)) * Pi.mulSingle i (Multiplicative.ofAdd m) := by
    funext j
    rw [Pi.mul_apply]
    by_cases hj : j = i
    · subst hj
      rw [Pi.mulSingle_eq_same, ← ofAdd_add]
      congr 1
      rw [Pi.add_apply, Pi.smul_apply, step_apply, if_pos rfl, smul_eq_mul, mul_one]
    · rw [Pi.mulSingle_eq_of_ne hj, mul_one]
      congr 1
      rw [Pi.add_apply, Pi.smul_apply, step_apply, if_neg hj, smul_zero, add_zero]
  have e2 : pwHom hc (Pi.mulSingle i (Multiplicative.ofAdd m)) = h i ^ m := by
    unfold pwHom
    rw [MonoidHom.noncommPiCoprod_mulSingle, zpowersHom_apply]
    rfl
  unfold pw
  rw [e, map_mul, e2]

/-- The quotient of the coordinates by the period. -/
def quo (n : Side) (x : Cover) : Cover := fun i => x i / (n.val : ℤ)

theorem quo_step (x : Cover) (i : Axis) :
    quo n (x + step i) = quo n x + (if (wrap n x) i = -1 then (1 : ℤ) else 0) • step i := by
  funext j
  rw [Pi.add_apply, Pi.smul_apply, step_apply]
  change (x + step i : Cover) j / (n.val : ℤ) = x j / (n.val : ℤ) + _
  rw [Pi.add_apply, step_apply]
  by_cases hj : j = i
  · subst hj
    rw [if_pos rfl, div_step, smul_eq_mul, mul_one]
    rfl
  · rw [if_neg hj, add_zero, smul_zero, add_zero]

theorem wrap_period (i : Axis) : wrap n (n.val • step i) = 0 := by
  rw [map_nsmul, wrap_step]
  funext j
  simp [step, Pi.single_apply]

section Field
variable {K : Type*} [Group K] (π : K →* Γ)

/-- A gauge transform of the standard field is flat with the holonomies `h` at the origin. -/
theorem good_of_gauge {h : Axis → Γ} (hc : ∀ i j, h i * h j = h j * h i) {g : Site n → Γ} (g0 : g 0 = 1)
    {U : Links (Per n) K} (hU : ∀ e, π (U e) = gauge g (std n h) e) :
    FlatAt π U ∧ ∀ i, π (travel U 0 (List.replicate n.val (posDir i))) = h i := by
  let S : Cover → Γ := fun y => pw hc (quo n y) * (g (wrap n y))⁻¹
  have key : ∀ (x : Cover) (i : Axis), S (x + step i) = S x * Sectors.comp π (expandAt 0 U) (x, i) := by
    intro x i
    change pw hc (quo n (x + step i)) * (g (wrap n (x + step i)))⁻¹ = pw hc (quo n x) * (g (wrap n x))⁻¹ * π (U (wrap n x + 0, i))
    rw [add_zero, hU, quo_step, pw_step hc, map_add, wrap_step]
    change _ = _ * (g (wrap n x) * (if (wrap n x) i = -1 then h i else 1) * (g (wrap n x + step i))⁻¹)
    have h1 : h i ^ (if (wrap n x) i = -1 then (1:ℤ) else 0) = if (wrap n x) i = -1 then h i else 1 := by
      split_ifs <;> simp
    rw [h1]; group
  constructor
  · intro p
    obtain ⟨y, ⟨⟨i, j⟩, hij⟩⟩ := p
    have h1 := travel_at (0 : Site n) U (lift y) (square i j)
    rw [wrap_lift, add_zero] at h1
    change π (travel U y (square i j)) = 1
    rw [← h1, map_travel, travel_potential key, square_stop, inv_mul_cancel]
  · intro i
    have h1 := travel_at (0 : Site n) U 0 (List.replicate n.val (posDir i))
    rw [map_zero, zero_add] at h1
    rw [← h1, map_travel, travel_potential key, stop_replicate, zero_add]
    have hn : (n.val : ℤ) ≠ 0 := by exact_mod_cast n.pos.ne'
    have h2 : S 0 = 1 := by
      have : quo n 0 = 0 := by funext i; simp [quo]
      simp only [S, this, pw_zero, map_zero, g0, inv_one, mul_one]
    have h3 : quo n (n.val • step i) = 0 + (1 : ℤ) • step i := by
      funext j
      rw [zero_add, Pi.smul_apply, step_apply]
      change (n.val • (step i : Cover)) j / (n.val : ℤ) = _
      rw [Pi.smul_apply, step_apply]
      split_ifs <;> simp
    have h4 : S (n.val • step i) = h i := by
      simp only [S]
      rw [h3, pw_step hc, pw_zero, one_mul, zpow_one, wrap_period, g0, inv_one, mul_one]
    rw [h2, h4, inv_one, one_mul]

/-- Every flat field with the holonomies `h` at the origin is a gauge transform of the standard field, by a `g` with `g 0 = 1`. -/
theorem gauge_of_good {h : Axis → Γ} {U : Links (Per n) K} (hf : FlatAt π U)
    (hh : ∀ i, π (travel U 0 (List.replicate n.val (posDir i))) = h i) :
    ∃ g : Site n → Γ, g 0 = 1 ∧ ∀ e, π (U e) = gauge g (std n h) e := by
  obtain ⟨s', hs'⟩ := exists_potential (flat_cover π hf 0)
  -- the potential with the value 1 at the origin
  let s : Cover → Γ := fun y => (s' 0)⁻¹ * s' y
  have s0 : s 0 = 1 := inv_mul_cancel _
  have hs : ∀ y i, s (y + step i) = s y * π (U (wrap n y, i)) := by
    intro y i
    change (s' 0)⁻¹ * s' (y + step i) = (s' 0)⁻¹ * s' y * π (U (wrap n y, i))
    rw [hs', mul_assoc]
    change _ = (s' 0)⁻¹ * (s' y * π (U (wrap n y, i)))
    have : Sectors.comp π (expandAt 0 U) (y, i) = π (U (wrap n y, i)) := by
      change π (U (wrap n y + 0, i)) = _; rw [add_zero]
    rw [this]
  have hol0 : ∀ i, s (n.val • step i) = h i := by
    intro i
    have h2 := travel_at (0 : Site n) U 0 (List.replicate n.val (posDir i))
    rw [map_zero, zero_add] at h2
    have h1 := hh i
    rw [← h2, map_travel, travel_potential hs', stop_replicate, zero_add] at h1
    exact h1
  -- a shift by a period multiplies the potential from the left
  have hshift : ∀ y i, s (y + n.val • step i) = h i * s y := by
    intro y i
    have h1 := const_of_steps (f := fun y => s (y + n.val • step i) * (s y)⁻¹) (fun y j => by
      have h2 : y + step j + n.val • step i = y + n.val • step i + step j := by abel
      simp only [h2]
      rw [hs, hs, map_add, wrap_period, add_zero]; group) y
    change s (y + n.val • step i) * (s y)⁻¹ = s (0 + n.val • step i) * (s 0)⁻¹ at h1
    rw [zero_add, hol0, s0, inv_one, mul_one, mul_inv_eq_iff_eq_mul] at h1
    exact h1
  let r : Site n → Cover := fun z i => ((z i).val : ℤ)
  have hr : ∀ z, wrap n (r z) = z := by
    intro z; funext i
    haveI : NeZero n.val := ⟨n.pos.ne'⟩
    change (((z i).val : ℤ) : ZMod n.val) = z i
    rw [Int.cast_natCast, ZMod.natCast_zmod_val]
  have r0 : r 0 = 0 := by
    funext i
    change ((((0 : Site n) i).val : ℕ) : ℤ) = 0
    simp
  have h3 : ∀ (z : Site n) (i : Axis), s (r z + step i) = std n h (z, i) * s (r (z + step i)) := by
    intro z i
    unfold std
    have hj : ∀ j, j ≠ i → (r z + step i : Cover) j = r (z + step i) j := by
      intro j hj; simp [r, step, Pi.single_eq_of_ne hj]
    rcases zval (z i) with ⟨a1, a2, a3⟩ | ⟨a1, a2⟩
    · rw [if_pos a1, ← hshift]
      congr 1
      funext j
      by_cases hji : j = i
      · subst hji
        have e1 : (z + step j : Site n) j = z j + 1 := by simp
        change ((z j).val : ℤ) + step j j = (((z + step j : Site n) j).val : ℤ) + (n.val • (step j : Cover)) j
        have e2 : (n.val • (step j : Cover)) j = (n.val : ℤ) := by simp [step]
        have e3 : ((z j).val : ℤ) + 1 = n.val := by exact_mod_cast a3
        rw [e1, a2, e2, ← e3]; simp
      · rw [hj j hji]; simp [step, Pi.single_eq_of_ne hji]
    · rw [if_neg a1, one_mul]
      congr 1
      funext j
      by_cases hji : j = i
      · subst hji
        have e1 : (z + step j : Site n) j = z j + 1 := by simp
        change ((z j).val : ℤ) + step j j = (((z + step j : Site n) j).val : ℤ)
        rw [e1, a2]; simp
      · exact hj j hji
  refine ⟨fun z => (s (r z))⁻¹, by change (s (r 0))⁻¹ = 1; rw [r0, s0, inv_one], fun e => ?_⟩
  obtain ⟨z, i⟩ := e
  have h2 := hs (r z) i
  rw [hr, h3] at h2
  change π (U (z, i)) = (s (r z))⁻¹ * std n h (z, i) * ((s (r (z + step i)))⁻¹)⁻¹
  rw [inv_inv, mul_assoc, h2, inv_mul_cancel_left]
end Field

/-- The gauge transformation is unique. -/
theorem gauge_unique {x : Links (Per n) Γ} {g g' : Site n → Γ} (g0 : g 0 = 1) (g0' : g' 0 = 1) (h : gauge g x = gauge g' x) :
    g = g' := by
  have h1 : ∀ (y : Cover) (i : Axis), (g (wrap n (y + step i)) = g' (wrap n (y + step i))) = (g (wrap n y) = g' (wrap n y)) := by
    intro y i
    have h2 := congrFun h (wrap n y, i)
    change g (wrap n y) * x (wrap n y, i) * (g (wrap n y + step i))⁻¹ =
      g' (wrap n y) * x (wrap n y, i) * (g' (wrap n y + step i))⁻¹ at h2
    rw [map_add, wrap_step]
    refine propext ⟨fun h3 => ?_, fun h3 => ?_⟩
    · rw [h3] at h2
      exact mul_right_cancel (mul_right_cancel h2)
    · rw [h3] at h2
      exact inv_injective (mul_left_cancel h2)
  funext z
  have h2 := const_of_steps (f := fun y => (g (wrap n y) = g' (wrap n y))) h1 (lift z)
  simp only [wrap_lift, map_zero, g0, g0'] at h2
  exact h2.mpr trivial
end YM.Flats
#print axioms YM.Flats.good_of_gauge
#print axioms YM.Flats.gauge_of_good
#print axioms YM.Flats.gauge_unique
