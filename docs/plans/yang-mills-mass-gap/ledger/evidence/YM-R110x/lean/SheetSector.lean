import SheetHaar
/-!
# YM-R110x, Proposition 4, second part: a sector is one standard field of components, up to gauge transformations

`sector_formula`: for every gauge invariant integrable function `F` on the configurations on the cube with `n` sites per side,
the integral of `F` over the configurations with a flat field of components and holonomies `h` is `KK n` times the integral of
`F (Conf (std n h) u)` over all fields `u` of copies of SU(2).  The constant `KK n > 0` does not depend on `h`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors
open YMR110x (haar)
open scoped BigOperators ENNReal

variable {n : Side}

/-- One step in `Z_n`, on the representatives `0, …, n-1`. -/
theorem zval (a : ZMod n.val) : (a = -1 ∧ (a + 1).val = 0 ∧ a.val + 1 = n.val) ∨ (a ≠ -1 ∧ (a + 1).val = a.val + 1) := by
  haveI : NeZero n.val := ⟨n.pos.ne'⟩
  have h1 : a + 1 = ((a.val + 1 : ℕ) : ZMod n.val) := by push_cast; rw [ZMod.natCast_zmod_val]
  have h2 : (a + 1).val = (a.val + 1) % n.val := by rw [h1, ZMod.val_natCast]
  have h3 := ZMod.val_lt a
  by_cases h : a.val + 1 = n.val
  · refine Or.inl ⟨?_, by rw [h2, h, Nat.mod_self], h⟩
    rw [eq_neg_iff_add_eq_zero, h1, h, ZMod.natCast_self]
  · have h4 : (a + 1).val = a.val + 1 := by rw [h2, Nat.mod_eq_of_lt (by omega)]
    refine Or.inr ⟨fun h5 => ?_, h4⟩
    rw [h5, neg_add_cancel, ZMod.val_zero] at h4
    omega

/-- One step in `Z`: the quotient by `n` grows exactly when the residue class is `-1`. -/
theorem div_step (a : ℤ) : (a + 1) / (n.val : ℤ) = a / (n.val : ℤ) + if (a : ZMod n.val) = -1 then 1 else 0 := by
  have hn : (0 : ℤ) < n.val := by exact_mod_cast n.pos
  have h1 : ((a : ZMod n.val) = -1) ↔ (n.val : ℤ) ∣ a + 1 := by
    rw [eq_neg_iff_add_eq_zero, ← ZMod.intCast_zmod_eq_zero_iff_dvd]
    push_cast; rfl
  have h2 := Int.emod_add_mul_ediv a n.val
  have h3 := Int.emod_nonneg a hn.ne'
  have h4 := Int.emod_lt_of_pos a hn
  by_cases h : a % (n.val : ℤ) + 1 = n.val
  · have h5 : a + 1 = n.val * (a / n.val + 1) := by linarith
    rw [if_pos (h1.2 ⟨_, h5⟩)]
    conv_lhs => rw [h5]
    exact Int.mul_ediv_cancel_left _ hn.ne'
  · have h5 := (Int.ediv_emod_unique (a := a + 1) (q := a / n.val) (r := a % n.val + 1) hn).2
      ⟨by linarith, by omega, by omega⟩
    rw [if_neg, h5.1, add_zero]
    rw [h1]
    intro h6
    have h7 := Int.emod_eq_zero_of_dvd h6
    rw [h5.2] at h7
    omega

/-- A function on `Z^4` that does not change under the unit steps is constant. -/
theorem const_of_steps {α : Type*} {f : Cover → α} (h : ∀ y i, f (y + step i) = f y) (y : Cover) : f y = f 0 := by
  have h1 : ∀ (i : Axis) (k : ℤ) (y : Cover), f (y + k • step i) = f y := by
    intro i k
    induction k using Int.induction_on with
    | zero => intro y; simp
    | succ k ih => intro y; rw [add_smul, one_smul, ← add_assoc, h, ih]
    | pred k ih =>
      intro y
      have h2 := h (y + (-(k:ℤ) - 1) • step i) i
      rw [← h2, add_assoc, ← add_one_zsmul, sub_add_cancel, ih]
  have h2 : y = 0 + y 0 • step 0 + y 1 • step 1 + y 2 • step 2 + y 3 • step 3 := by
    funext i
    fin_cases i <;> simp [step]
  rw [h2, h1, h1, h1, h1]

/-- The standard field of components with the holonomies `h`. -/
def std (n : Side) (h : Axis → Comp) : Edge (Site n) → Comp := fun e => if e.1 e.2 = -1 then h e.2 else 0

/-- The change of the field of components under the gauge transformation with components `g`. -/
def dl (g : Site n → Comp) : Edge (Site n) → Comp := fun e => g e.1 - g (e.1 + step e.2)

def hh (h : Axis → Comp) : Axis → Multiplicative Comp := fun i => Multiplicative.ofAdd (h i)

theorem good_of_fib {h : Axis → Comp} {g : Site n → Comp} {U : Config sheetGroup n} (hU : U ∈ Fib (std n h + dl g)) :
    U ∈ Good comp n {hh h} := by
  let S : Cover → Comp := fun y => (∑ i, (y i / (n.val : ℤ)) • h i) - g (wrap n y)
  have key : ∀ (x : Cover) (i : Axis), (fun y => Multiplicative.ofAdd (S y)) (x + step i) =
      (fun y => Multiplicative.ofAdd (S y)) x * Sectors.comp comp (expandAt 0 U) (x, i) := by
    intro x i
    have h1 : comp (U (wrap n x + 0, i)) = Multiplicative.ofAdd ((std n h + dl g) (wrap n x + 0, i)) := hU _
    change Multiplicative.ofAdd (S (x + step i)) = Multiplicative.ofAdd (S x) * comp (U (wrap n x + 0, i))
    rw [h1, ← ofAdd_add]
    congr 1
    have h2 : ∑ j, ((x + step i : Cover) j / (n.val : ℤ)) • h j =
        ∑ j, (x j / (n.val : ℤ)) • h j + std n h (wrap n x, i) := by
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i), ← Finset.add_sum_erase _ _ (Finset.mem_univ i)]
      have h3 : (x + step i : Cover) i = x i + 1 := by simp
      have h4 : ∀ j ∈ Finset.univ.erase i, ((x + step i : Cover) j / (n.val : ℤ)) • h j = (x j / (n.val : ℤ)) • h j := by
        intro j hj
        have : (x + step i : Cover) j = x j := by simp [step, Pi.single_eq_of_ne (Finset.ne_of_mem_erase hj)]
        rw [this]
      rw [h3, div_step, Finset.sum_congr rfl h4, add_smul]
      have h5 : (if ((x i : ℤ) : ZMod n.val) = -1 then (1:ℤ) else 0) • h i = std n h (wrap n x, i) := by
        change _ = if (wrap n x) i = -1 then h i else 0
        rw [show (wrap n x) i = ((x i : ℤ) : ZMod n.val) from rfl]
        split_ifs <;> simp
      rw [h5]; abel
    change (∑ j, ((x + step i : Cover) j / (n.val : ℤ)) • h j) - g (wrap n (x + step i)) = _
    rw [h2, map_add, wrap_step, add_zero]
    change _ = (∑ j, (x j / (n.val : ℤ)) • h j) - g (wrap n x) + (std n h (wrap n x, i) + (g (wrap n x) - g (wrap n x + step i)))
    abel
  constructor
  · intro p
    obtain ⟨y, ⟨⟨i, j⟩, hij⟩⟩ := p
    have h1 := travel_at (0 : Site n) U (lift y) (square i j)
    rw [wrap_lift, add_zero] at h1
    change comp (travel U y (square i j)) = 1
    rw [← h1, map_travel, travel_potential (s := fun y => Multiplicative.ofAdd (S y)) key, square_stop, inv_mul_cancel]
  · change hol comp U = hh h
    funext i
    have h1 := travel_at (0 : Site n) U 0 (List.replicate n.val (posDir i))
    rw [map_zero, zero_add] at h1
    unfold hol
    rw [← h1, map_travel, travel_potential (s := fun y => Multiplicative.ofAdd (S y)) key, stop_replicate]
    change (Multiplicative.ofAdd (S 0))⁻¹ * Multiplicative.ofAdd (S (0 + n.val • step i)) = Multiplicative.ofAdd (h i)
    rw [← ofAdd_neg, ← ofAdd_add]
    congr 1
    have hn : (n.val : ℤ) ≠ 0 := by exact_mod_cast n.pos.ne'
    have h2 : S 0 = - g 0 := by simp [S]
    have h3 : S (0 + n.val • step i) = h i - g 0 := by
      have h4 : wrap n (0 + n.val • step i) = 0 := by
        rw [zero_add, map_nsmul, wrap_step]
        funext j
        simp [step, Pi.single_apply]
      simp only [S]
      rw [h4, zero_add, Finset.sum_eq_single i]
      · simp [step]
      · intro j _ hj; simp [step, Pi.single_eq_of_ne hj]
      · intro h; exact absurd (Finset.mem_univ _) h
    rw [h2, h3]; abel

theorem fib_of_good {h : Axis → Comp} {U : Config sheetGroup n} (hU : U ∈ Good comp n {hh h}) :
    ∃ g : Site n → Comp, U ∈ Fib (std n h + dl g) := by
  obtain ⟨s, hs⟩ := exists_potential (flat_cover comp hU.1 0)
  let S : Cover → Comp := fun y => Multiplicative.toAdd (s y)
  let X : Edge (Site n) → Comp := fun e => Multiplicative.toAdd (comp (U e))
  have hS : ∀ y i, S (y + step i) = S y + X (wrap n y, i) := by
    intro y i
    have h1 := congrArg Multiplicative.toAdd (hs y i)
    have h2 : Sectors.comp comp (expandAt 0 U) (y, i) = comp (U (wrap n y, i)) := by
      change comp (U (wrap n y + 0, i)) = _; rw [add_zero]
    rw [h2] at h1
    exact h1
  have hol0 : ∀ i, S (0 + n.val • step i) = S 0 + h i := by
    intro i
    have h1 := congrFun (show hol comp U = hh h from hU.2) i
    have h2 := travel_at (0 : Site n) U 0 (List.replicate n.val (posDir i))
    rw [map_zero, zero_add] at h2
    unfold hol at h1
    rw [← h2, map_travel, travel_potential hs, stop_replicate] at h1
    have h3 := congrArg Multiplicative.toAdd h1
    have h4 : -S 0 + S (0 + n.val • step i) = h i := h3
    rw [← h4]; abel
  have hw : ∀ i, wrap n (n.val • step i) = 0 := by
    intro i
    rw [map_nsmul, wrap_step]
    funext j
    simp [step, Pi.single_apply]
  have hshift : ∀ y i, S (y + n.val • step i) = S y + h i := by
    intro y i
    have h1 := const_of_steps (f := fun y => S (y + n.val • step i) - S y) (fun y j => by
      have h2 : y + step j + n.val • step i = y + n.val • step i + step j := by abel
      simp only [h2]
      rw [hS, hS, map_add, hw, add_zero]; abel) y
    change S (y + n.val • step i) - S y = S (0 + n.val • step i) - S 0 at h1
    rw [hol0] at h1
    rw [sub_eq_iff_eq_add] at h1
    rw [h1]; abel
  let r : Site n → Cover := fun z i => ((z i).val : ℤ)
  have hr : ∀ z, wrap n (r z) = z := by
    intro z; funext i
    haveI : NeZero n.val := ⟨n.pos.ne'⟩
    change (((z i).val : ℤ) : ZMod n.val) = z i
    rw [Int.cast_natCast, ZMod.natCast_zmod_val]
  refine ⟨fun z => - S (r z), fun e => ?_⟩
  obtain ⟨z, i⟩ := e
  change comp (U (z, i)) = Multiplicative.ofAdd _
  have h1 : comp (U (z, i)) = Multiplicative.ofAdd (X (z, i)) := rfl
  rw [h1]
  congr 1
  have h2 := hS (r z) i
  rw [hr] at h2
  have h3 : S (r z + step i) = S (r (z + step i)) + std n h (z, i) := by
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
    · rw [if_neg a1, add_zero]
      congr 1
      funext j
      by_cases hji : j = i
      · subst hji
        have e1 : (z + step j : Site n) j = z j + 1 := by simp
        change ((z j).val : ℤ) + step j j = (((z + step j : Site n) j).val : ℤ)
        rw [e1, a2]; simp
      · exact hj j hji
  change X (z, i) = std n h (z, i) + (- S (r z) - - S (r (z + step i)))
  have h4 : X (z, i) = S (r z + step i) - S (r z) := by rw [h2]; abel
  rw [h4, h3]; abel

/-! ### The integral over a sector -/

open scoped Classical in
variable (n) in
/-- The fields of components without holonomies. -/
def Ex : Finset (Edge (Site n) → Comp) := Finset.univ.image dl

theorem Fib_disjoint {x y : Edge (Site n) → Comp} (h : x ≠ y) : Disjoint (Fib x) (Fib y) := by
  rw [Set.disjoint_left]
  intro U h1 h2
  exact h (funext fun e => Multiplicative.ofAdd.injective ((h1 e).symm.trans (h2 e)))

theorem good_eq (h : Axis → Comp) : Good comp n {hh h} = ⋃ y ∈ Ex n, Fib (std n h + y) := by
  ext U
  simp only [Ex, mem_iUnion, Finset.mem_image, Finset.mem_univ, true_and, exists_prop, exists_exists_eq_and]
  exact ⟨fib_of_good, fun ⟨g, hg⟩ => good_of_fib hg⟩

theorem gauge_fib (F : Config sheetGroup n → ℝ) (hg : ∀ t U, F (Lattice.gauge t U) = F U) (x : Edge (Site n) → Comp)
    (g : Site n → Comp) : (∫ U in Fib (x + dl g), F U ∂prior sheetGroup n) = ∫ U in Fib x, F U ∂prior sheetGroup n := by
  let t : Site n → sheetGroup.El := fun z => Phi (fun _ => 1) (g z)
  have hc : Continuous (Lattice.gauge t : Config sheetGroup n → Config sheetGroup n) :=
    continuous_pi fun e => by unfold Lattice.gauge; fun_prop
  have hi : Function.Injective (Lattice.gauge t : Config sheetGroup n → Config sheetGroup n) := by
    intro U V h
    funext e
    have h1 := congrFun h e
    exact mul_left_cancel (mul_right_cancel h1)
  have he := (hc.isClosedEmbedding hi).measurableEmbedding
  have hp : (Lattice.gauge t : Config sheetGroup n → Config sheetGroup n) ⁻¹' (Fib (x + dl g)) = Fib x := by
    ext U
    change (∀ e, comp (t e.1 * U e * (t (e.1 + step e.2))⁻¹) = Multiplicative.ofAdd ((x + dl g) e)) ↔
      ∀ e, comp (U e) = Multiplicative.ofAdd (x e)
    refine forall_congr' fun e => ?_
    rw [map_mul, map_mul, map_inv, comp_Phi, comp_Phi]
    constructor
    · intro h1
      have h2 : comp (U e) = (Multiplicative.ofAdd (g e.1))⁻¹ * Multiplicative.ofAdd ((x + dl g) e) *
          Multiplicative.ofAdd (g (e.1 + step e.2)) := by rw [← h1]; group
      rw [h2, ← ofAdd_neg, ← ofAdd_add, ← ofAdd_add]
      congr 1
      change -g e.1 + (x e + (g e.1 - g (e.1 + step e.2))) + g (e.1 + step e.2) = x e
      abel
    · intro h1
      rw [h1, ← ofAdd_neg, ← ofAdd_add, ← ofAdd_add]
      congr 1
      change g e.1 + x e + -g (e.1 + step e.2) = x e + (g e.1 - g (e.1 + step e.2))
      abel
  have h1 := (prior_gauge t).setIntegral_preimage_emb he F (Fib (x + dl g))
  rw [hp] at h1
  rw [← h1]
  exact integral_congr_ae (Filter.Eventually.of_forall fun U => hg t U)

variable (n) in
/-- The constant of Proposition 4. -/
def KK : ℝ := (Ex n).card * (k0 n).toReal

theorem KK_pos : 0 < KK n := by
  refine mul_pos ?_ k0_pos
  have h : (dl (fun _ => 0) : Edge (Site n) → Comp) ∈ Ex n := by simp [Ex]
  exact_mod_cast Finset.card_pos.2 ⟨_, h⟩

/-- **The weight of a sector in coordinates.** -/
theorem sector_formula {F : Config sheetGroup n → ℝ} (hF : Integrable F (prior sheetGroup n))
    (hg : ∀ t U, F (Lattice.gauge t U) = F U) (h : Axis → Comp) :
    (∫ U in Good comp n {hh h}, F U ∂prior sheetGroup n) = KK n * ∫ u, F (Conf (std n h) u) ∂nus n := by
  classical
  have hm : ∀ y ∈ Ex n, MeasurableSet (Fib (std n h + y)) := fun y _ => Fib_meas _
  have hd : ((Ex n : Finset _) : Set (Edge (Site n) → Comp)).PairwiseDisjoint fun y => Fib (std n h + y) := by
    intro y _ z _ hyz
    exact Fib_disjoint fun h1 => hyz (add_left_cancel h1)
  rw [good_eq, integral_biUnion_finset _ hm hd fun y _ => hF.integrableOn]
  have h1 : ∀ y ∈ Ex n, (∫ U in Fib (std n h + y), F U ∂prior sheetGroup n) = (k0 n).toReal * ∫ u, F (Conf (std n h) u) ∂nus n := by
    intro y hy
    obtain ⟨g, -, rfl⟩ := Finset.mem_image.1 hy
    rw [gauge_fib F hg, fib_integral]
  rw [Finset.sum_congr rfl h1, Finset.sum_const, nsmul_eq_mul, KK]
  ring
end YM.Sheets
#print axioms YM.Sheets.sector_formula
