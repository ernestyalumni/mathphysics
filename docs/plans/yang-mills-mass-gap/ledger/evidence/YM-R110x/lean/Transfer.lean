import Slices
import Criterion
/-!
# YM-R110x: the partition functions of the boxes (x, y) form a strip

For fixed sides `l, l` of the small torus, a coupling `β ≥ 0` and a sign `ε` the function
`Abox l ε β x y = (Z_a + ε Z_b) / 2` on the boxes `(x, y, l, l)` has the two properties that `Criterion` needs:

* it is symmetric in `x, y` (`Z_swap`, exchange of the directions 1 and 2);
* for every circle `y ≥ 2` it is a trace of the powers of a positive operator with summable squares of the eigenvalues, and
  there is a largest eigenvalue, which is not zero (`strip`), as soon as one of the numbers is not zero.

`Z_double`: `Z_a (2x, y) ≤ Z_a (x, y)²`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped BigOperators

/-! ### The exchange of the directions 1 and 2 -/

theorem a0_inv (u : SU2) : a0 u⁻¹ = a0 u := by
  have h := a0_symm 1 u
  rwa [one_mul, inv_one, mul_one] at h

theorem Z_congr {L L' : Fin 4 → ℕ} [∀ i, NeZero (L i)] [∀ i, NeZero (L' i)] (h : L = L') (b : Bool) (β : ℝ) :
    Z L b β = Z L' b β := by subst h; rfl

section Swap
variable {L : Fin 4 → ℕ}

theorem plaq_inv (U : Field L) (x : Box L) (i j : Fin 4) : plaq U x j i = (plaq U x i j)⁻¹ := by unfold plaq; group

theorem sign_01 (b : Bool) (x : Box L) : sign b x 0 1 = if b = true ∧ x 0 = -1 ∧ x 1 = -1 then -1 else 1 := by
  unfold sign
  refine if_congr ⟨?_, ?_⟩ rfl rfl
  · rintro (⟨h, -⟩ | ⟨h1, -, -, h2, h3⟩)
    · exact absurd h (by decide)
    · exact ⟨h1, h2, h3⟩
  · rintro ⟨h1, h2, h3⟩; exact Or.inr ⟨h1, rfl, rfl, h2, h3⟩

theorem sign_23 (b : Bool) (x : Box L) : sign b x 2 3 = if x 2 = -1 ∧ x 3 = -1 then -1 else 1 := by
  unfold sign
  refine if_congr ⟨?_, ?_⟩ rfl rfl
  · rintro (⟨-, -, h2, h3⟩ | ⟨-, h, -⟩)
    · exact ⟨h2, h3⟩
    · exact absurd h (by decide)
  · rintro ⟨h2, h3⟩; exact Or.inl ⟨rfl, rfl, h2, h3⟩

theorem sign_other (b : Bool) (x : Box L) {i j : Fin 4} (h1 : ¬ (i = 2 ∧ j = 3)) (h2 : ¬ (i = 0 ∧ j = 1)) : sign b x i j = 1 := by
  unfold sign
  refine if_neg ?_
  rintro (⟨h, h', -⟩ | ⟨-, h, h', -⟩)
  · exact h1 ⟨h, h'⟩
  · exact h2 ⟨h, h'⟩

theorem six (F : Fin 4 → Fin 4 → ℝ) : (∑ i, ∑ j, if i < j then F i j else 0) = F 0 1 + F 0 2 + F 0 3 + F 1 2 + F 1 3 + F 2 3 := by
  have h : ∀ i j : Fin 4, (if i < j then F i j else 0) = (if i < j then 1 else 0) * F i j := fun i j => by split_ifs <;> simp
  simp only [Fin.sum_univ_four]
  rw [if_neg (by decide : ¬ (0:Fin 4) < 0), if_pos (by decide : (0:Fin 4) < 1), if_pos (by decide : (0:Fin 4) < 2),
    if_pos (by decide : (0:Fin 4) < 3), if_neg (by decide : ¬ (1:Fin 4) < 0), if_neg (by decide : ¬ (1:Fin 4) < 1),
    if_pos (by decide : (1:Fin 4) < 2), if_pos (by decide : (1:Fin 4) < 3), if_neg (by decide : ¬ (2:Fin 4) < 0),
    if_neg (by decide : ¬ (2:Fin 4) < 1), if_neg (by decide : ¬ (2:Fin 4) < 2), if_pos (by decide : (2:Fin 4) < 3),
    if_neg (by decide : ¬ (3:Fin 4) < 0), if_neg (by decide : ¬ (3:Fin 4) < 1), if_neg (by decide : ¬ (3:Fin 4) < 2),
    if_neg (by decide : ¬ (3:Fin 4) < 3)]
  ring

variable (σ : Equiv.Perm (Fin 4))

/-- The sites after a permutation of the directions. -/
def tb : Box L ≃ Box (fun i => L (σ i)) := Equiv.piCongrLeft' (fun i => ZMod (L i)) σ.symm

theorem tb_apply (z : Box L) (i : Fin 4) : tb σ z i = z (σ i) := rfl
theorem tb_add (z w : Box L) : tb σ (z + w) = tb σ z + tb σ w := rfl
theorem tb_e (i : Fin 4) : tb σ (e (L := L) (σ i)) = e i := by
  funext j
  change (Pi.single (σ i) 1 : Box L) (σ j) = (Pi.single i 1 : Box fun i => L (σ i)) j
  by_cases h : j = i
  · subst h; rw [Pi.single_eq_same]; exact (Pi.single_eq_same (M := fun i => ZMod (L (σ i))) j 1).symm
  · rw [Pi.single_eq_of_ne fun h' => h (σ.injective h')]
    exact (Pi.single_eq_of_ne (M := fun i => ZMod (L (σ i))) h 1).symm

/-- The field after a permutation of the directions. -/
def tf (U : Field (fun i => L (σ i))) : Field L := fun p => U (tb σ p.1, σ.symm p.2)

def tfHom : Field (fun i => L (σ i)) →* Field L where
  toFun := tf σ
  map_one' := rfl
  map_mul' _ _ := rfl

theorem tf_cont : Continuous (tf (L := L) σ) := continuous_pi fun _ => continuous_apply _

theorem tf_surj : Function.Surjective (tf (L := L) σ) := fun U => ⟨fun p => U ((tb σ).symm p.1, σ p.2), by
  funext p
  change U ((tb σ).symm (tb σ p.1), σ (σ.symm p.2)) = U p
  rw [Equiv.symm_apply_apply, Equiv.apply_symm_apply]⟩

theorem plaq_tf (U : Field (fun i => L (σ i))) (z : Box L) (i j : Fin 4) :
    plaq (tf σ U) z (σ i) (σ j) = plaq U (tb σ z) i j := by
  change U (tb σ z, σ.symm (σ i)) * U (tb σ (z + e (σ i)), σ.symm (σ j)) * (U (tb σ (z + e (σ j)), σ.symm (σ i)))⁻¹ *
    (U (tb σ z, σ.symm (σ j)))⁻¹ = _
  rw [tb_add, tb_add, tb_e, tb_e, Equiv.symm_apply_apply, Equiv.symm_apply_apply]
  rfl

variable [∀ i, NeZero (L i)]

theorem tf_mp : MeasurePreserving (tf (L := L) σ) (links fun i => L (σ i)) (links L) := by
  haveI : Measure.IsHaarMeasure (links L) := by unfold links; infer_instance
  haveI : Measure.IsHaarMeasure (links fun i => L (σ i)) := by unfold links; infer_instance
  exact MonoidHom.measurePreserving (f := tfHom σ) (tf_cont σ) (tf_surj σ) (by rw [measure_univ, measure_univ])

theorem Z_perm (h : ∀ (b : Bool) (U : Field fun i => L (σ i)), action b (tf σ U) = action b U) (b : Bool) (β : ℝ) :
    Z (fun i => L (σ i)) b β = Z L b β := by
  unfold Z
  have hc : Continuous fun U : Field L => Real.exp (-β * action b U) :=
    Real.continuous_exp.comp (continuous_const.mul (continuous_action b))
  rw [← (tf_mp (L := L) σ).map_eq, integral_map (tf_cont σ).measurable.aemeasurable hc.aestronglyMeasurable]
  simp only [h]

/-- The exchange of the first two directions. -/
def sw : Equiv.Perm (Fin 4) := Equiv.swap 0 1

theorem action_sw (b : Bool) (U : Field fun i => L (sw i)) : action b (tf sw U) = action b U := by
  unfold action
  rw [← (tb (L := L) sw).sum_comp]
  refine Finset.sum_congr rfl fun z _ => ?_
  rw [six (fun i j => 1 - sign b z i j * a0 (plaq (tf sw U) z i j)),
    six (fun i j => 1 - sign b (tb sw z) i j * a0 (plaq U (tb sw z) i j))]
  have p01 : plaq (tf sw U) z 0 1 = (plaq U (tb sw z) 0 1)⁻¹ := by rw [← plaq_inv]; exact plaq_tf sw U z 1 0
  have p02 : plaq (tf sw U) z 0 2 = plaq U (tb sw z) 1 2 := plaq_tf sw U z 1 2
  have p03 : plaq (tf sw U) z 0 3 = plaq U (tb sw z) 1 3 := plaq_tf sw U z 1 3
  have p12 : plaq (tf sw U) z 1 2 = plaq U (tb sw z) 0 2 := plaq_tf sw U z 0 2
  have p13 : plaq (tf sw U) z 1 3 = plaq U (tb sw z) 0 3 := plaq_tf sw U z 0 3
  have p23 : plaq (tf sw U) z 2 3 = plaq U (tb sw z) 2 3 := plaq_tf sw U z 2 3
  have s01 : sign b (tb sw z) 0 1 = sign b z 0 1 := by
    rw [sign_01, sign_01]
    refine if_congr ⟨fun h => ⟨h.1, ?_, ?_⟩, fun h => ⟨h.1, ?_, ?_⟩⟩ rfl rfl
    · exact h.2.2
    · exact h.2.1
    · exact h.2.2
    · exact h.2.1
  have s23 : sign b (tb sw z) 2 3 = sign b z 2 3 := by
    rw [sign_23, sign_23]
    refine if_congr ⟨fun h => ⟨?_, ?_⟩, fun h => ⟨?_, ?_⟩⟩ rfl rfl
    · exact h.1
    · exact h.2
    · exact h.1
    · exact h.2
  rw [p01, p02, p03, p12, p13, p23, a0_inv, s01, s23]
  rw [sign_other b z (i := 0) (j := 2) (by decide) (by decide), sign_other b z (i := 0) (j := 3) (by decide) (by decide),
    sign_other b z (i := 1) (j := 2) (by decide) (by decide), sign_other b z (i := 1) (j := 3) (by decide) (by decide),
    sign_other b (tb sw z) (i := 0) (j := 2) (by decide) (by decide), sign_other b (tb sw z) (i := 0) (j := 3) (by decide) (by decide),
    sign_other b (tb sw z) (i := 1) (j := 2) (by decide) (by decide), sign_other b (tb sw z) (i := 1) (j := 3) (by decide) (by decide)]
  ring
end Swap

/-! ### Boxes -/

/-- The sides of the box. -/
def bx (x y l : ℕ) : Fin 4 → ℕ := ![x, y, l, l]

instance bx_ne (x y l : ℕ) [hx : NeZero x] [hy : NeZero y] [hl : NeZero l] (i : Fin 4) : NeZero (bx x y l i) := by
  fin_cases i
  · exact hx
  · exact hy
  · exact hl
  · exact hl

theorem Z_swap (x y l : ℕ) [NeZero x] [NeZero y] [NeZero l] (b : Bool) (β : ℝ) : Z (bx x y l) b β = Z (bx y x l) b β := by
  rw [← Z_perm (L := bx x y l) sw action_sw b β]
  refine Z_congr ?_ b β
  funext i; fin_cases i <;> rfl

instance sl_ne (y l : ℕ) [hy : NeZero y] [hl : NeZero l] (i : Fin 3) : NeZero ((![y, l, l] : Fin 3 → ℕ) i) := by
  fin_cases i
  · exact hy
  · exact hl
  · exact hl

theorem Z_sd (m y l : ℕ) [NeZero y] [NeZero l] (b : Bool) (β : ℝ) : Z (bx (m+2) y l) b β = Z (sd (m+2) ![y, l, l]) b β :=
  Z_congr rfl b β

/-! ### The spectrum -/

variable {β ε : ℝ}

theorem spec_a (hβ : 0 ≤ β) (y l : ℕ) [NeZero y] [NeZero l] : ∃ (ι : Type) (lam : ι → ℝ), (∀ j, 0 ≤ lam j) ∧
    (Summable fun j => lam j ^ 2) ∧ ∀ m : ℕ, HasSum (fun j => lam j ^ (m+2)) (Z (bx (m+2) y l) false β) := by
  obtain ⟨ι, lam, h1, h2, h3⟩ := trace_formula (ker_good (M := ![y, l, l]) hβ)
  refine ⟨ι, lam, h1, h2, fun m => ?_⟩
  have h4 : Z (bx (m+2) y l) false β = loop (spm ![y, l, l]) (ker β) m := by rw [Z_sd, Z_slices hβ]; rfl
  rw [h4]; exact h3 m

theorem spec_half (hβ : 0 ≤ β) (hε : ε = 1 ∨ ε = -1) (y l : ℕ) [NeZero y] [NeZero l] : ∃ (ι : Type) (lam : ι → ℝ),
    (∀ j, 0 ≤ lam j) ∧ (Summable fun j => lam j ^ 2) ∧
      ∀ m : ℕ, HasSum (fun j => lam j ^ (m+2)) ((Z (bx (m+2) y l) false β + ε * Z (bx (m+2) y l) true β) / 2) := by
  have h := ker_good (M := ![y, l, l]) hβ
  obtain ⟨ι, lam, h1, h2, h3⟩ := trace_formula (half_good h flip_mp flip_flip ker_flip hε)
  refine ⟨ι, lam, h1, h2, fun m => ?_⟩
  have h4 : (Z (bx (m+2) y l) false β + ε * Z (bx (m+2) y l) true β) / 2 = loop (spm ![y, l, l]) (half (ker β) flip ε) m := by
    rw [loop_half h flip_mp flip_flip ker_flip hε m, Z_sd, Z_sd, Z_slices hβ, Z_slices hβ]; rfl
  rw [h4]; exact h3 m

theorem top_exists {ι : Type} {lam : ι → ℝ} (h0 : ∀ j, 0 ≤ lam j) (hs : Summable fun j => lam j ^ 2) {j0 : ι} (hj : lam j0 ≠ 0) :
    ∃ top, Spectrum lam top := by
  have hp : 0 < lam j0 := lt_of_le_of_ne (h0 j0) hj.symm
  have h1 := hs.tendsto_cofinite_zero.eventually (gt_mem_nhds (show 0 < lam j0 ^ 2 by positivity))
  have h2 : {j | ¬ lam j ^ 2 < lam j0 ^ 2}.Finite := h1
  obtain ⟨top, ht, hm⟩ := h2.toFinset.exists_max_image lam ⟨j0, by simp⟩
  have h3 : lam j0 ≤ lam top := hm j0 (by simp)
  refine ⟨top, ⟨hp.trans_le h3, h0, fun j => ?_, hs⟩⟩
  by_cases hq : lam j ^ 2 < lam j0 ^ 2
  · exact (lt_of_pow_lt_pow_left₀ 2 hp.le hq).le.trans h3
  · exact hm j (by simpa using hq)

/-- The partition function with the sign `ε` on the boxes `(x, y, l, l)`. -/
def Abox (l : ℕ) (ε β : ℝ) (x y : ℕ) : ℝ :=
  if h : x ≠ 0 ∧ y ≠ 0 ∧ l ≠ 0 then
    haveI : NeZero x := ⟨h.1⟩
    haveI : NeZero y := ⟨h.2.1⟩
    haveI : NeZero l := ⟨h.2.2⟩
    (Z (bx x y l) false β + ε * Z (bx x y l) true β) / 2
  else 0

theorem Abox_eq (l : ℕ) (ε β : ℝ) (x y : ℕ) [hx : NeZero x] [hy : NeZero y] [hl : NeZero l] :
    Abox l ε β x y = (Z (bx x y l) false β + ε * Z (bx x y l) true β) / 2 := by
  unfold Abox
  rw [dif_pos ⟨hx.out, hy.out, hl.out⟩]

theorem Abox_symm (l : ℕ) (ε β : ℝ) (x y : ℕ) : Abox l ε β x y = Abox l ε β y x := by
  by_cases h : x ≠ 0 ∧ y ≠ 0 ∧ l ≠ 0
  · haveI : NeZero x := ⟨h.1⟩
    haveI : NeZero y := ⟨h.2.1⟩
    haveI : NeZero l := ⟨h.2.2⟩
    rw [Abox_eq, Abox_eq, Z_swap x y l, Z_swap x y l]
  · unfold Abox
    rw [dif_neg h, dif_neg fun h' => h ⟨h'.2.1, h'.1, h'.2.2⟩]

/-- **The boxes (x, y) form a strip**: hypothesis of the criterion. -/
theorem strip (hβ : 0 ≤ β) (hε : ε = 1 ∨ ε = -1) (l : ℕ) [NeZero l] {x0 y0 : ℕ} (hx0 : 2 ≤ x0) (hy0 : 2 ≤ y0)
    (hne : Abox l ε β x0 y0 ≠ 0) : Strip (Abox l ε β) := by
  have spec0 : ∀ y, 2 ≤ y → ∃ (ι : Type) (lam : ι → ℝ), (∀ j, 0 ≤ lam j) ∧ (Summable fun j => lam j ^ 2) ∧
      ∀ x, 2 ≤ x → HasSum (fun j => lam j ^ x) (Abox l ε β x y) := by
    intro y hy
    haveI : NeZero y := ⟨by omega⟩
    obtain ⟨ι, lam, h1, h2, h3⟩ := spec_half hβ hε y l
    refine ⟨ι, lam, h1, h2, fun x hx => ?_⟩
    obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hx
    rw [Abox_eq]; exact h3 m
  -- a circle with one number that is not zero has an eigenvalue that is not zero
  have ev : ∀ {y : ℕ} {ι : Type} {lam : ι → ℝ}, (∀ x, 2 ≤ x → HasSum (fun j => lam j ^ x) (Abox l ε β x y)) →
      (∃ x, 2 ≤ x ∧ Abox l ε β x y ≠ 0) → ∃ j, lam j ≠ 0 := by
    rintro y ι lam h3 ⟨x, hx, hn⟩
    by_contra hc
    push Not at hc
    refine hn ((h3 x hx).unique ?_)
    have h4 : (fun j => lam j ^ x) = fun _ => 0 := funext fun j => by rw [hc j, zero_pow (by omega)]
    rw [h4]; exact hasSum_zero
  have nz : ∀ y, 2 ≤ y → (∃ x, 2 ≤ x ∧ Abox l ε β x y ≠ 0) → ∀ x, 2 ≤ x → Abox l ε β x y ≠ 0 := by
    intro y hy hn x hx
    obtain ⟨ι, lam, h1, h2, h3⟩ := spec0 y hy
    obtain ⟨j, hj⟩ := ev h3 hn
    have h4 : 0 < lam j ^ x := pow_pos (lt_of_le_of_ne (h1 j) (Ne.symm hj)) x
    exact (h4.trans_le (le_hasSum (h3 x hx) j fun i _ => pow_nonneg (h1 i) x)).ne'
  refine ⟨fun x y _ _ => Abox_symm l ε β x y, fun y hy => ?_⟩
  obtain ⟨ι, lam, h1, h2, h3⟩ := spec0 y hy
  have h5 : Abox l ε β y0 y ≠ 0 := by
    rw [Abox_symm]; exact nz y0 hy0 ⟨x0, hx0, hne⟩ y hy
  obtain ⟨j, hj⟩ := ev h3 ⟨y0, hy0, h5⟩
  obtain ⟨top, ht⟩ := top_exists h1 h2 hj
  exact ⟨ι, lam, top, ht, fun x hx => (h3 x hx).tsum_eq.symm⟩

theorem double {ι : Type} {lam : ι → ℝ} (h1 : ∀ j, 0 ≤ lam j) {x : ℕ} {S T : ℝ} (h3 : HasSum (fun j => lam j ^ x) S)
    (h4 : HasSum (fun j => lam j ^ (2*x)) T) : T ≤ S ^ 2 := by
  have h6 : ∀ j, lam j ^ (2*x) ≤ lam j ^ x * S := fun j => by
    rw [two_mul, pow_add]
    exact mul_le_mul_of_nonneg_left (le_hasSum h3 j fun i _ => pow_nonneg (h1 i) _) (pow_nonneg (h1 j) _)
  rw [sq]
  exact hasSum_le h6 h4 (h3.mul_right _)

/-- Doubling of the time in class a. -/
theorem Z_double (hβ : 0 ≤ β) (x y l : ℕ) (hx : 2 ≤ x) [NeZero x] [NeZero y] [NeZero l] :
    Z (bx (2*x) y l) false β ≤ Z (bx x y l) false β ^ 2 := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hx
  obtain ⟨ι, lam, h1, h2, h3⟩ := spec_a hβ y l
  exact double h1 (h3 m) (h3 (2*m+2))

/-- Doubling of the time in a flux sector. -/
theorem Abox_double (hβ : 0 ≤ β) (hε : ε = 1 ∨ ε = -1) (x y l : ℕ) (hx : 2 ≤ x) [NeZero x] [NeZero y] [NeZero l] :
    Abox l ε β (2*x) y ≤ Abox l ε β x y ^ 2 := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hx
  obtain ⟨ι, lam, h1, h2, h3⟩ := spec_half hβ hε y l
  rw [Abox_eq, Abox_eq]
  exact double h1 (h3 m) (h3 (2*m+2))
end YMR110x
#print axioms YMR110x.strip
#print axioms YMR110x.Z_double
#print axioms YMR110x.Abox_double
