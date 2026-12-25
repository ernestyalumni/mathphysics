import RareFour
/-!
# YM-GLUE8L: the cells of a four-dimensional torus

* `cyc a b`: the distance of two points of a cycle.  `torus n`: the cells of a torus with `n i` cells in the direction `i`; the distance of two cells
  is the largest distance of their coordinates.
* `card_ball_torus`, `card_shell_torus`: at most `(2 r + 1) ^ 4` cells within distance `r`, and at most `5 ^ 4 - 3 ^ 4 = 544` at distance exactly 2.
* `cell1`, `cell1_succ`: a cycle of `n * L` points is cut into `n` cells of `L` points; neighbors lie in the same cell or in neighboring cells.
-/
set_option autoImplicit false
noncomputable section
open Finset

namespace Rare

/-- The distance of two points of a cycle. -/
def cyc {n : ℕ} (a b : ZMod n) : ℕ := (a - b).valMinAbs.natAbs

theorem cyc_self {n : ℕ} (a : ZMod n) : cyc a a = 0 := by
  rw [cyc, sub_self, ZMod.valMinAbs_zero, Int.natAbs_zero]

theorem cyc_symm {n : ℕ} (a b : ZMod n) : cyc a b = cyc b a := by
  rw [cyc, cyc, ← ZMod.natAbs_valMinAbs_neg, neg_sub]

theorem cyc_tri {n : ℕ} (a b c : ZMod n) : cyc a c ≤ cyc a b + cyc b c := by
  have h := ZMod.natAbs_valMinAbs_add_le (a - b) (b - c)
  rw [sub_add_sub_cancel] at h
  exact h.trans (Int.natAbs_add_le _ _)

/-- The cells of a torus of dimension 4 with `n i` cells in the direction `i`. -/
def torus (n : Fin 4 → ℕ) : Cells (∀ i, ZMod (n i)) where
  d u v := univ.sup fun i => cyc (u i) (v i)
  self v := by
    refine Nat.le_zero.1 (Finset.sup_le fun i _ => ?_)
    exact (cyc_self (v i)).le
  symm u v := by
    congr 1
    funext i
    exact cyc_symm _ _
  tri u v w := Finset.sup_le fun i _ => (cyc_tri _ (v i) _).trans
    (add_le_add (le_sup (f := fun i => cyc (u i) (v i)) (mem_univ i)) (le_sup (f := fun i => cyc (v i) (w i)) (mem_univ i)))

theorem torus_le {n : Fin 4 → ℕ} {u v : ∀ i, ZMod (n i)} {r : ℕ} : (torus n).d u v ≤ r ↔ ∀ i, cyc (u i) (v i) ≤ r := by
  rw [torus, Finset.sup_le_iff]
  exact ⟨fun h i => h i (mem_univ i), fun h i _ => h i⟩

theorem card_cyc_le {n : ℕ} [NeZero n] (a : ZMod n) (r : ℕ) : (univ.filter fun b : ZMod n => cyc a b ≤ r).card ≤ 2 * r + 1 := by
  have h : (univ.filter fun b : ZMod n => cyc a b ≤ r).card ≤ (Finset.Icc (-(r : ℤ)) r).card := by
    refine card_le_card_of_injOn (fun b => (a - b).valMinAbs) (fun b hb => ?_) (fun b _ c _ hbc => ?_)
    · have h1 : cyc a b ≤ r := (mem_filter.1 (mem_coe.1 hb)).2
      unfold cyc at h1
      change (a - b).valMinAbs ∈ (↑(Finset.Icc (-(r : ℤ)) r) : Set ℤ)
      rw [mem_coe, mem_Icc]
      constructor <;> omega
    · exact sub_right_injective (ZMod.injective_valMinAbs hbc)
  refine h.trans ?_
  rw [Int.card_Icc]
  omega

theorem card_cyc_two {n : ℕ} [NeZero n] (a : ZMod n) : (univ.filter fun b : ZMod n => cyc a b = 2).card ≤ 2 := by
  have h : (univ.filter fun b : ZMod n => cyc a b = 2).card ≤ ({-2, 2} : Finset ℤ).card := by
    refine card_le_card_of_injOn (fun b => (a - b).valMinAbs) (fun b hb => ?_) (fun b _ c _ hbc => ?_)
    · have h1 : cyc a b = 2 := (mem_filter.1 (mem_coe.1 hb)).2
      unfold cyc at h1
      change (a - b).valMinAbs ∈ (↑({-2, 2} : Finset ℤ) : Set ℤ)
      rw [mem_coe, mem_insert, mem_singleton]
      omega
    · exact sub_right_injective (ZMod.injective_valMinAbs hbc)
  exact h.trans (by decide)

theorem card_cyc_step {n : ℕ} [NeZero n] (a : ZMod n) :
    (univ.filter fun b : ZMod n => cyc a b ≤ 2).card ≤ (univ.filter fun b : ZMod n => cyc a b ≤ 1).card + 2 := by
  have h : (univ.filter fun b : ZMod n => cyc a b ≤ 2) ⊆ (univ.filter fun b => cyc a b ≤ 1) ∪ (univ.filter fun b => cyc a b = 2) := fun b hb => by
    have h1 := (mem_filter.1 hb).2
    rcases Nat.lt_or_ge (cyc a b) 2 with h2 | h2
    · exact mem_union_left _ (mem_filter.2 ⟨mem_univ _, by omega⟩)
    · exact mem_union_right _ (mem_filter.2 ⟨mem_univ _, by omega⟩)
  exact (card_le_card h).trans ((card_union_le _ _).trans (Nat.add_le_add_left (card_cyc_two a) _))

variable {n : Fin 4 → ℕ} [∀ i, NeZero (n i)]

theorem ball_torus (v : ∀ i, ZMod (n i)) (r : ℕ) :
    (torus n).ball v r = Fintype.piFinset fun i => univ.filter fun b => cyc (v i) b ≤ r := by
  ext u
  rw [mem_ball, torus_le, Fintype.mem_piFinset]
  exact ⟨fun h i => mem_filter.2 ⟨mem_univ _, h i⟩, fun h i => (mem_filter.1 (h i)).2⟩

theorem card_ball_torus (v : ∀ i, ZMod (n i)) (r : ℕ) : ((torus n).ball v r).card ≤ (2 * r + 1) ^ 4 := by
  rw [ball_torus, Fintype.card_piFinset]
  calc ∏ i, (univ.filter fun b : ZMod (n i) => cyc (v i) b ≤ r).card ≤ ∏ _i : Fin 4, (2 * r + 1) :=
        Finset.prod_le_prod' fun i _ => card_cyc_le _ _
    _ = (2 * r + 1) ^ 4 := by rw [Finset.prod_const, card_univ, Fintype.card_fin]

private theorem shell_num {a b A B k m : ℕ} (h1 : b ≤ a + 2) (h2 : a ≤ 3) (h3 : B ≤ A + k) (h4 : B ≤ m) : b * B ≤ a * A + (2 * m + 3 * k) :=
  calc b * B ≤ (a + 2) * B := Nat.mul_le_mul_right B h1
    _ = a * B + 2 * B := by ring
    _ ≤ a * (A + k) + 2 * m := Nat.add_le_add (Nat.mul_le_mul_left a h3) (Nat.mul_le_mul_left 2 h4)
    _ = a * A + (2 * m + a * k) := by ring
    _ ≤ a * A + (2 * m + 3 * k) := Nat.add_le_add_left (Nat.add_le_add_left (Nat.mul_le_mul_right k h2) _) _

theorem card_shell_torus (v : ∀ i, ZMod (n i)) : ((torus n).shell v 2).card ≤ 544 := by
  have hs : (torus n).ball v 1 ⊆ (torus n).ball v 2 := fun u hu => mem_ball.2 ((mem_ball.1 hu).trans (by norm_num))
  have e : (torus n).shell v 2 = (torus n).ball v 2 \ (torus n).ball v 1 := by
    ext u
    rw [mem_shell, mem_sdiff, mem_ball, mem_ball]
    omega
  obtain ⟨c, hc⟩ : ∃ c : ℕ → Fin 4 → ℕ, c = fun r i => (univ.filter fun b : ZMod (n i) => cyc (v i) b ≤ r).card := ⟨_, rfl⟩
  have c1 : ∀ i, c 1 i ≤ 3 := fun i => by rw [hc]; exact card_cyc_le (v i) 1
  have c2 : ∀ i, c 2 i ≤ 5 := fun i => by rw [hc]; exact card_cyc_le (v i) 2
  have c3 : ∀ i, c 2 i ≤ c 1 i + 2 := fun i => by rw [hc]; exact card_cyc_step (v i)
  have b1 : ((torus n).ball v 1).card = c 1 0 * (c 1 1 * (c 1 2 * c 1 3)) := by
    rw [ball_torus, Fintype.card_piFinset, Fin.prod_univ_four, hc]
    ring
  have b2 : ((torus n).ball v 2).card = c 2 0 * (c 2 1 * (c 2 2 * c 2 3)) := by
    rw [ball_torus, Fintype.card_piFinset, Fin.prod_univ_four, hc]
    ring
  have m2 : c 2 2 * c 2 3 ≤ 25 := Nat.mul_le_mul (c2 2) (c2 3)
  have m3 : c 2 1 * (c 2 2 * c 2 3) ≤ 125 := Nat.mul_le_mul (c2 1) m2
  have s2 := shell_num (c3 2) (c1 2) (c3 3) (c2 3)
  have s1 := shell_num (c3 1) (c1 1) s2 m2
  have s0 := shell_num (c3 0) (c1 0) s1 m3
  rw [e, card_sdiff_of_subset hs, b1, b2]
  omega

/-! ### Cells of `L` points on a cycle -/

theorem cyc_le_one {m : ℕ} [NeZero m] {a b : ZMod m} (h : a = b ∨ a = b + 1) : cyc a b ≤ 1 := by
  rcases h with rfl | rfl
  · rw [cyc_self]
    exact zero_le_one
  · rw [cyc, add_sub_cancel_left, ZMod.valMinAbs_natAbs_eq_min]
    refine (min_le_left _ _).trans ?_
    rw [ZMod.val_one_eq_one_mod]
    exact Nat.mod_le _ _

/-- The cell of a point of the cycle with `m * L` points: there are `m` cells of `L` points. -/
def cell1 (m L : ℕ) (x : ZMod (m * L)) : ZMod m := ((x.val / L : ℕ) : ZMod m)

theorem cell1_succ (m L : ℕ) [NeZero m] [NeZero L] (x : ZMod (m * L)) : cyc (cell1 m L (x + 1)) (cell1 m L x) ≤ 1 := by
  have L0 : 0 < L := Nat.pos_of_ne_zero (NeZero.ne L)
  have hx : x.val < m * L := ZMod.val_lt x
  have hv : (x + 1).val = (x.val + 1) % (m * L) := by rw [ZMod.val_add, ZMod.val_one_eq_one_mod, Nat.add_mod_mod]
  have e1 : cell1 m L (x + 1) = (((x.val + 1) / L : ℕ) : ZMod m) := by
    rw [cell1, hv]
    rcases Nat.lt_or_ge (x.val + 1) (m * L) with h | h
    · rw [Nat.mod_eq_of_lt h]
    · have h2 : x.val + 1 = m * L := by omega
      rw [h2, Nat.mod_self, Nat.zero_div, Nat.mul_div_cancel _ L0, Nat.cast_zero, ZMod.natCast_self]
  refine cyc_le_one ?_
  rw [e1, Nat.succ_div, cell1]
  split_ifs
  · right
    push_cast
    rfl
  · left
    rw [add_zero]

end Rare
