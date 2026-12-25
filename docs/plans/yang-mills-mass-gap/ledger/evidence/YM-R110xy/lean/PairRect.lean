import PairCover
/-!
# YM-R110xy: the rectangular covers

`C = Z_(m₀) × Z_(m₁)`, `m₀ = k₀ q₀`, `m₁ = k₁ q₁`.  The translations by `q₀` in direction 1 and by `q₁` in direction 2 cut the
copies into `q₀ q₁` components.  `rect_formula`: for every choice `B` of classes there are commuting holonomies for which the
weight of the sector is

    KK * ∏ p, Z_(class of B p) (k₀ n, k₁ n; n, n)   at the coupling β / (m₀ m₁).

With `m₀ = m₁ = 2c` this contains all sectors of YM-R110t and YM-R110x: (S, T, q₃, q₄): one box `(2c, 2c)`; (S², T, ..): two
boxes `(c, 2c)`, both in class a, both in class b, or one of each; (1, 1, ..): `4c²` cubes.  `c` may be even.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors
open YM.Sheets (LL dmap dmE dmE_apply zval')
open YMR110x (Z)
open scoped BigOperators

section Split
variable {m k q : ℕ} [NeZero k] [NeZero q]

/-- `c = z + q d` with `0 ≤ z < q`; the digit is `-d`, so that a translation by `q` raises it. -/
def split (hm : m = k * q) : ZMod m ≃ ZMod q × ZMod k := by
  subst hm
  exact dmE.symm.trans ((Equiv.refl _).prodCongr (Equiv.neg _))

theorem dmap_digit (z : ZMod q) (d : ZMod k) : dmap q k z (d + 1) = dmap q k z d + (q : ZMod (k * q)) := by
  unfold YM.Sheets.dmap
  rcases zval' d with ⟨-, h1, h2⟩ | ⟨-, h1⟩
  · rw [h1, mul_zero, add_zero]
    have h5 : k * q = (d.val + 1) * q := by rw [h2]
    have h3 : z.val + q * d.val + q = z.val + k * q := by rw [h5]; ring
    have h4 : ((z.val + q * d.val : ℕ) : ZMod (k * q)) + (q : ZMod (k * q)) = ((z.val + k * q : ℕ) : ZMod (k * q)) := by
      rw [← h3]; exact (Nat.cast_add _ _).symm
    rw [h4, Nat.cast_add, ZMod.natCast_self, add_zero]
  · rw [h1]; push_cast; ring

theorem split_dmE (p : ZMod q × ZMod k) : split (k := k) (q := q) rfl (dmE p) = (p.1, -p.2) := by
  change ((dmE.symm (dmE p)).1, -(dmE.symm (dmE p)).2) = _
  rw [Equiv.symm_apply_apply]

theorem split_step (hm : m = k * q) (c : ZMod m) :
    (split hm (c - (q : ZMod m))).1 = (split hm c).1 ∧ (split hm (c - (q : ZMod m))).2 = (split hm c).2 + 1 := by
  subst hm
  obtain ⟨⟨z, d⟩, rfl⟩ := dmE.surjective c
  have h1 : dmE (z, d) - (q : ZMod (k * q)) = dmE (z, d - 1) := by
    rw [sub_eq_iff_eq_add]
    have h2 := dmap_digit z (d - 1)
    rw [sub_add_cancel] at h2
    exact h2
  rw [h1, split_dmE, split_dmE]
  exact ⟨rfl, by change -(d - 1) = -d + 1; ring⟩
end Split

variable {m₀ m₁ k₀ k₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero k₀] [NeZero k₁] [NeZero q₀] [NeZero q₁]

/-- The numbers of sheets. -/
def kr (k₀ k₁ : ℕ) : Fin 4 → ℕ | 0 => k₀ | 1 => k₁ | 2 => 1 | 3 => 1
instance (i : Fin 4) : NeZero (kr k₀ k₁ i) := by
  constructor
  match i with
  | 0 => exact NeZero.ne k₀
  | 1 => exact NeZero.ne k₁
  | 2 => exact one_ne_zero
  | 3 => exact one_ne_zero

theorem one1 (a b : ZMod 1) : a = b := Subsingleton.elim (α := Fin 1) a b

/-- The components and digits of the copies. -/
def dr (h₀ : m₀ = k₀ * q₀) (h₁ : m₁ = k₁ * q₁) : ZMod m₀ × ZMod m₁ ≃ (ZMod q₀ × ZMod q₁) × (∀ i, ZMod (kr k₀ k₁ i)) where
  toFun c := (((split h₀ c.1).1, (split h₁ c.2).1),
    fun | 0 => (split h₀ c.1).2 | 1 => (split h₁ c.2).2 | 2 => (0 : ZMod 1) | 3 => (0 : ZMod 1))
  invFun p := ((split h₀).symm (p.1.1, p.2 0), (split h₁).symm (p.1.2, p.2 1))
  left_inv c := Prod.ext ((split h₀).symm_apply_apply c.1) ((split h₁).symm_apply_apply c.2)
  right_inv p := by
    have e0 : (split h₀ ((split h₀).symm (p.1.1, (p.2 0 : ZMod k₀)))).1 = p.1.1 := by rw [Equiv.apply_symm_apply]
    have e1 : (split h₁ ((split h₁).symm (p.1.2, (p.2 1 : ZMod k₁)))).1 = p.1.2 := by rw [Equiv.apply_symm_apply]
    have e2 : (split h₀ ((split h₀).symm (p.1.1, (p.2 0 : ZMod k₀)))).2 = p.2 0 := by rw [Equiv.apply_symm_apply]
    have e3 : (split h₁ ((split h₁).symm (p.1.2, (p.2 1 : ZMod k₁)))).2 = p.2 1 := by rw [Equiv.apply_symm_apply]
    refine Prod.ext (Prod.ext e0 e1) (funext fun i => ?_)
    match i with
    | 0 => exact e2
    | 1 => exact e3
    | 2 => exact one1 _ _
    | 3 => exact one1 _ _

/-- The translations. -/
def sr (m₀ m₁ q₀ q₁ : ℕ) : Axis → ZMod m₀ × ZMod m₁
  | 0 => ((q₀ : ZMod m₀), 0)
  | 1 => (0, (q₁ : ZMod m₁))
  | 2 => 0
  | 3 => 0

theorem c1_r (h₀ : m₀ = k₀ * q₀) (h₁ : m₁ = k₁ * q₁) : C1 (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) := by
  rintro ⟨a, b⟩ i
  have s0 := split_step h₀ a
  have s1 := split_step h₁ b
  have a0 : (split h₀ (a - 0)).1 = (split h₀ a).1 := by rw [sub_zero]
  have b0 : (split h₁ (b - 0)).1 = (split h₁ b).1 := by rw [sub_zero]
  have a1 : (split h₀ (a - 0)).2 = (split h₀ a).2 + 0 := by rw [sub_zero, add_zero]
  have b1 : (split h₁ (b - 0)).2 = (split h₁ b).2 + 0 := by rw [sub_zero, add_zero]
  match i with
  | 0 => exact ⟨Prod.ext s0.1 b0, fun | 0 => s0.2 | 1 => b1 | 2 => one1 _ _ | 3 => one1 _ _⟩
  | 1 => exact ⟨Prod.ext a0 s1.1, fun | 0 => a1 | 1 => s1.2 | 2 => one1 _ _ | 3 => one1 _ _⟩
  | 2 => exact ⟨Prod.ext a0 b0, fun | 0 => a1 | 1 => b1 | 2 => one1 _ _ | 3 => one1 _ _⟩
  | 3 => exact ⟨Prod.ext a0 b0, fun | 0 => a1 | 1 => b1 | 2 => one1 _ _ | 3 => one1 _ _⟩

theorem c3_r (h₀ : m₀ = k₀ * q₀) (h₁ : m₁ = k₁ * q₁) : C3 (dr h₀ h₁) := fun _ => ⟨one1 _ _, one1 _ _⟩

/-- **All rectangular covers, with any choice of classes.** -/
theorem rect_formula (h₀ : m₀ = k₀ * q₀) (h₁ : m₁ = k₁ * q₁) (B : ZMod q₀ × ZMod q₁ → ZMod 2) (n : Side) (β : ℝ) :
    (∫ U in Good (comp (ZMod m₀ × ZMod m₁)) n {cov (dr h₀ h₁) (sr m₀ m₁ q₀ q₁) B}, bare β U
      ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) n) =
      KK (ZMod m₀ × ZMod m₁) n * ∏ p, Z (LL n (kr k₀ k₁)) (cls (B p)) (β / (m₀ * m₁)) := by
  rw [cover_formula (c1_r h₀ h₁) (c3_r h₀ h₁) β, Fintype.card_prod, ZMod.card, ZMod.card, Nat.cast_mul]
end YM.Pairs
#print axioms YM.Pairs.rect_formula
