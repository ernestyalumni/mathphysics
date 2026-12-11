import AxisCost
import SeedAllWidths
import WideTori

/-! The actual R112 predicate on all natural arguments. Handles a zero on
any axis and retains the original logarithm on every positive rectangle. -/
set_option autoImplicit false
noncomputable section
namespace YMA08
open YMA07 YMFormal
open scoped Classical

def rect (a b c d : ℕ) : Box := ![a,b,c,d]

theorem rect_pos {a b c d : ℕ} : PositiveBox (rect a b c d) ↔ 0<a ∧ 0<b ∧ 0<c ∧ 0<d := by
  constructor
  · intro h; exact ⟨h 0,h 1,h 2,h 3⟩
  · rintro ⟨ha,hb,hc,hd⟩ i; fin_cases i <;> assumption

def extend (g : Box → ℝ) (x : Box) : ℝ := if PositiveBox x then g x else 0

def lifted (Z : Box → ℝ) (a b c d : ℕ) : ℝ :=
  extend (fun x => Real.log (Z x)) (rect a b c d)

theorem pos_double_iff (x : Box) (i : Fin 4) : PositiveBox (sideDouble i x) ↔ PositiveBox x := by
  refine ⟨?_,positive_double x i⟩
  intro h k
  by_cases eq : k=i
  · subst k; have t := h i; simpa [sideDouble] using t
  · simpa [sideDouble,eq] using h k

private theorem double0 (a b c d : ℕ) : sideDouble 0 (rect a b c d) = rect (2*a) b c d := by
  funext i; fin_cases i <;> rfl

private theorem double2 (a b c d : ℕ) : sideDouble 2 (rect a b c d) = rect a b (2*c) d := by
  funext i; fin_cases i <;> rfl

private theorem double3 (a b c d : ℕ) : sideDouble 3 (rect a b c d) = rect a b c (2*d) := by
  funext i; fin_cases i <;> rfl

theorem extended_axis (Z : Box → ℝ) (zp : Positive Z) {i : Fin 4} (T : Along Z i) (x : Box) :
    let g := extend (fun y => Real.log (Z y))
    let p := sideCost g i x
    let r := sideCost g i (sideDouble i x)
    0 ≤ p ∧ r ≤ p ∧ (p ≤ 1/9 → r ≤ 29/50*p^2) := by
  by_cases hx : PositiveBox x
  · have hy := positive_double x i hx
    have hz := positive_double _ i hy
    simpa [sideCost,extend,hx,hy,hz] using one_axis Z zp T hx
  · have hy := (pos_double_iff x i).not.mpr hx
    have hz := (pos_double_iff (sideDouble i x) i).not.mpr hy
    simp [sideCost,extend,hx,hy,hz]

theorem lifted_first (Z : Box → ℝ) (zp : Positive Z) (T : Along Z 0) (a b c d : ℕ) :
    let F := lifted Z
    0 ≤ YMR112W.p1 F a b c d ∧ YMR112W.p1 F (2*a) b c d ≤ YMR112W.p1 F a b c d ∧
      (YMR112W.p1 F a b c d ≤ 1/9 → YMR112W.p1 F (2*a) b c d ≤ 29/50*(YMR112W.p1 F a b c d)^2) := by
  simpa only [sideCost,double0,YMR112W.p1,lifted] using extended_axis Z zp T (rect a b c d)

theorem lifted_third (Z : Box → ℝ) (zp : Positive Z) (T : Along Z 2) (a b d : ℕ) :
    YMR118.Tr (fun l => lifted Z a b l d) := by
  constructor
  · intro l
    simpa only [YMR118.cost,sideCost,double2,lifted] using (extended_axis Z zp T (rect a b l d)).1
  · intro l
    simpa only [YMR118.cost,sideCost,double2,lifted] using (extended_axis Z zp T (rect a b l d)).2.2

theorem lifted_fourth (Z : Box → ℝ) (zp : Positive Z) (T : Along Z 3) (a b c : ℕ) :
    YMR118.Tr (fun l => lifted Z a b c l) := by
  constructor
  · intro l
    simpa only [YMR118.cost,sideCost,double3,lifted] using (extended_axis Z zp T (rect a b c l)).1
  · intro l
    simpa only [YMR118.cost,sideCost,double3,lifted] using (extended_axis Z zp T (rect a b c l)).2.2

def Swap (Z : Box → ℝ) (i : Fin 4) : Prop := ∀ x, PositiveBox x → Z (x ∘ Equiv.swap 0 i) = Z x

private theorem perm_pos (x : Box) (σ : Equiv.Perm (Fin 4)) :
    PositiveBox (x ∘ σ) ↔ PositiveBox x := by
  refine ⟨fun h k => ?_,fun h k => h (σ k)⟩
  simpa only [Function.comp_apply,Equiv.apply_symm_apply] using h (σ.symm k)

theorem extended_swap (Z : Box → ℝ) (i : Fin 4) (h : Swap Z i) (x : Box) :
    extend (fun y => Real.log (Z y)) (x ∘ Equiv.swap 0 i) = extend (fun y => Real.log (Z y)) x := by
  by_cases hx : PositiveBox x
  · simp [extend,hx,(perm_pos _ _).2 hx,h x hx]
  · simp [extend,hx,(perm_pos _ _).not.mpr hx]

theorem first_second (Z : Box → ℝ) (h : Swap Z 1) (a b c d : ℕ) :
    lifted Z a b c d = lifted Z b a c d := by
  have eq : rect a b c d ∘ Equiv.swap 0 1 = rect b a c d := by funext i; fin_cases i <;> rfl
  simpa only [lifted,eq] using (extended_swap Z 1 h (rect a b c d)).symm

/-- All six fields are assembled from the positive original log partition,
the transpositions, and just one positive transfer axis. -/
theorem r112_hyp (Z : Box → ℝ) (zp : Positive Z) (T : Along Z 0)
    (s12 : Swap Z 1) (s13 : Swap Z 2) (s14 : Swap Z 3) : YMR112W.Hyp (lifted Z) where
  symm12 := first_second Z s12
  symm13 := by
    intro a b c d
    have eq : rect a b c d ∘ Equiv.swap 0 2 = rect c b a d := by funext i; fin_cases i <;> rfl
    simpa only [lifted,eq] using (extended_swap Z 2 s13 (rect a b c d)).symm
  symm14 := by
    intro a b c d
    have eq : rect a b c d ∘ Equiv.swap 0 3 = rect d b c a := by funext i; fin_cases i <;> rfl
    simpa only [lifted,eq] using (extended_swap Z 3 s14 (rect a b c d)).symm
  nonneg := fun a b c d => (lifted_first Z zp T a b c d).1
  mono := fun a b c d => (lifted_first Z zp T a b c d).2.1
  sharp := fun a b c d => (lifted_first Z zp T a b c d).2.2

#print axioms lifted_third
#print axioms lifted_fourth
#print axioms r112_hyp
end YMA08
end
