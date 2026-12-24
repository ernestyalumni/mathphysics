import OnePage
import Main
/-!
# YM-R110x: the statement on one page is the statement of `Main.lean`

The definitions of `OnePage.lean` are those of `Box.lean`, `Transfer.lean` and `Criterion.lean` (the first eight by `rfl`),
and `OnePage.Theorem1 ↔ YM.Sheets.Theorem1`.  So `theorem1_onepage` is Theorem 1 from the two hypotheses of `Main.theorem1`, in the
terms of `OnePage.lean` alone.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology

theorem haar_eq : haar = YMR110x.haar := rfl
theorem a0_eq : a0 = YMR110x.a0 := rfl
theorem plaq_eq (L : Fin 4 → ℕ) : @plaq L = @YMR110x.plaq L := rfl
theorem sign_eq (L : Fin 4 → ℕ) : @sign L = @YMR110x.sign L := rfl
theorem action_eq (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] : action (L := L) = YMR110x.action (L := L) := rfl
theorem Z_eq (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] : Z L = YMR110x.Z L := rfl
theorem bx_eq : bx = YMR110x.bx := rfl
theorem Abox_eq : Abox = YMR110x.Abox := rfl

theorem Reads_iff (F : ℕ → ℕ → ℝ) (y : ℕ) {ι : Type} (lam : ι → ℝ) (top : ι) :
    Reads F y lam top ↔ YMR110x.Reads F y lam top :=
  ⟨fun h => ⟨⟨h.1.1, h.1.2.1, h.1.2.2.1, h.1.2.2.2⟩, h.2⟩,
    fun h => ⟨⟨h.1.top_pos, h.1.nonneg, h.1.le_top, h.1.summable⟩, h.2⟩⟩

theorem Theorem1_iff : Theorem1 ↔ YM.Sheets.Theorem1 := by
  unfold Theorem1 YM.Sheets.Theorem1
  simp only [Abox_eq, Reads_iff]

/-- Theorem 1 in the terms of `OnePage.lean`, from the two hypotheses. -/
theorem theorem1_onepage (hL : YM.Sheets.CoarseAll) (hS : YM.RG.HypothesisS YM.Sheets.sheetGroup) : Theorem1 :=
  Theorem1_iff.2 (YM.Sheets.theorem1 hL hS)

end OnePage
#print axioms OnePage.Theorem1_iff
#print axioms OnePage.theorem1_onepage
