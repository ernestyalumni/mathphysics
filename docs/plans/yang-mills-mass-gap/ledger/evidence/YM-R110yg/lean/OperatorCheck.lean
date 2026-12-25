import OperatorPage
import Transfer
import KernelOp
/-!
# YM-R110yg: the definitions of `OperatorPage.lean` are those of the proof files

Each definition of the page is the definition of `Slices.lean`, `Kernels.lean` or `KernelOp.lean` with another name, for the slice
`![y, l, l]`.  All proofs are `rfl`.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory

variable {y l : ℕ}

theorem minusOne_eq : minusOne = YMR110x.neg := rfl

theorem sliceStep_eq (i : Fin 3) : sliceStep (y := y) (l := l) i = YMR110x.e3 (M := ![y, l, l]) i := rfl

theorem slicePlaq_eq (V : SliceField y l) (s : Place y l) (i j : Fin 3) :
    slicePlaq V s i j = YMR110x.plaq3 (M := ![y, l, l]) V s i j := rfl

theorem sliceSign_eq (s : Place y l) (i j : Fin 3) : sliceSign s i j = YMR110x.sign3 (M := ![y, l, l]) s i j := rfl

theorem sliceGauge_eq (g : Place y l → SU2) (V : SliceField y l) : sliceGauge g V = YMR110x.gact (M := ![y, l, l]) g V := rfl

theorem centerFlip_eq (V : SliceField y l) : centerFlip V = YMR110x.flip (M := ![y, l, l]) V := rfl

variable [NeZero y] [NeZero l]

theorem inside_eq (V : SliceField y l) : inside V = YMR110x.ins (M := ![y, l, l]) V := rfl

theorem between_eq (V W : SliceField y l) : between V W = YMR110x.dis (M := ![y, l, l]) V W := rfl

theorem sliceMeasure_eq : sliceMeasure y l = YMR110x.spm ![y, l, l] := rfl

theorem transferKernel_eq (β : ℝ) (V W : SliceField y l) : transferKernel β V W = YMR110x.ker (M := ![y, l, l]) β V W := rfl

theorem sectorKernel_eq (β ε : ℝ) : sectorKernel (y := y) (l := l) β ε =
    YMR110x.half (YMR110x.ker (M := ![y, l, l]) β) (YMR110x.flip (M := ![y, l, l])) ε := rfl

theorem isKernelOp_iff {Ω : Type} [MeasurableSpace Ω] (μ : Measure Ω) (k : Ω → Ω → ℝ) (T : Lp ℝ 2 μ →L[ℝ] Lp ℝ 2 μ) :
    IsKernelOp μ k T ↔ YMR110x.KernelOp μ k T := Iff.rfl

end OnePage
