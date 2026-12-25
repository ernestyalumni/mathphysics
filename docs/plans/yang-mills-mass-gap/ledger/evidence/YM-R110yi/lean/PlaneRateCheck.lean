import PlaneRatePage
/-!
# YM-R110yi: a control of the page

`DecorrelatesAt` with `m = 13/10` is, by definition, the statement `Decorrelates` of `InfinitePage.lean`.  So the new definition differs from the
old one in the rate only.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory

theorem decorrelatesAt_old (l : ℕ) (μ : Measure ZField) (w : ℕ) : DecorrelatesAt l μ w (13/10) = Decorrelates l μ w := rfl

end OnePage
#print axioms OnePage.decorrelatesAt_old
