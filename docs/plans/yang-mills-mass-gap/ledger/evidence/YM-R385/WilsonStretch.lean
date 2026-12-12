import TraceLimit
import NativePressure

set_option autoImplicit false
set_option maxHeartbeats 1800000

noncomputable section
namespace YMR385
open YMR134 YMR165 YMR168 Real Filter
open scoped Topology

open YM

variable (G : Gauge) {β : ℝ} {m n x y z h l : ℕ} {c : ℝ}

/-- This common term is defined using only finite Wilson integrals. -/
def finiteTerm (G : Gauge) (β : ℝ) (m l : ℕ) : ℝ :=
  log (wilson G β (2*m) m (2*m) (2*m)) -
    ((2*m:ℕ):ℝ) / l * log (wilson G β l m (2*m) (2*m))

def timeCost (G : Gauge) (β : ℝ) (h x y z : ℕ) : ℝ :=
  2 * log (wilson G β h x y z) - log (wilson G β (2*h) x y z)

theorem wilson_finite (hb : 0 ≤ β) (hm : 0 < m) (hl : 2*m ≤ l)
    (hh : m ≤ h) (hx : 2*m ≤ x) (hy : 2*m ≤ y) (hz : 2*m ≤ z) :
    0 ≤ finiteTerm G β m l ∧ finiteTerm G β m l ≤ kappa G β m ∧
    0 ≤ timeCost G β h x y z ∧
    timeCost G β h x y z ≤ finiteTerm G β m l +
      product m x y z * (kappa G β m - finiteTerm G β m l) := by
  have M := wilson_axes G hb
  have S : Symmetry (logarithm G β) := (wilson_symmetry G β).logBox
  have lp : 0 < l := by omega
  exact ⟨retained_nn M hm hl, retained_le S M hm lp,
    rectangle_finite S M hm lp hh hx hy hz⟩

theorem wilson_common_bounds (hb : 0 ≤ β) (hm : 0 < m) :
    0 ≤ common (logarithm G β) m ∧ common (logarithm G β) m ≤ kappa G β m :=
  common_bounds (wilson_symmetry G β).logBox (wilson_axes G hb) hm

theorem wilson_common (hb : 0 ≤ β) (hm : 0 < m)
    (hh : m ≤ h) (hx : 2*m ≤ x) (hy : 2*m ≤ y) (hz : 2*m ≤ z)
    (hc : c ≤ common (logarithm G β) m) :
    0 ≤ timeCost G β h x y z ∧
    timeCost G β h x y z ≤ c + product m x y z * (kappa G β m - c) :=
  rectangle_common (wilson_symmetry G β).logBox (wilson_axes G hb) hm hh hx hy hz hc

theorem wilson_density (hb : 0 ≤ β) (hm : 0 < m)
    (hh : m ≤ h) (hn : m ≤ n) (hc : c ≤ common (logarithm G β) m) :
    0 ≤ timeCost G β h (2*n) (2*n) (2*n) / (2*(n:ℝ))^3 ∧
    timeCost G β h (2*n) (2*n) (2*n) / (2*(n:ℝ))^3 ≤
      c / (2*(n:ℝ))^3 + (kappa G β m - c) / (m:ℝ)^3 :=
  density_common (wilson_symmetry G β).logBox (wilson_axes G hb) hm hh hn hc

/-- Use separate bounds on the common term and short cost.
The factor of two in the error survives three spatial enlargements. -/
theorem wilson_price {p D : ℝ} (hb : 0 ≤ β) (hm : 0 < m)
    (hh : m ≤ h) (hn : m ≤ n)
    (upper : kappa G β m ≤ p + D)
    (lower : p - D ≤ common (logarithm G β) m) :
    timeCost G β h (2*n) (2*n) (2*n) / (2*(n:ℝ))^3 ≤
      (p-D) / (2*(n:ℝ))^3 + 2*D / (m:ℝ)^3 := by
  have a := (wilson_density G hb hm hh hn lower).2
  refine a.trans ?_
  gcongr
  linarith only [upper]

#print axioms wilson_finite
#print axioms wilson_common_bounds
#print axioms wilson_common
#print axioms wilson_density
#print axioms wilson_price

end YMR385
end
