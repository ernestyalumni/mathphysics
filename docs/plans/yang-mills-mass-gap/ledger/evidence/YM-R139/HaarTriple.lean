import ThermalError

/-! Take the common quadrature limit on a fixed finite torus. -/
set_option autoImplicit false
set_option maxHeartbeats 2800000
noncomputable section
namespace YMR139
open Filter YM YM.GraphWilson YMR134S
open scoped Topology BigOperators Classical

variable {H : Gauge} {β ε J z : ℝ} {a k j L M P n : ℕ}

def pair (β : ℝ) (a L M j : ℕ) (A : Pulse H n) :=
  (pairWord β a (j*L) M A A true).re

def fourth (β : ℝ) (a k L M P j : ℕ) (A : Pulse H n) :=
  (fourthWord β a k (j*L) M P A A true).re

theorem pair_tends (h : Fits a k (j*L) M P n) (β : ℝ) (A : Pulse H n) :
    Tendsto (fun l => measured h (graphSample (transverse n) H β l) (tag l A))
      atTop (𝓝 (pair β a L M j A)) := by
  exact Complex.continuous_re.continuousAt.tendsto.comp
    (h.pair_limit β (fun _ : Unit => A) () () true)

theorem reflected_bound (h : Fits a k (j*L) M P n) (A : Pulse H n)
    (b : fourth β a k L M P j A < J) :
    ∀ᶠ l in atTop, reflected h (graphSample (transverse n) H β l) (tag l A) ≤ J := by
  have t : Tendsto (fun l => reflected h (graphSample (transverse n) H β l) (tag l A))
      atTop (𝓝 (fourth β a k L M P j A)) :=
    Complex.continuous_re.continuousAt.tendsto.comp
      (h.fourth_limit β (fun _ : Unit => A) () () true)
  exact (t.eventually (gt_mem_nhds b)).mono fun _ hlt => le_of_lt hlt

/-- At each regulator the error is charged to real reflected ratios on
the three actual tours. No first moment or common asymptotic mean. -/
theorem haar_step {k₁ k₂ : ℕ} (A : Pulse H n) (h₀ : Fits a k (j*L) M P n)
    (h₁ : Fits a k₁ ((j+1)*L) M P n) (h₂ : Fits a k₂ ((j+2)*L) M P n)
    (edge : ∀ᶠ l in atTop,
      YMR134.Margin (graphSample (transverse n) H β l) (L*M) (2*n) (99/100) z)
    (tail : 9*z^2/16 ≤ ε^2/J) (he : 0 < ε) (hp : 0 < J)
    (b₀ : fourth β a k L M P j A < J)
    (b₁ : fourth β a k₁ L M P (j+1) A < J)
    (b₂ : fourth β a k₂ L M P (j+2) A < J) :
    pair β a L M (j+1) A - pair β a L M (j+2) A ≤
      (99/100:ℝ)^2 * (pair β a L M j A - pair β a L M (j+1) A) + 4*ε := by
  have x := pair_tends h₀ β A
  have y := pair_tends h₁ β A
  have z' := pair_tends h₂ β A
  apply le_of_tendsto_of_tendsto (y.sub z')
    (((x.sub y).const_mul ((99/100:ℝ)^2)).add_const (4*ε))
  filter_upwards [edge, reflected_bound h₀ A b₀, reflected_bound h₁ A b₁,
    reflected_bound h₂ A b₂] with l mx bx by' bz
  exact measured_step (tag l A) h₀ h₁ h₂ mx tail he hp bx by' bz

#print axioms pair_tends
#print axioms reflected_bound
#print axioms haar_step
end YMR139
end
