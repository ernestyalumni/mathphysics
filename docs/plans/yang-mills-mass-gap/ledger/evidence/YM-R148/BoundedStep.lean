import Clamp

/-! Use width one and offset two, with each native delay
2jm written as the R139 delay at mesh one and L' = m.
The physical mesh is unchanged. -/
set_option autoImplicit false
set_option maxHeartbeats 2700000
noncomputable section
namespace YMR148
open Filter Matrix YM YM.GraphWilson YMR134S YMR134B YMR139 YMR142 YMR147
open scoped Topology BigOperators Classical ComplexOrder

variable {n m j : ℕ} {H : Gauge} {A β z ε : ℝ}

abbrev Fit (n m j : ℕ) := Fits 1 2 (j*m) 1 (2*n) n

theorem fit_lag (h : Fit n m j) : 1+2*(j*m)+1 ≤ 2*n := by
  have := h.room
  omega

theorem marked_eq (f : Test H n) (hb : 0 ≤ β) (h : Fit n m j) :
    atLag β f (2*(j*m)) = pair β 1 m 1 j (f.mark β) := by
  rw [increment_eq hb _ (fit_lag h)]
  simp only [pair,pairWord,longPair,rest,delay,↓reduceIte,mul_one]

theorem cap_four (f : Test H n) (ha : 0 < A) (hb : 0 ≤ β) (h : Fit n m j) (l : ℕ) :
    reflected h (graphSample (transverse n) H β l) (tag l ((cap ha f).mark β)) ≤ A^2*A^2 := by
  let p := (cap ha f).mark β
  let K := graphSample (transverse n) H β l
  let D := pulseSlab h (tag l p)
  have herm := (graph_positive (transverse n) H hb l).isHermitian
  have e := graph_entries (transverse n) H β l
  let u : Observable (transverse n) H := ⟨(cap ha f).f,(cap ha f).cont⟩
  have dom (i : Unit) : Dominated K D.width A (D.A i) :=
    u.dominated β l ha.le (cap_bound ha f)
  exact (Complex.re_le_norm _).trans
    (fourth_bound (B := fun _ => A) D e herm dom () () true)

theorem bounded_step (f : Test H n) (ha : 0 < A) (hb : 0 ≤ β) (he : 0 < ε)
    (h₀ : Fit n m j) (h₁ : Fit n m (j+1)) (h₂ : Fit n m (j+2))
    (edge : ∀ᶠ l in atTop, YMR134.Margin (graphSample (transverse n) H β l)
      m (2*n) (99/100) z) (tiny : 9*z^2/16 ≤ ε^2/(A^2*A^2)) :
    increment β (cap ha f) m (j+1) ≤
      (99/100:ℝ)^2 * increment β (cap ha f) m j + 4*ε := by
  let p := (cap ha f).mark β
  have x := pair_tends h₀ β p
  have y := pair_tends h₁ β p
  have u := pair_tends h₂ β p
  rw [increment,increment,marked_eq _ hb h₀,marked_eq _ hb h₁,marked_eq _ hb h₂]
  apply le_of_tendsto_of_tendsto (y.sub u)
    (((x.sub y).const_mul ((99/100:ℝ)^2)).add_const (4*ε))
  filter_upwards [edge] with l margin
  have mx : YMR134.Margin (graphSample (transverse n) H β l)
      (m*1) (2*n) (99/100) z := by simpa only [mul_one]
  exact measured_step (tag l p) h₀ h₁ h₂ mx tiny he (by positivity)
    (cap_four f ha hb h₀ l) (cap_four f ha hb h₁ l) (cap_four f ha hb h₂ l)

#print axioms fit_lag
#print axioms marked_eq
#print axioms cap_four
#print axioms bounded_step
end YMR148
end
