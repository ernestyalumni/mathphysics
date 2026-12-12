import Realization

set_option autoImplicit false
set_option maxHeartbeats 3000000
noncomputable section
namespace YMR134.Audit
open Real Filter MeasureTheory YM YM.Lattice YM.GraphWilson YM.Slice
open Matrix Unitary
open scoped Topology Classical ComplexOrder Matrix.Norms.Frobenius

/-- Independent expansion on all links. -/
def raw (G : Gauge) (β : ℝ) (t n : ℕ) : ℝ :=
  let dims := natDims ![t,2*n,2*n,2*n]
  ∫ U : FullField dims G, Real.exp (-β * spaceEnergy U) ∂fullLaw dims G

def cost (G : Gauge) (β : ℝ) (n : ℕ) : ℝ :=
  2 * Real.log (raw G β n n) - Real.log (raw G β (2*n) n)

variable (G : Gauge) {β : ℝ} {m n : ℕ}

theorem zero (hb : 0 ≤ β) (hm : 128 ≤ m) (hmn : m ≤ n)
    (h : cost G β m = 0) : cost G β n ≤ 0 := by
  have s : kappa G β m = 0 := h
  have z := wilson_growth G hb hm hmn (s.le.trans (by norm_num))
  rw [s, mul_zero, Real.zero_rpow (show (n:ℝ)/m ≠ 0 from by
    have : 0 < m := by omega
    have : 0 < n := by omega
    positivity)] at z
  change kappa G β n ≤ 0
  linarith

theorem full_growth (hb : 0 ≤ β) (hm : 512 ≤ m) (hmn : m ≤ n)
    (h : cost G β m ≤ 1/17) :
    (1699/100) * cost G β n ≤ ((1699/100) * cost G β m) ^ ((n:ℝ)/m) :=
  wilson_growth_wide G hb hm hmn h

theorem endpoint_ratio (hb : 0 ≤ β) (hm : 512 ≤ m) (hmn : m ≤ n)
    (h : cost G β m ≤ 1/17) :
    raw G β n n ^ 2 / raw G β (2*n) n - 1 ≤
      425/6796 * ((1699/1700 : ℝ) ^ ((n:ℝ)/m)) := by
  have b := wilson_ratio_wide G hb hm hmn (show (0:ℝ) < 1/17 by norm_num) le_rfl h
  rw [show (1699/100 * (1/17) : ℝ) = 1699/1700 by norm_num] at b
  exact b

/-- Both spectral inequalities refer to the same basis of the same sample. -/
def exposed {ι : Type*} [Fintype ι] [DecidableEq ι] (K : Matrix ι ι ℂ)
    (m n : ℕ) : Prop :=
  ∃ (U : unitary (Matrix ι ι ℂ)) (w : ι → ℝ) (o : ι) (L : ℝ),
    0 < L ∧ w o = 1 ∧ (∀ i, 0 ≤ w i ∧ w i ≤ 1) ∧
    ((L⁻¹:ℝ):ℂ) • K = conjStarAlgAut ℂ _ U (YMR134.diag w) ∧
    (∀ i, i ≠ o → w i ^ m ≤ 1699/1700) ∧
    (∑ i ∈ Finset.univ.erase o, w i ^ (2*n)) <
      9 * ((1699/1700:ℝ)^((n:ℝ)/m))^2 / 16

theorem endpoint_graph (hb : 0 ≤ β) (hm : 512 ≤ m) (hmn : m ≤ n)
    (h : cost G β m ≤ 1/17) :
    ∀ᶠ j in atTop, exposed (graphSample (lengths (natDims ![1,2*n,2*n,2*n]) 0) G β j) m n := by
  have b := wilson_graph_margin_wide G hb hm hmn
    (show (0:ℝ) < 1/17 by norm_num) le_rfl h
  rw [show (1699/100 * (1/17) : ℝ) = 1699/1700 by norm_num] at b
  exact b

#print axioms zero
#print axioms full_growth
#print axioms endpoint_ratio
#print axioms endpoint_graph
end YMR134.Audit
