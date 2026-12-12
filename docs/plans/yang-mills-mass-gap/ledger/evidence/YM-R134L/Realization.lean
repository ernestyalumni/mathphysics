import Native
import AxisRotation

set_option autoImplicit false
set_option maxHeartbeats 8000000

noncomputable section
namespace YMR134
open Real Finset Set Filter
open scoped Topology

/-! Application to the actual isotropic Wilson integral for a compact
matrix gauge group. The transverse Haar product and gauge average are the
ones of the common graph transfer. Zero sides have arbitrary positive
extensions and are never evaluated by the results. -/

open YM YM.Lattice YM.GraphWilson YM.Slice
open scoped Classical ComplexOrder Matrix.Norms.Frobenius

def rectangle (a b c d : ℕ) : Axis → ℕ := ![a,b,c,d]

def wilson (G : Gauge) (β : ℝ) : BoxLog :=
  fun a b c d => realBox (natDims (rectangle a b c d)) G β

def kappa (G : Gauge) (β : ℝ) (m : ℕ) :=
  2 * log (wilson G β m (2*m) (2*m) (2*m)) -
    log (wilson G β (2*m) (2*m) (2*m) (2*m))

variable (G : Gauge) {β : ℝ}

theorem wilson_positive (β : ℝ) : PositiveBoxes (wilson G β) :=
  fun a b c d _ _ _ _ => realBox_pos (natDims (rectangle a b c d)) G β

lemma permuted (x : Axis → ℕ) (σ : Equiv.Perm Axis) (β : ℝ) :
    realBox (natDims (x ∘ σ)) G β = realBox (natDims x) G β :=
  rotated_box (natDims x) σ G β

theorem wilson_symmetry (β : ℝ) : Symmetry (wilson G β) := by
  constructor
  · intro a b c d _ _ _ _
    have h : rectangle a b c d ∘ Equiv.swap 0 1 = rectangle b a c d := by
      funext i
      fin_cases i <;> rfl
    have eq := permuted G (rectangle a b c d) (Equiv.swap 0 1) β
    rw [h] at eq
    exact eq.symm
  · intro a b c d _ _ _ _
    let σ : Equiv.Perm Axis := (Equiv.swap 2 3).trans (Equiv.swap 1 2)
    have h : rectangle a b c d ∘ σ = rectangle a c d b := by
      funext i
      fin_cases i <;> rfl
    have eq := permuted G (rectangle a b c d) σ β
    rw [h] at eq
    exact eq.symm

abbrev spatial (b c d : ℕ) := lengths (natDims (rectangle 1 b c d)) 0

theorem wilson_time (β : ℝ) (b c d t : ℕ) (ht : 0 < t) :
    wilson G β t b c d = (graphPart (G:=G) (spatial b c d) β t).re := by
  have upd : Function.update (rectangle 1 b c d) 0 t = rectangle t b c d := by
    funext i
    fin_cases i <;> rfl
  have h := native_axis G β (rectangle 1 b c d) 0 ht
  rw [upd] at h
  exact h

/-- The graph quadrature uses the same matrix for all positive lengths
at a fixed transverse box. -/
def wilson_samples (hb : 0 ≤ β) (b c d : ℕ) :
    Samples (axis (wilson G β) b c d) where
  size j := (graphQuad (spatial b c d) G j).size
  K := graphSample (spatial b c d) G β
  psd := graph_positive (spatial b c d) G hb
  tends t ht := by
    have h := graph_trace_limit (spatial b c d) G β t ht
    unfold axis
    rw [wilson_time G β b c d t ht]
    exact Complex.continuous_re.continuousAt.tendsto.comp h

theorem wilson_transfers (hb : 0 ≤ β) : Transfers (wilson G β) :=
  fun b c d _ _ _ => ⟨wilson_samples G hb b c d⟩

/-- Integer growth on the Wilson partitions themselves. Only one seed,
at the same fixed coupling as the conclusion, is needed. -/
theorem wilson_growth (hb : 0 ≤ β) {m n : ℕ} (hm : 128 ≤ m)
    (hmn : m ≤ n) (seed : kappa G β m ≤ 1/18) :
    17 * kappa G β n ≤ (17 * kappa G β m) ^ ((n:ℝ)/m) :=
  psd_growth (wilson_positive G β) (wilson_symmetry G β)
    (wilson_transfers G hb) hm hmn seed

/-- Native strip ratio with no dyadic shape condition. -/
theorem wilson_ratio (hb : 0 ≤ β) {m n : ℕ} {d : ℝ}
    (hm : 128 ≤ m) (hmn : m ≤ n) (hd : 0 < d) (cap : d ≤ 1/18)
    (seed : kappa G β m ≤ d) :
    wilson G β n (2*n) (2*n) (2*n) ^ 2 /
      wilson G β (2*n) (2*n) (2*n) (2*n) - 1 ≤ 18/289 * ((17*d) ^ ((n:ℝ)/m)) :=
  native_ratio (wilson_positive G β) (wilson_symmetry G β)
    (wilson_transfers G hb) hm hmn hd cap seed

/-- Native margin for any common PSD quadrature with the specified limits.
The sample may be selected together with further eventual observables. -/
theorem wilson_margin (hb : 0 ≤ β) {m n : ℕ} {d : ℝ}
    (hm : 128 ≤ m) (hmn : m ≤ n) (hd : 0 < d) (cap : d ≤ 1/18)
    (seed : kappa G β m ≤ d)
    (Q : Samples (axis (wilson G β) (2*n) (2*n) (2*n))) :
    ∀ᶠ j in atTop, Margin (Q.K j) m (2*n) (17*d) ((17*d)^((n:ℝ)/m)) :=
  sample_margin (wilson_positive G β) (wilson_symmetry G β)
    (wilson_transfers G hb) hm hmn hd cap seed Q

/-- In particular, there is an actual such sequence on the native slice. -/
theorem wilson_graph_margin (hb : 0 ≤ β) {m n : ℕ} {d : ℝ}
    (hm : 128 ≤ m) (hmn : m ≤ n) (hd : 0 < d) (cap : d ≤ 1/18)
    (seed : kappa G β m ≤ d) :
    ∀ᶠ j in atTop, Margin (graphSample (spatial (2*n) (2*n) (2*n)) G β j)
      m (2*n) (17*d) ((17*d)^((n:ℝ)/m)) :=
  wilson_margin G hb hm hmn hd cap seed (wilson_samples G hb _ _ _)

/-- Larger admissible initial cost at longer sides. Integer growth on the Wilson partitions themselves. Only one seed,
at the same fixed coupling as the conclusion, is needed. -/
theorem wilson_growth_wide (hb : 0 ≤ β) {m n : ℕ} (hm : 512 ≤ m)
    (hmn : m ≤ n) (seed : kappa G β m ≤ 1/17) :
    (1699/100) * kappa G β n ≤ ((1699/100) * kappa G β m) ^ ((n:ℝ)/m) :=
  psd_growth_wide (wilson_positive G β) (wilson_symmetry G β)
    (wilson_transfers G hb) hm hmn seed

/-- Larger-cost case of the native strip ratio bound. -/
theorem wilson_ratio_wide (hb : 0 ≤ β) {m n : ℕ} {d : ℝ}
    (hm : 512 ≤ m) (hmn : m ≤ n) (hd : 0 < d) (cap : d ≤ 1/17)
    (seed : kappa G β m ≤ d) :
    wilson G β n (2*n) (2*n) (2*n) ^ 2 /
      wilson G β (2*n) (2*n) (2*n) (2*n) - 1 ≤ 425/6796 * ((1699/100*d) ^ ((n:ℝ)/m)) :=
  native_ratio_wide (wilson_positive G β) (wilson_symmetry G β)
    (wilson_transfers G hb) hm hmn hd cap seed

/-- Native margin for any common PSD quadrature with the specified limits.
The sample may be selected together with further eventual observables. -/
theorem wilson_margin_wide (hb : 0 ≤ β) {m n : ℕ} {d : ℝ}
    (hm : 512 ≤ m) (hmn : m ≤ n) (hd : 0 < d) (cap : d ≤ 1/17)
    (seed : kappa G β m ≤ d)
    (Q : Samples (axis (wilson G β) (2*n) (2*n) (2*n))) :
    ∀ᶠ j in atTop, Margin (Q.K j) m (2*n) (1699/100*d) ((1699/100*d)^((n:ℝ)/m)) :=
  sample_margin_wide (wilson_positive G β) (wilson_symmetry G β)
    (wilson_transfers G hb) hm hmn hd cap seed Q

/-- In particular, there is an actual such sequence on the native slice. -/
theorem wilson_graph_margin_wide (hb : 0 ≤ β) {m n : ℕ} {d : ℝ}
    (hm : 512 ≤ m) (hmn : m ≤ n) (hd : 0 < d) (cap : d ≤ 1/17)
    (seed : kappa G β m ≤ d) :
    ∀ᶠ j in atTop, Margin (graphSample (spatial (2*n) (2*n) (2*n)) G β j)
      m (2*n) (1699/100*d) ((1699/100*d)^((n:ℝ)/m)) :=
  wilson_margin_wide G hb hm hmn hd cap seed (wilson_samples G hb _ _ _)

#print axioms wilson_growth_wide
#print axioms wilson_ratio_wide
#print axioms wilson_margin_wide
#print axioms wilson_graph_margin_wide
#print axioms wilson_positive
#print axioms wilson_symmetry
#print axioms wilson_transfers
#print axioms wilson_growth
#print axioms wilson_ratio
#print axioms wilson_margin
#print axioms wilson_graph_margin

end YMR134
end
