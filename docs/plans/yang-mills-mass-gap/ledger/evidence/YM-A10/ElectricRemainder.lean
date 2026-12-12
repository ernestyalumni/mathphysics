import WilsonSeam

/-!
A positive kernel certificate for the Wilson electric exponential
after removing a single monomial of any prescribed degree. The shift
by twice the number of links makes the underlying score nonnegative.
-/
set_option autoImplicit false
set_option maxHeartbeats 500000
noncomputable section
namespace YM.GraphWilson.Seam
open Function Filter Set MeasureTheory YM.Lattice Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

variable {G : Gauge}

/-- Real Frobenius pairing, with the real and imaginary components
viewed as separate real coordinates. -/
theorem trace_pair (G : Gauge) : NNKernel fun x y : G.El =>
    (((G.mat x * star (G.mat y)).trace.re : ℝ) : ℂ) := by
  let re (i j : Fin G.repDim) (x : G.El) := (((G.mat x i j).re : ℝ) : ℂ)
  let im (i j : Fin G.repDim) (x : G.El) := (((G.mat x i j).im : ℝ) : ℂ)
  let C := fun i j x y => star (re i j x) * re i j y + star (im i j x) * im i j y
  have gram i j : NNKernel (C i j) := (NNKernel.gram (re i j)).plus (NNKernel.gram (im i j))
  convert NNKernel.adds (fun i x y => ∑ j, C i j x y) Finset.univ
    (fun i _ => NNKernel.adds (C i) Finset.univ (fun j _ => gram i j)) using 1
  funext x y
  simp [Matrix.trace, Matrix.mul_apply, Matrix.star_eq_conjTranspose, Complex.mul_re, C, re, im]

theorem link_positive (G : Gauge) :
    NNKernel fun x y : G.El => ((2 - G.price (x * y⁻¹) : ℝ) : ℂ) := by
  have hn : (0 : ℂ) ≤ (G.repDim : ℂ)⁻¹ := by positivity
  convert NNKernel.one.plus ((trace_pair G).scaled hn) using 1
  funext x y
  simp [Gauge.price]
  ring

/-- The score ranges from zero to twice the number of links. -/
def score {E : Type*} [Fintype E] (X Y : E → G.El) :=
  ∑ e, (2 - G.price (X e * (Y e)⁻¹))

theorem score_positive (G : Gauge) (E : Type*) [Fintype E] :
    NNKernel fun X Y : E → G.El => (score X Y : ℂ) := by
  simp_rw [score, Complex.ofReal_sum]
  exact NNKernel.adds (fun (e : E) (X Y : E → G.El) => ((2 - G.price (X e * (Y e)⁻¹) : ℝ) : ℂ)) Finset.univ
    fun e _ => (link_positive G).titled (fun X : E → G.El => X e)

theorem score_nonneg {E : Type*} [Fintype E] (X Y : E → G.El) : 0 ≤ score X Y :=
  Finset.sum_nonneg fun _ _ => sub_nonneg.mpr (G.price_range _).2

theorem remainder_positive {X : Type*} {K : X → X → ℂ} (h : NNKernel K) (n : ℕ) :
    NNKernel fun x y => Complex.exp (K x y) - K x y ^ n / (Nat.factorial n : ℂ) := by
  let term := fun (i : ℕ) x y => K x y ^ i / (Nat.factorial i : ℂ)
  apply NNKernel.closed (fun r x y => ∑ i ∈ (Finset.range r).erase n, term i x y)
  · intro r
    refine NNKernel.adds term _ (fun i _ => ?_)
    simpa only [term, div_eq_mul_inv, mul_comm] using
      (h.pow i).scaled (c := ((Nat.factorial i : ℂ))⁻¹) (by positivity)
  intro x y
  have ht : Tendsto (fun r => ∑ i ∈ Finset.range r, term i x y)
      atTop (𝓝 (Complex.exp (K x y))) := by
    rw [Complex.exp_eq_exp_ℂ]
    exact (NormedSpace.expSeries_div_hasSum_exp (K x y)).tendsto_sum_nat
  apply (ht.sub_const (term n x y)).congr'
  filter_upwards [eventually_gt_atTop n] with r hr
  exact (eq_sub_of_add_eq (Finset.sum_erase_add (Finset.range r)
    (fun i => term i x y) (Finset.mem_range.mpr hr))).symm

def coeff (β : ℝ) (n : ℕ) := β ^ n / (Nat.factorial n : ℝ)
def remainder (β : ℝ) (n : ℕ) (r : ℝ) := Real.exp (β * r) - coeff β n * r ^ n

theorem remainder_score_positive (G : Gauge) (E : Type*) [Fintype E] {β : ℝ}
    (hb : 0 ≤ β) (n : ℕ) :
    NNKernel fun X Y : E → G.El => (remainder β n (score X Y) : ℂ) := by
  have h := (score_positive G E).scaled (show (0 : ℂ) ≤ (β : ℂ) by exact_mod_cast hb)
  convert remainder_positive h n using 1
  funext X Y
  simp [remainder, coeff, Complex.ofReal_exp]
  ring

#print axioms score_positive
#print axioms remainder_positive
#print axioms remainder_score_positive
end YM.GraphWilson.Seam
end
