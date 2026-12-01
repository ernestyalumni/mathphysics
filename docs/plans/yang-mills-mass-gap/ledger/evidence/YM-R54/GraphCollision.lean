import GraphTrace
import FiniteMargin

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Filter Finset Lattice TimeKernel Independent.FiniteTransfer
open scoped Topology BigOperators ComplexOrder

theorem atoms_collision {ι : Type*} [DecidableEq ι] (w : ι → ℝ)
    (nn : ∀ i,0≤w i) (s : Finset ι) :
    0≤(∑ i ∈ s,w i)^2-(∑ i ∈ s,w i^2) ∧
    2*((∑ i ∈ s,w i^2)^2-(∑ i ∈ s,w i^4))≤((∑ i ∈ s,w i)^2-(∑ i ∈ s,w i^2))^2 := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    simp only [sum_insert hi]
    let S := ∑ i ∈ s,w i
    let Q := ∑ i ∈ s,w i^2
    let W := ∑ i ∈ s,w i^4
    change 0≤S^2-Q ∧ 2*(Q^2-W)≤(S^2-Q)^2 at ih
    change 0≤(w i+S)^2-(w i^2+Q) ∧ 2*((w i^2+Q)^2-(w i^4+W))≤((w i+S)^2-(w i^2+Q))^2
    have hp : 0≤S := sum_nonneg fun j _ => nn j
    constructor
    · nlinarith [ih.1,mul_nonneg hp (nn i)]
    · nlinarith only [ih.2,mul_nonneg (mul_nonneg ih.1 (nn i)) (add_nonneg hp (nn i))]

theorem matrix_collision {ι : Type*} [Fintype ι] [DecidableEq ι] (K : Mat ι)
    (p : K.PosSemidef) (t : ℕ) :
    ((K^(2*t)).trace).re≤((K^t).trace).re^2 ∧
    2*(((K^(2*t)).trace).re^2-((K^(4*t)).trace).re)≤(((K^t).trace).re^2-((K^(2*t)).trace).re)^2 := by
  obtain ⟨U,w,nn,eq⟩ := spectral_basis K p
  simp only [eq,normalized_spectral_trace,Complex.ofReal_re]
  have h := atoms_collision (fun i => w i^t) (fun i => pow_nonneg (nn i) t) univ
  simp only [←pow_mul,Nat.mul_comm t 2,Nat.mul_comm t 4] at h
  exact ⟨sub_nonneg.mp h.1,h.2⟩

abbrev Z {I : Type*} [Fintype I] [LinearOrder I] (d : I → Side) (G : Gauge) (β : ℝ) (t : ℕ) :=
  (graphPart (G:=G) d β t).re

theorem rectangular_collision {I : Type*} [Fintype I] [LinearOrder I] (d : I → Side)
    (G : Gauge) {β : ℝ} (bp : 0≤β) {t : ℕ} (ht : 0<t) :
    Z d G β (2*t)≤(Z d G β t)^2 ∧
    2*((Z d G β (2*t))^2-Z d G β (4*t))≤((Z d G β t)^2-Z d G β (2*t))^2 := by
  let K := graphSample d G β
  have h (n : ℕ) (hn : 0<n) :
      Tendsto (fun q => (((K q)^n).trace).re) atTop (𝓝 (Z d G β n)) :=
    Complex.continuous_re.continuousAt.tendsto.comp (graph_trace_limit d G β n hn)
  have h1 := h t ht
  have h2 := h (2*t) (by omega)
  have h4 := h (4*t) (by omega)
  have c (q : ℕ) := matrix_collision (K q) (graph_positive d G bp q) t
  exact ⟨le_of_tendsto_of_tendsto' h2 (h1.pow 2) (fun q => (c q).1),
    le_of_tendsto_of_tendsto' (((h2.pow 2).sub h4).const_mul 2) (((h1.pow 2).sub h2).pow 2) (fun q => (c q).2)⟩

#print axioms atoms_collision
#print axioms matrix_collision
#print axioms rectangular_collision
end YM.GraphWilson
end
