import KernelSlab

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Matrix Unitary
open scoped BigOperators ComplexOrder
variable {ι : Type*} [Fintype ι] [DecidableEq ι] [Nonempty ι]

/-- A nonzero positive finite transfer has a positive normalization and
a distinguished leading coordinate. Repeated excited values and zeros are allowed. -/
theorem normalized_top_basis (K : Mat ι) (pos : K.PosSemidef) (nz : K≠0) :
    ∃ (U : unitary (Mat ι)) (w : ι → ℝ) (o : ι) (L : ℝ),
      0<L ∧ w o=1 ∧ (∀ i, 0≤w i ∧ w i≤1) ∧
        ((L⁻¹:ℝ):ℂ) • K = conjStarAlgAut ℂ _ U (diagHeat w) := by
  classical
  obtain ⟨U,v,hn,eq⟩ := spectral_basis K pos
  obtain ⟨o,_,maximal⟩ := Finset.univ.exists_max_image v Finset.univ_nonempty
  have htop : 0<v o := by
    by_contra! bad
    have zero : v=fun _ => 0 := funext fun i => le_antisymm ((maximal i (Finset.mem_univ i)).trans bad) (hn i)
    apply nz
    simp [eq,zero,diagHeat]
  refine ⟨U,fun i => v i/v o,o,v o,htop,div_self htop.ne',?_,?_⟩
  · exact fun i => ⟨div_nonneg (hn i) htop.le,(div_le_one htop).mpr (maximal i (Finset.mem_univ i))⟩
  · rw [eq,←map_smul]
    congr 1
    ext i j
    by_cases e : i=j
    · subst j
      simp [diagHeat,div_eq_inv_mul]
    · simp [diagHeat,e]

omit [DecidableEq ι] [Nonempty ι] in
/-- Free relabeling of the energy coordinates. Both finite trace sums are
unchanged when the same permutation is applied to each matrix index. -/
theorem permuted_moments (e : ι ≃ ι) (w : ι → ℝ) (D : Mat ι) (p r h : ℕ) :
    (∑ i, (w (e i)^p:ℝ) • D (e i) (e i)) = (∑ i, (w i^p:ℝ) • D i i) ∧
    (∑ i,∑ j, w (e i)^r*w (e j)^h*‖D (e i) (e j)‖^2) =
      (∑ i,∑ j, w i^r*w j^h*‖D i j‖^2) := by
  constructor
  · exact e.sum_comp (fun i => (w i^p:ℝ) • D i i)
  · calc
      _ = ∑ i, ∑ j, w (e i)^r*w j^h*‖D (e i) j‖^2 := by
        apply Finset.sum_congr rfl
        intro i _
        exact e.sum_comp (fun j => w (e i)^r*w j^h*‖D (e i) j‖^2)
      _ = _ := e.sum_comp (fun i => ∑ j, w i^r*w j^h*‖D i j‖^2)

#print axioms normalized_top_basis
#print axioms permuted_moments
end YM.Independent.FiniteTransfer
end
