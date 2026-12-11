import NativeMargin

/-! The finite matrix adapter replays the elementary diagonalization and trace-normalization
arguments of YM-R42 / YM-R43 for the 4.35 mathlib. Its hypothesis is on the original
matrix trace. No eigenbasis, eigenvalue multiplicity or normalization is supplied. -/
set_option autoImplicit false
noncomputable section
namespace YMA07
open Matrix Unitary Finset
open scoped BigOperators ComplexOrder
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

private abbrev Mat (ι : Type*) := Matrix ι ι ℂ
private def diagHeat (w : ι → ℝ) : Mat ι := diagonal fun i => (w i : ℂ)

private theorem positive_basis [Nonempty ι] (K : Mat ι) (p : K.PosSemidef) (nz : K ≠ 0) :
    ∃ (U : unitary (Mat ι)) (w : ι → ℝ) (o : ι) (L : ℝ),
      0 < L ∧ w o = 1 ∧ (∀ i, 0 ≤ w i ∧ w i ≤ 1) ∧
        ((L⁻¹:ℝ):ℂ) • K = conjStarAlgAut ℂ _ U (diagHeat w) := by
  classical
  let v := p.isHermitian.eigenvalues
  let U := p.isHermitian.eigenvectorUnitary
  have hn : ∀ i, 0 ≤ v i := p.eigenvalues_nonneg
  have eq : K = conjStarAlgAut ℂ _ U (diagHeat v) := p.isHermitian.spectral_theorem
  obtain ⟨o,_,maximal⟩ := Finset.univ.exists_max_image v Finset.univ_nonempty
  have htop : 0 < v o := by
    by_contra! bad
    have zero : v = fun _ => 0 := funext fun i => le_antisymm ((maximal i (mem_univ i)).trans bad) (hn i)
    apply nz
    simp [eq,zero,diagHeat]
  refine ⟨U,fun i => v i/v o,o,v o,htop,div_self htop.ne',?_,?_⟩
  · exact fun i => ⟨div_nonneg (hn i) htop.le,(div_le_one htop).mpr (maximal i (mem_univ i))⟩
  · rw [eq,←map_smul]
    congr 1
    ext i j
    by_cases e : i=j
    · subst j
      simp [diagHeat,div_eq_inv_mul]
    · simp [diagHeat,e]

private theorem normalize_ratio (K : Mat ι) (c : ℝ) (hc : c ≠ 0) (m : ℕ) :
    (((((c:ℂ) • K)^m).trace)^2 / ((((c:ℂ) • K)^(2*m)).trace)) =
      ((K^m).trace)^2/(K^(2*m)).trace := by
  have h : ((c:ℂ)^m)^2 ≠ 0 := pow_ne_zero _ (pow_ne_zero _ (Complex.ofReal_ne_zero.mpr hc))
  simp only [smul_pow,trace_smul,smul_eq_mul,mul_pow,Nat.mul_comm 2 m,pow_mul]
  exact mul_div_mul_left _ _ h

private theorem spectral_trace (U : unitary (Mat ι)) (w : ι → ℝ) (m : ℕ) :
    ((conjStarAlgAut ℂ _ U (diagHeat w))^m).trace = ((∑ i,w i^m:ℝ):ℂ) := by
  rw [←map_pow,conjStarAlgAut_apply,trace_mul_cycle,Unitary.coe_star_mul_self,one_mul]
  simp [diagHeat,diagonal_pow,Complex.ofReal_sum]

/-- The original unnormalized trace of any integer power of a positive matrix. -/
theorem raw_trace (K : Matrix ι ι ℂ) (p : K.PosSemidef) (t : ℕ) :
    (K^t).trace = ((∑ i, p.isHermitian.eigenvalues i ^ t : ℝ) : ℂ) := by
  let U := p.isHermitian.eigenvectorUnitary
  let v := p.isHermitian.eigenvalues
  have eq : K = conjStarAlgAut ℂ _ U (diagHeat v) := p.isHermitian.spectral_theorem
  exact (congrArg (fun B : Mat ι => (B^t).trace) eq).trans (spectral_trace U v t)

/-- Output the basis, top eigenvalue, original row margin and tail from an inequality on the
actual kernel. The factor z depends on j, while the power tested in the row is exactly b. -/
theorem native_matrix_margin [Nonempty ι] (K : Matrix ι ι ℂ) (p : K.PosSemidef) (nz : K ≠ 0)
    (j b N : ℕ) (period : 2*(2^j*b) ≤ N)
    (bound : (((K^(2^j*b)).trace)^2 / (K^(2*(2^j*b))).trace).re - 1 < 3*z j/4) :
    ∃ (U : unitary (Matrix ι ι ℂ)) (w : ι → ℝ) (o : ι) (L : ℝ),
      0 < L ∧ w o = 1 ∧ (∀ i, 0 ≤ w i ∧ w i ≤ 1) ∧
      ((L⁻¹:ℝ):ℂ) • K = conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => (w i : ℂ)) ∧
      (∀ i, i ≠ o → w i ^ b ≤ 44/45) ∧ tail w o N < 9*(z j)^2/16 := by
  obtain ⟨U,w,o,L,lp,one,range,eq⟩ := positive_basis K p nz
  refine ⟨U,w,o,L,lp,one,range,eq,?_⟩
  have norm := normalize_ratio K L⁻¹ (inv_ne_zero lp.ne') (2^j*b)
  rw [←norm,eq,spectral_trace,spectral_trace] at bound
  simp only [←Complex.ofReal_pow, ←Complex.ofReal_div, Complex.ofReal_re] at bound
  exact native_margin w o one range j b N period bound

#print axioms raw_trace
#print axioms native_matrix_margin
end YMA07
end
