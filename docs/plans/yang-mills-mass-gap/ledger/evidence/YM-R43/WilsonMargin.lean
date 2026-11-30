import FiniteMargin
import Rectangular

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Extraction.Banks
open Filter Function Set MeasureTheory Lattice Wilson Slice Slice.Time TimeKernel Analysis Matrix Unitary
open YM.Independent.FiniteTransfer
open scoped Topology BigOperators Classical ComplexOrder
variable {G : Gauge} {n : Side} (a : Axis)

/-- Actual finite Wilson matrices in the original construction, at any fixed
regulator satisfying the complete short-side ratio. The hypothesis is on a
Wilson link integral, with no spectral inputs or externally chosen vacuum. -/
theorem wilson_sample_margin (β : ℝ) (bp : 0≤β) (j b : ℕ)
    (period : 2*(2^j*b)=n.val)
    (seed : ((stripPartition (n := n) (G := G) a β (2^j*b))^2/(partition G n β:ℂ)).re - 1 ≤
      2*((44/45:ℝ)^(2^j)/44)) :
    let Q := wilsonQuad G a n
    let K := fun q => sample (trans n G a) (Q q) (heat a β)
    ∀ᶠ q : ℕ in atTop,
      ∃ (U : unitary (Mat (Fin (Q q).size))) (w : Fin (Q q).size → ℝ) (o : Fin (Q q).size) (L : ℝ),
        0<L ∧ w o=1 ∧ (∀ i, 0≤w i ∧ w i≤1) ∧
        ((L⁻¹:ℝ):ℂ) • K q = conjStarAlgAut ℂ _ U (diagHeat w) ∧
        (∀ i, i≠o → w i^b≤44/45) ∧ oddsTail w o n.val ≤ (3*((44/45:ℝ)^(2^j)/44))^2 := by
  intro Q K
  let m := 2^j*b
  let A := (44/45:ℝ)^(2^j)/44
  have positive : 0<A := by dsimp [A]; positivity
  have half : m+m=n.val := by simpa only [two_mul] using period
  have ratio := strip_half_ratio (n := n) (G := G) a β half
  have rr := Complex.continuous_re.continuousAt.tendsto.comp ratio
  have thresh : ((stripPartition (n := n) (G := G) a β m)^2/(partition G n β:ℂ)).re < 1+3*A := by
    change _ - 1 ≤ 2*A at seed
    linarith
  have near := (tendsto_order.mp rr).2 _ thresh
  have full := strip_matrix_limit (n := n) (G := G) a β n.val n.property
  rw [strip_cube] at full
  have hz : (partition G n β:ℂ) ≠ 0 := by exact_mod_cast (partition_pos β (G := G) (n := n)).ne'
  have fresh := full.eventually_ne hz
  filter_upwards [near,fresh] with q close nonzero
  letI : Nonempty (Fin (Q q).size) := ⟨(Q q).slice (1 : Leaf G a n)⟩
  have hn : K q≠0 := by
    intro h
    apply nonzero
    change ((K q)^n.val).trace=0
    rw [h]
    have z : (0:Mat (Fin (Q q).size))^n.val=0 := zero_pow n.property.ne'
    exact (congrArg Matrix.trace z).trans (Matrix.trace_zero _ _)
  obtain ⟨U,w,o,L,lp,one,range,eq⟩ := normalized_top_basis (K q) (strip_sample_positive a β bp q) hn
  refine ⟨U,w,o,L,lp,one,range,eq,?_⟩
  have realratio : (((K q ^ m).trace)^2/(K q ^ n.val).trace).re =
      (∑ i, w i^m)^2/(∑ i,w i^(2*m)) := by
    rw [←period]
    change (((K q ^ m).trace)^2/(K q ^ (2*m)).trace).re=_
    rw [←normalize_half_ratio (K q) L⁻¹ (inv_ne_zero lp.ne') m,eq,
      normalized_spectral_trace,normalized_spectral_trace,←Complex.ofReal_pow,←Complex.ofReal_div,Complex.ofReal_re]
  change (((K q ^ m).trace)^2/(K q ^ n.val).trace).re < 1+3*A at close
  rw [realratio] at close
  have margin : (∑ i,w i^m)^2/(∑ i,w i^(2*m))-1≤3*A := by linarith
  obtain ⟨gap,tail⟩ := finite_margin w o one range j b margin
  exact ⟨gap,period ▸ tail⟩

#print axioms wilson_sample_margin
end YM.Extraction.Banks
end
