import WilsonSeam

/-!
The all-identity slice does not belong to the same vertex-gauge orbit
as its mate. A propagation around the marked axis gives a contradiction
if every mixed plaquette has zero price, even when the period is one.
-/
set_option autoImplicit false
set_option maxHeartbeats 500000
noncomputable section
namespace YM.GraphWilson.Seam
open Function Filter Set MeasureTheory YM.Lattice
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius

variable {G : Gauge}

theorem zero_price (g : G.El) (h : G.price g = 0) : g = 1 := by
  have hq := G.chord_price g
  rw [h, mul_zero, sq_eq_zero_iff] at hq
  have hp : (0 : ℝ) < G.repDim := by exact_mod_cast G.dimPos
  have hn : ‖G.mat g - 1‖ = 0 :=
    (div_eq_zero_iff.mp hq).resolve_right (Real.sqrt_pos.mpr hp).ne'
  apply G.mat_injective
  rwa [G.mat_one, ← sub_eq_zero, ← norm_eq_zero]

variable {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}

theorem no_transport (a : Minus G) (k : I) (u : Vertex d → G.El)
    (h : ∀ x, sign a k d (x,k) * u (next x k) = u x) : False := by
  let p : ℕ → Vertex d := fun r => Pi.single k (r : Per (d k))
  have step (r : ℕ) : p (r+1) = next (p r) k := by
    simp only [p, GraphWilson.next, Nat.cast_add, Nat.cast_one, Pi.single_add]
  have base : p 0 = 0 := by simp [p]
  have endpt : p (d k).val = 0 := by simp [p, Per]
  have start : a.z * u (p 1) = u 0 := by
    rw [show p 1 = next (p 0) k from step 0, base]
    simpa [sign, onCut] using h 0
  have prop (r : ℕ) (hr : 0 < r) (ht : r ≤ (d k).val) : u (p r) = u (p 1) := by
    induction r with
    | zero => omega
    | succ r ih =>
      by_cases hz : r = 0
      · subst r
        rfl
      have hn : (p r) k ≠ 0 := by
        simp only [p, Pi.single_eq_same, Per, ne_eq, ZMod.natCast_eq_zero_iff]
        exact Nat.not_dvd_of_pos_of_lt (by omega) (by omega)
      have plain : sign a k d (p r,k) = 1 := by simp [sign, onCut, hn]
      have e := h (p r)
      rw [plain, one_mul] at e
      rw [step, e, ih (by omega) (by omega)]
  have final := prop (d k).val (d k).property le_rfl
  rw [endpt] at final
  exact z_ne a (mul_right_cancel (start.trans (final.trans (one_mul _).symm)))

theorem separated (a : Minus G) (k : I) (u : Vertex d → G.El) :
    0 < priceAcross (flip a k 1) 1 u := by
  let f := fun e : Spatial d => G.price (sign a k d e * u (dest e) * (u e.1)⁻¹)
  have eq : priceAcross (flip a k 1) 1 u = ∑ e, f e := by
    simp [priceAcross, flip, f]
  rw [eq]
  have nonneg (e) (_ : e ∈ Finset.univ) : 0 ≤ f e := (G.price_range _).1
  refine lt_of_le_of_ne (Finset.sum_nonneg nonneg) ?_
  intro h
  have hz := (Finset.sum_eq_zero_iff_of_nonneg nonneg).mp h.symm
  exact no_transport a k u (fun x =>
    mul_inv_eq_one.mp (zero_price _ (hz (x,k) (Finset.mem_univ _))))

/-- A high moment detects strict separation of the maxima of two
nonnegative functions on a compact space of full support. -/
theorem moment_of_max {A : Type*} [TopologicalSpace A] [CompactSpace A]
    [MeasurableSpace A] [OpensMeasurableSpace A] (μ : Measure A)
    [IsProbabilityMeasure μ] [μ.IsOpenPosMeasure]
    (f g : A → ℝ) (hf : Continuous f) (hg : Continuous g)
    (nf : ∀ x, 0 ≤ f x) (ng : ∀ x, 0 ≤ g x) (x : A) (gap : ∀ y, g y < f x) :
    ∃ n : ℕ, (∫ y, g y ^ n ∂μ) < ∫ y, f y ^ n ∂μ := by
  obtain ⟨z,_,hz⟩ := isCompact_univ.exists_isMaxOn (nonempty_of_mem (mem_univ x)) hg.continuousOn
  obtain ⟨b,hb,hx⟩ := exists_between (gap z)
  have bp : 0 < b := (ng z).trans_lt hb
  let U := {y | b < f y}
  have hu : IsOpen U := isOpen_lt continuous_const hf
  have hm : 0 < μ.real U :=
    ENNReal.toReal_pos (hu.measure_pos μ ⟨x,hx⟩).ne' (measure_lt_top μ U).ne
  have ht := tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg (ng z) bp.le)
    ((div_lt_one bp).mpr hb)
  obtain ⟨n,hn⟩ := (ht.eventually (gt_mem_nhds hm)).exists
  have hn' : g z ^ n < μ.real U * b ^ n := by
    rw [← div_lt_iff₀ (pow_pos bp n), ← div_pow]
    exact hn
  refine ⟨n, ?_⟩
  have ig : Integrable (fun y => g y ^ n) μ :=
    (hg.pow n).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have fi : Integrable (fun y => f y ^ n) μ :=
    (hf.pow n).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  calc
    _ ≤ ∫ _y, g z ^ n ∂μ := integral_mono ig (integrable_const _)
      (fun y => pow_le_pow_left₀ (ng y) (hz (mem_univ y)) n)
    _ = g z ^ n := by simp
    _ < μ.real U * b ^ n := hn'
    _ = ∫ y, U.indicator (fun _ => b ^ n) y ∂μ := by
      rw [integral_indicator hu.measurableSet, setIntegral_const, smul_eq_mul]
    _ ≤ _ := by
      apply integral_mono ((integrable_const _).indicator hu.measurableSet) fi
      intro y
      by_cases hy : y ∈ U
      · rw [indicator_of_mem hy]
        exact pow_le_pow_left₀ bp.le (le_of_lt hy) n
      · rw [indicator_of_notMem hy]
        exact pow_nonneg (nf y) n

#print axioms no_transport
#print axioms separated
#print axioms moment_of_max
end YM.GraphWilson.Seam
end
