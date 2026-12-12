import OrbitQuad

/-!
The finite and limiting trace identities for any pointwise convergent
quadratures. This specializes the dominated-convergence argument behind
Quad.approximation to the continuous integrand for an arbitrary list of
kernels. The finite equality is TimeKernel.measureWeight.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Analysis.OrbitQuad

open Function Filter Set MeasureTheory TimeKernel
open scoped Topology Classical

variable {X : Type*} [MeasurableSpace X] [MetricSpace X] [BorelSpace X]
  [CompactSpace X] [SecondCountableTopology X] (μ : Measure X) [IsFiniteMeasure μ]

theorem product_limit {ι : Type*} [Fintype ι] [DecidableEq ι]
    (Q : ℕ → Quad X) (hq : ∀ x, Tendsto (fun n => (Q n).map x) atTop (𝓝 x))
    (F : (ι → X) → ℂ) (hf : Continuous F) :
    Tendsto (fun n => ∑ p : ι → Fin (Q n).size,
      (∏ i, (Q n).mass μ (p i)) • F ((Q n).tag ∘ p))
      atTop (𝓝 (∫ x, F x ∂(Measure.pi fun _ : ι => μ))) := by
  simp only [Function.comp_def, ← Quad.counting]
  obtain ⟨M,hM⟩ := hf.bounded_above_of_compact_support (HasCompactSupport.of_compactSpace _)
  refine tendsto_integral_of_dominated_convergence (fun _ => M) ?_ (integrable_const _) ?_ ?_
  · intro n
    exact (hf.stronglyMeasurable.comp_measurable (Measurable.of_eval fun i =>
      (Q n).meas_map.comp (measurable_pi_apply i))).aestronglyMeasurable
  · exact fun _ => Eventually.of_forall fun _ => hM _
  · refine Eventually.of_forall fun x => ?_
    have pt : Tendsto (fun n i => (Q n).map (x i)) atTop (𝓝 x) :=
      tendsto_pi_nhds.mpr fun i => hq (x i)
    exact (hf.tendsto x).comp pt

theorem trace_limit (Q : ℕ → Quad X)
    (hq : ∀ x, Tendsto (fun n => (Q n).map x) atTop (𝓝 x))
    (ks : List (K X)) (hn : ks ≠ []) (hc : ∀ k ∈ ks, Continuous (uncurry k)) :
    Tendsto (fun n => ((ks.map (sample μ (Q n))).prod).trace)
      atTop (𝓝 (closed μ ks)) := by
  rcases ks with _ | ⟨k,l⟩
  · exact False.elim (hn rfl)
  let v : Fin (l.length+1) → K X := (k::l).get
  have cts : Continuous (cycle v) := cont_cycle v fun _ => hc _ (List.get_mem ..)
  refine (product_limit μ Q hq (cycle v) cts).congr (fun n => ?_)
  rw [← measureWeight μ (Q n) l.length v, Holder.combine]
  change ((List.ofFn ((sample μ (Q n)) ∘ v)).prod).trace = _
  rw [← List.map_ofFn, show List.ofFn v = k :: l from List.ofFn_get _]

#print axioms product_limit
#print axioms trace_limit
end YM.Analysis.OrbitQuad
end
