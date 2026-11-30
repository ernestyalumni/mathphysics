import ChallengeSpec

open MeasureTheory Set Filter
open scoped Topology BigOperators ENNReal
noncomputable section
namespace PhaseAudit
open YangMills YangMills.Hierarchy

local instance : MetricSpace (Fin 3) := TopologicalSpace.metrizableSpaceMetric (Fin 3)

def branchLaw : Measure (Fin 3) := (3:ℝ≥0∞)⁻¹ • Measure.count

instance : IsProbabilityMeasure branchLaw := by
  constructor
  norm_num [branchLaw, Measure.smul_apply, Measure.count_univ, ENat.card_eq_coe_fintype_card]
  exact ENNReal.inv_mul_cancel (by norm_num) (by norm_num)

instance : branchLaw.IsOpenPosMeasure := by
  apply Measure.isOpenPosMeasure_smul (Measure.count : Measure (Fin 3))
  norm_num

def amplitude (k : Fin 3) : ℂ := (k.val : ℂ)

theorem mean_amplitude : ∫ k, amplitude k ∂branchLaw = 1 := by
  rw [branchLaw, integral_smul_measure, integral_count]
  norm_num [amplitude, Fin.sum_univ_succ]

variable {g : GaugeGroup} {C : WilsonFamily g}
private def factor {X : Type} : Option (Fin 3 × X) → ℂ
  | none => 1
  | some (k,_) => amplitude k

def extend (T : Hierarchy C) : Hierarchy C :=
  { T with
    Character := Fin 3 × T.Character
    characterMetric := inferInstance
    characterSets := inferInstance
    characterBorel := inferInstance
    characterCompact := inferInstance
    selected := (1,T.selected)
    phaseMeasure := branchLaw.prod T.phaseMeasure
    correlation := fun s w x => factor s * T.correlation (s.map Prod.snd) w x }

theorem extendedReconstruction (T : Hierarchy C) (h : T.Reconstructed) :
    (extend T).Reconstructed := by
  let := h.normalized
  let := h.fullSupport
  refine {
    axioms := h.axioms, faithful := h.faithful, injective := h.injective,
    acts := h.acts, covers := h.covers, represents := h.represents,
    normalized := ?_, fullSupport := ?_, permutation := ?_, smooth := ?_,
    characterContinuity := ?_, mixture := ?_, analytic := h.analytic,
    root := ?_, boundary := h.boundary }
  · change IsProbabilityMeasure (branchLaw.prod T.phaseMeasure)
    infer_instance
  · change (branchLaw.prod T.phaseMeasure).IsOpenPosMeasure
    infer_instance
  · intro s n a x hx perm
    exact congrArg (factor s * ·) (h.permutation (s.map Prod.snd) a x hx perm)
  · intro s n a
    exact contDiffOn_const.mul (h.smooth (s.map Prod.snd) a)
  · intro n a x hx
    exact (((continuous_of_discreteTopology : Continuous amplitude).comp continuous_fst).mul
      ((h.characterContinuity a x hx).comp continuous_snd))
  · intro n a x hx
    change (∫ p : Fin 3 × T.Character, amplitude p.1 * T.correlation (some p.2) a x
      ∂branchLaw.prod T.phaseMeasure) = 1 * T.correlation none a x
    change Fin n → T.Tag at a
    rw [integral_prod_mul amplitude (fun i => T.correlation (some i) a x), mean_amplitude, h.mixture a x hx]
  · intro n v x hx
    simpa [extend, factor, amplitude] using h.root v x hx

theorem radiusSlack (A ε : ℝ) (he : 0 < ε) :
    ∀ᶠ r : ℝ in nhdsWithin 0 (Set.Ioi 0), 2 * r ^ (A - ε/2) ≤ r ^ (A - ε) := by
  have hpos : 0 < ε/2 := by positivity
  have cont : Continuous (fun r : ℝ => r^(ε/2)) :=
    continuous_id.rpow_const (fun _ => Or.inr hpos.le)
  have lim : Tendsto (fun r : ℝ => r^(ε/2)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    simpa [Real.zero_rpow hpos.ne'] using (cont.tendsto 0).mono_left
      (nhdsWithin_le_nhds : nhdsWithin (0 : ℝ) (Set.Ioi 0) ≤ nhds 0)
  have lim2 : Tendsto (fun r : ℝ => 2 * r^(ε/2)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    simpa using lim.const_mul (2 : ℝ)
  filter_upwards [self_mem_nhdsWithin, lim2.eventually (Iio_mem_nhds (by norm_num : (0:ℝ)<1))]
    with r hr hsmall
  have hr' : 0 < r := hr
  have hpow : r^(A-ε/2) = r^(A-ε) * r^(ε/2) := by rw [← Real.rpow_add hr']; ring_nf
  rw [hpow]
  calc
    _ = r^(A-ε) * (2 * r^(ε/2)) := by ring
    _ ≤ r^(A-ε) * 1 := mul_le_mul_of_nonneg_left hsmall.le (Real.rpow_nonneg hr'.le _)
    _ = _ := mul_one _

private theorem norm_factor_le {X : Type} (s : Option (Fin 3 × X)) : ‖factor s‖ ≤ 2 := by
  rcases s with _ | ⟨k,x⟩
  · norm_num [factor]
  · fin_cases k <;> norm_num [factor,amplitude]

theorem extendedOPE (T : Hierarchy C) (h : T.OperatorProductExpansion) :
    (extend T).OperatorProductExpansion := by
  refine ⟨h.coefficients, ?_⟩
  intro I J _ _ a b M η c ε hM hη hc he D
  change I → T.Tag at a
  change J → T.Tag at b
  filter_upwards [h.remainder a b M η c (ε/2) hM hη hc (by positivity) D,
    radiusSlack ((D:ℝ)+1-T.weight a) ε he] with r hbound hslack
  intro x o y hx hy s
  have original := hbound x o y hx hy (s.map Prod.snd)
  let plain := T.grouped (s.map Prod.snd) a x b y
  let terms := fun (j : Fin (D+1)) (i : T.Channel j.val) =>
    T.coefficient a j.val i x o *
      T.grouped (s.map Prod.snd) (fun _ : Unit => ⟨j.val,T.actor j.val i⟩) (fun _ => o) b y
  change ‖plain - ∑ j, ∑ i, terms j i‖ ≤ _ at original
  have separate : ((extend T).grouped s a x b y -
      ∑ j : Fin (D+1), ∑ i : T.Channel j.val, T.coefficient a j.val i x o *
        (extend T).grouped s (fun _ : Unit => ⟨j.val,T.actor j.val i⟩) (fun _ => o) b y) =
      factor s * (plain - ∑ j, ∑ i, terms j i) := by
    rw [mul_sub]
    congr 1
    simp only [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_
    exact mul_left_comm (T.coefficient a j.val i x o) (factor s)
      (T.grouped (s.map Prod.snd) (fun _ : Unit => ⟨j.val,T.actor j.val i⟩) (fun _ => o) b y)
  calc
    _ = ‖factor s * (plain - ∑ j, ∑ i, terms j i)‖ := congrArg Norm.norm separate
    _ = _ := norm_mul _ _
    _ ≤ 2 * r ^ ((D:ℝ)+1 - T.weight a - ε/2) :=
      mul_le_mul (norm_factor_le s) original (norm_nonneg _) (by norm_num)
    _ ≤ _ := hslack

theorem extendedProperties (T : Hierarchy C) (o : ℕ → ℕ) (h : T.Properties o) :
    (extend T).Properties o := by
  refine ⟨?_, extendedReconstruction T h.reconstruction, extendedOPE T h.ope, ?_⟩
  · simpa only [extend, factor, Option.map_none, one_mul] using h.wilson
  · have ht : (extend T).traceTwo = T.traceTwo := by
      funext r
      simp [Hierarchy.traceTwo,extend,factor,amplitude]
    exact ⟨h.nonfree.centered, h.nonfree.amplitudePositive, ht.symm ▸ h.nonfree.shortDistance,
      ht.symm ▸ h.nonfree.excludes⟩

theorem vanishingPhase (T : Hierarchy C) (o : ℕ → ℕ) (h : T.Properties o) :
    ∃ T' : Hierarchy C, T'.Properties o ∧ ∃ x : T'.Character,
      ∀ n (v : Fin n → T'.Tag) (y : Points n), T'.correlation (some x) v y = 0 := by
  refine ⟨extend T, extendedProperties T o h, (0,T.selected), ?_⟩
  intro n v y
  simp [extend,factor,amplitude]

/-- At the public theorem's original quantifier order, the same Wilson family can be retained. -/
theorem jointWithVanishingPhase (h : JointExistence) :
    ∀ g : GaugeGroup, g.IsSimple → ∃ C : WilsonFamily g,
      WilsonRegularity C ∧ ∀ p : ℕ → ℕ, StrictMono p → ∃ q : ℕ → ℕ, StrictMono q ∧
        ∃ T : Hierarchy C, T.Properties (p ∘ q) ∧ ∃ x : T.Character,
          ∀ n (v : Fin n → T.Tag) (y : Points n), T.correlation (some x) v y = 0 := by
  intro g hg
  obtain ⟨C,reg,refineOrder⟩ := h g hg
  refine ⟨C,reg,?_⟩
  intro p hp
  obtain ⟨q,hq,T,ht⟩ := refineOrder p hp
  exact ⟨q,hq,vanishingPhase T (p ∘ q) ht⟩

/-- The empty cluster and empty spectator list already force a nonzero mixed singleton
when the empty mixed word is normalized. This uses only the public OPE. -/
theorem emptyOPE_requires_singleton (T : Hierarchy C) (h : T.OperatorProductExpansion)
    (unit : T.grouped none (Fin.elim0 : Fin 0 → T.Tag) Fin.elim0
        (Fin.elim0 : Fin 0 → T.Tag) Fin.elim0 = 1) :
    ∃ (j : Fin 1) (i : T.Channel j.val),
      T.grouped none (fun _ : Unit => ⟨j.val, T.actor j.val i⟩) (fun _ => 0)
        (Fin.elim0 : Fin 0 → T.Tag) Fin.elim0 ≠ 0 := by
  by_contra! zero
  have bound := h.remainder (Fin.elim0 : Fin 0 → T.Tag) (Fin.elim0 : Fin 0 → T.Tag)
    0 1 1 (1/2) (by norm_num) (by norm_num) (by norm_num) (by norm_num) 0
  have impossible : ∀ᶠ r : ℝ in nhdsWithin 0 (Set.Ioi 0), False := by
    filter_upwards [bound, self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds (Iio_mem_nhds (by norm_num : (0:ℝ)<1))]
      with r near pos small
    have within : Within r 0 1 (Fin.elim0 : Fin 0 → Spacetime) 0 :=
      ⟨fun i => i.elim0, fun i => i.elim0⟩
    have clear : Clear (0 : Spacetime) (Fin.elim0 : Fin 0 → Spacetime) 1 :=
      ⟨fun i => i.elim0, fun i => i.elim0⟩
    have row := near Fin.elim0 0 Fin.elim0 within clear none
    simp [unit,zero,Hierarchy.weight] at row
    have hr : 0 < r := pos
    linarith [Real.rpow_lt_one hr.le small (by norm_num : (0:ℝ) < 1-2⁻¹)]
  exact impossible.exists.elim fun _ hfalse => hfalse

#print axioms emptyOPE_requires_singleton
#print axioms jointWithVanishingPhase
end PhaseAudit
