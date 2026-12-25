import Clauses
/-!
# YM-R110xq, hypothesis (S′): the form of the density at every level of the first stage

`LevelClauses A N p m`: clause (S4) of the text for the density of level `m` of a history of depth `N`.  The number `b` of the
text is replaced by `hatBeta m = bar + s_G log d_m` in the threshold and in the bounds, and by the coupling `β N p m` in front of
the action; the volume is that of level `m`.
The last four clauses are not in the text, because the small-torus theorem does not need them; the note YM-R110xv does.  There
they are called (L2), (L3), (L4): where the square of the current is left out, the remainder as a sum of local terms, and the
factor `g` as a sum over sets of clusters.  (L1), the range of a block step, is `Clauses.patch_radius`.
`level_clauses`: every selected history satisfies all of them at every level `m ≤ N`, with the constants of the stage `J m`.

`HypothesisLevels G e`: hypothesis (S) with one more clause: the first stage governs all steps up to the logarithmic scale
`e bar`, for a function `e` that is given before all constants.  `History.first_stage`: then the stage of level `m` is the first
one as soon as `log d_(m-1) < e bar`.
`HypothesisLevels.levels`: the hypothesis in the terms of the notes.  With `e x = 2 log x` it covers all levels with `d_m < bar^2`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.RG
open Lattice Wilson MeasureTheory Filter Set
open scoped Topology Matrix.Norms.Frobenius BigOperators

/-- The weight of a support: `exp (κ cov)`, with `cov` the least number of boxes of radius `⌈(log b_m)²⌉` with connected union
that cover it. -/
def cost {G : Gauge} (A : History G) (m : ℕ) {n : Side} (S : Support n) : ℝ :=
  Real.exp ((A.levels.params m).supportExponent * coverNumber (Nat.ceil ((Real.log (A.levels.clock.hatBeta m))^2)) S)

/-- The supports of the clusters in `s` are disjoint, and their inventories make up the flagged set. -/
def ExactCover {G : Gauge} {n : Side} (t : ℝ) (S X : ℕ → Support n) (s : Finset ℕ) (U : Config G n) : Prop :=
  (s : Set ℕ).Pairwise (fun i j => Disjoint (S i) (S j)) ∧ s.biUnion X = flags t U

/-- The product of the weights over a set `s` of clusters if it is an exact cover, otherwise 0. -/
def clusterTerm {G : Gauge} {n : Side} (t : ℝ) (S X : ℕ → Support n) (K : ℕ → Config G n → ℝ) (s : Finset ℕ)
    (U : Config G n) : ℝ := by
  classical
  exact if ExactCover t S X s U then ∏ i ∈ s, K i U else 0

/-- Clause (S4) at the level `m` of a history of depth `N` on the cube with the period number `p`.  Here `b_m` is
`A.levels.clock.hatBeta m`. -/
structure LevelClauses {G : Gauge} (A : History G) (N p m : ℕ) : Prop where
  scale : A.levels.clock.hatBeta m = A.levels.clock.bar + G.slopeConstant * Real.log (A.S.denominator m).val
  band : A.levels.clock.hatBeta m / 2 ≤ A.β N p m ∧ A.β N p m ≤ 2 * A.levels.clock.hatBeta m
  near : |A.β N p m - A.levels.clock.hatBeta m| ≤ 1/16 * Real.log (A.S.denominator m).val
  threshold : (A.rep N p m).p.threshold = mu (A.levels.clock.hatBeta m) * (Real.sqrt (A.levels.clock.hatBeta m))⁻¹
  density (U : Config G (A.S.side m p)) : (A.rep N p m).eval U =
    Real.exp ((A.rep N p m).v * ((A.S.side m p).val : ℝ)^4) *
      Real.exp (-(A.rep N p m).path.inChannels (A.rep N p m).clip (A.rep N p m).p (A.β N p m) U
        - (A.rep N p m).activities.additive (A.rep N p m).p U) *
      (A.rep N p m).activities.gas (A.rep N p m).p U
  clip : (A.rep N p m).clip = (A.levels.params m).clip
  budgets : (A.rep N p m).path.Bounds (A.levels.params m).clip (A.levels.params m).width
    (A.levels.params m).paths (2 * mu (A.levels.clock.hatBeta m) ^ A.levels.clock.theta (A.levels.clock.J m))
  remainder (U : Config G (A.S.side m p)) :
    |(A.rep N p m).activities.additive (A.rep N p m).p U| ≤
      ((A.S.side m p).val : ℝ)^4 * A.levels.clock.hatBeta m ^ (-(11/10) : ℝ)
  no_large (U : Config G (A.S.side m p))
    (h : ∀ f : Face (Per (A.S.side m p)), G.chord (faceValue U f) ≤ (A.rep N p m).p.threshold) :
    (A.rep N p m).activities.gas (A.rep N p m).p U = 1
  large (U : Config G (A.S.side m p))
    (h : ∃ f : Face (Per (A.S.side m p)), (A.rep N p m).p.threshold < G.chord (faceValue U f)) :
    |(A.rep N p m).activities.gas (A.rep N p m).p U| ≤
      Real.exp (((A.S.side m p).val : ℝ)^4 * Real.exp (-(mu (A.levels.clock.hatBeta m) ^ (1/5 : ℝ)))) - 1
  /-- (L2): the square of the current at `x` is left out only if a plaquette `f` exceeds the threshold by the factor
  `exp (dist (x, f) / R)`. -/
  left_out (x : Site (A.S.side m p)) (U : Config G (A.S.side m p))
    (h : ¬ PathData.kept (A.levels.params m).clip (A.rep N p m).p.threshold x U) :
    ∃ f : Face (Per (A.S.side m p)), (A.rep N p m).p.threshold *
      Real.exp (separation x f.1 / (A.levels.params m).clip.relaxation) < G.chord (faceValue U f)
  /-- (L3): the remainder is a sum of local, gauge invariant terms. A term counts only if its support is not flagged. -/
  local_terms : ∃ (S : ℕ → Support (A.S.side m p)) (y : ℕ → Site (A.S.side m p))
      (F : ℕ → Config G (A.S.side m p) → ℝ) (c : ℕ → ℝ),
    (∀ i, y i ∈ S i ∧ 0 ≤ c i ∧ LocalOn (S i) (F i) ∧ GaugeInvariant (F i)) ∧
    (∀ i U, Disjoint (S i) (flags (A.rep N p m).p.threshold U) → |F i U| ≤ c i) ∧
    (∀ U, (A.rep N p m).activities.additive (A.rep N p m).p U =
      ∑' i, masked (A.rep N p m).p.threshold (S i) (F i) U) ∧
    ∀ x, SumBudget (fun i => if y i = x then cost A m (S i) * c i else 0) (A.levels.clock.hatBeta m ^ (-(11/10) : ℝ))
  /-- (L4): the factor `g` is a sum over the sets of clusters with disjoint supports whose inventories make up the flagged set. -/
  clusters : ∃ (S X : ℕ → Support (A.S.side m p)) (K : ℕ → Config G (A.S.side m p) → ℝ) (c : ℕ → ℝ),
    (∀ i, (X i).Nonempty ∧ X i ⊆ S i ∧ 0 ≤ c i ∧ GaugeInvariant (K i)) ∧
    (∀ i U V, Agrees (S i) U V → S i ∩ flags (A.rep N p m).p.threshold U = S i ∩ flags (A.rep N p m).p.threshold V →
      K i U = K i V) ∧
    (∀ i U, K i U ≠ 0 → S i ∩ flags (A.rep N p m).p.threshold U = X i) ∧
    (∀ i U, |K i U| ≤ c i) ∧
    (∀ U, (A.rep N p m).activities.gas (A.rep N p m).p U =
      ∑' s : Finset ℕ, clusterTerm (A.rep N p m).p.threshold S X K s U) ∧
    ∀ x, SumBudget (fun i => if x ∈ S i then cost A m (S i) * c i else 0)
      (Real.exp (-(mu (A.levels.clock.hatBeta m) ^ (1/5 : ℝ))))

namespace History
variable {G : Gauge} {A : History G}

theorem scale_log (A : History G) (m : ℕ) : A.S.scale m = Real.log ((A.S.denominator m).val : ℝ) := by
  simp [Schedule.scale, Schedule.a]

theorem coupling_near (h : A.Selected) {N p m : ℕ} (hm : m ≤ N) :
    |A.β N p m - A.levels.clock.hatBeta m| ≤ 1/16 * Real.log ((A.S.denominator m).val : ℝ) := by
  have e : ∀ j, A.levels.clock.hatBeta j =
      A.levels.clock.bar + G.slopeConstant * Real.log ((A.S.denominator j).val : ℝ) := by
    intro j; unfold Calendar.hatBeta; rw [← scale_log A j]
  induction m with
  | zero => rw [h.reaches N p, e 0]; simp
  | succ m ih =>
    have h1 := ih (by omega)
    have h2 := coupling_step h (p := p) (Nat.lt_of_succ_le hm)
    have h3 : Real.log ((A.S.denominator (m+1)).val : ℝ) =
        Real.log ((A.S.denominator m).val : ℝ) + Real.log ((A.S.block m).val : ℝ) := by
      rw [← Real.log_mul (by exact_mod_cast (A.S.denominator m).pos.ne') (by exact_mod_cast (A.S.block m).pos.ne')]
      congr 1; simp [Schedule.denominator]
    rw [e m] at h1
    rw [e (m+1), h3]
    have k1 := abs_le.1 h1
    have k2 := abs_le.1 h2
    rw [abs_le]
    constructor
    · linarith [k1.1, k2.1]
    · linarith [k1.2, k2.2]

/-- **Every selected history has a density of the form (S4) at every level**, with the constants of the stage of the level. -/
theorem level_clauses (h : A.Selected) {N p m : ℕ} (hm : m ≤ N) : LevelClauses A N p m := by
  have hc : A.Conv N p m := h.represents N p m hm
  have hpos : 0 < A.levels.clock.hatBeta m := zero_lt_one.trans (A.levels.fits.delayed m)
  have hmon : A.levels.clock.monitor m = mu (A.levels.clock.hatBeta m) := rfl
  have hcoup : A.levels.clock.hatCoupling m = (Real.sqrt (A.levels.clock.hatBeta m))⁻¹ := rfl
  have hall : A.levels.clock.allowance m = A.levels.clock.hatBeta m ^ (-(11/10) : ℝ) := by
    unfold Calendar.allowance
    rw [hcoup, Real.sqrt_eq_rpow, ← Real.rpow_neg hpos.le, ← Real.rpow_mul hpos.le]
    norm_num
  have hcost : ∀ (S : Support (A.S.side m p)) (c : ℝ), (A.rep N p m).p.mass S c = cost A m S * c := by
    intro S c; rw [hc.vac]; rfl
  have hfor : A.levels.clock.forcedAllowance m = Real.exp (-(mu (A.levels.clock.hatBeta m) ^ (1/5 : ℝ))) := by
    unfold Calendar.forcedAllowance; rw [hmon]
  refine
    { scale := by unfold Calendar.hatBeta; rw [← scale_log A m]
      band := hc.band
      near := coupling_near h hm
      threshold := ?_
      density := fun U => ?_
      clip := hc.clip
      budgets := ?_
      remainder := fun U => ?_
      no_large := fun U hU => Activities.gas_one _ _ ((flags_empty _ U).2 hU)
      large := fun U hU => ?_
      left_out := fun x U h => ?_
      local_terms := ?_
      clusters := ?_ }
  · rw [hc.vac]
    change A.levels.clock.hatCoupling m * A.levels.clock.monitor m = _
    rw [hcoup, hmon, mul_comm]
  · have h2 : (Fintype.card (Site (A.S.side m p)) : ℝ) = ((A.S.side m p).val : ℝ)^4 := by rw [site_card]; push_cast; rfl
    unfold Rep.eval Rep.exponent
    rw [h2, ← Real.exp_add]
    congr 2
    ring
  · have h1 := hc.good.paths
    rw [hc.clip] at h1
    have h2 : A.levels.clock.loopCap m =
        2 * mu (A.levels.clock.hatBeta m) ^ A.levels.clock.theta (A.levels.clock.J m) := by
      unfold Calendar.loopCap; rw [hmon]
    rw [← h2]; exact h1
  · have h1 := Activities.additive_le hc.good.labels U
    rw [hall] at h1
    exact h1
  · have hne : flags (A.rep N p m).p.threshold U ≠ ∅ := by
      intro he
      obtain ⟨f, hf⟩ := hU
      exact absurd ((flags_empty _ U).1 he f) (not_le.2 hf)
    have h1 := Activities.gas_le hc.good.labels hne
    rw [hfor] at h1
    exact h1
  · obtain ⟨f, hf⟩ := not_forall.1 h
    exact ⟨f, not_le.1 hf⟩
  · obtain ⟨c, hb, hB⟩ := hc.good.labels.boundE
    refine ⟨fun i => ((A.rep N p m).activities.reg i).support, fun i => ((A.rep N p m).activities.reg i).site,
      (A.rep N p m).activities.E, c, fun i => ⟨((A.rep N p m).activities.reg i).anchor, (hb i).1,
        (hc.good.labels.regular.smooth i).sites, (hc.good.labels.regular.smooth i).symmetry⟩,
      fun i U hU => (hb i).2 U hU [] (Nat.zero_le _) (by simp), fun U => rfl, fun x => ?_⟩
    have h1 := hB x
    rw [hall] at h1
    simpa only [hcost] using h1
  · obtain ⟨c, hb, hB⟩ := hc.good.labels.boundK
    refine ⟨fun i => ((A.rep N p m).activities.forced i).support, fun i => ((A.rep N p m).activities.forced i).inventory,
      (A.rep N p m).activities.K, c, fun i => ⟨((A.rep N p m).activities.forced i).inventory_ne,
        ((A.rep N p m).activities.forced i).inventory_sup, (hb i).1, hc.good.labels.forced.sym i⟩,
      fun i U V h1 h2 => hc.good.labels.forced.reads i U V h1 h2, fun i U h1 => (hc.good.labels.forced.permit i U h1).1,
      fun i U => (hb i).2 U, fun U => rfl, fun x => ?_⟩
    have h1 := hB x
    rw [hfor] at h1
    simpa only [hcost] using h1
end History

/-- Hypothesis (S′) in the terms of the source: `HypothesisS` with one more clause.  A step that does not belong to the first
stage starts at a level whose logarithmic scale is at least `e bar`. -/
def HypothesisLevels (G : Gauge) (e : ℝ → ℝ) : Prop :=
  ∃ K : KernelChoices, K.penalty = 3 ∧ K.frame_cut ≤ 1/5 ∧ K.predictor_cut ≤ 1 ∧
    ∃ (stage : ℕ → Stage) (first : ℕ) (θ : ℕ → ℝ) (factor : ℕ → Side) (C : ℝ) (q : ℕ), 0 ≤ C ∧
      ∀ β₀ : ℝ, ∃ A : History G, A.Selected ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.stage = stage ∧
        A.levels.clock.J 0 = first ∧ A.levels.clock.J 1 = first ∧
        A.levels.clock.theta = θ ∧ A.levels.clock.factor = factor ∧
        β₀ ≤ A.levels.clock.bar ∧
        (∀ k, (A.S.period k).val = (A.S.period 0).val + 4*k) ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q ∧
        ∀ m, first < A.levels.clock.J (m+1) → e A.levels.clock.bar ≤ A.S.scale m

theorem HypothesisLevels.toS {G : Gauge} {e : ℝ → ℝ} (h : HypothesisLevels G e) : HypothesisS G := by
  obtain ⟨K, h1, h2, h3, stage, first, θ, factor, C, q, hC, H⟩ := h
  refine ⟨K, h1, h2, h3, stage, first, θ, factor, C, q, hC, fun β₀ => ?_⟩
  obtain ⟨A, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, -⟩ := H β₀
  exact ⟨A, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10⟩

/-- The levels of the first stage. -/
theorem History.first_stage {G : Gauge} {A : History G} {first : ℕ} {x : ℝ} (h0 : A.levels.clock.J 0 = first)
    (hx : ∀ m, first < A.levels.clock.J (m+1) → x ≤ A.S.scale m) {m : ℕ}
    (hm : ∀ j, j + 1 = m → Real.log ((A.S.denominator j).val : ℝ) < x) : A.levels.clock.J m = first := by
  cases m with
  | zero => exact h0
  | succ j =>
    have h1 := hm j rfl
    have h2 : first ≤ A.levels.clock.J (j+1) := by rw [← h0]; exact A.levels.fits.mono (Nat.zero_le _)
    by_contra h3
    have h4 := hx j (lt_of_le_of_ne h2 (Ne.symm h3))
    rw [A.scale_log j] at h4
    linarith

/-- **Hypothesis (S′) in the terms of the notes.**  The constants `clip.direct`, `clip.linear`, `clip.relaxation`, `σ`, `c`, `κ`,
`θ₀`, `C`, `q`, `first`, the block factor `L` and `K` are chosen before the bar.  For arbitrarily large bars `b` there is a history of arbitrary depth that satisfies the
clauses of the text and, at every level `m ≤ N` with `log d_(m-1) < e b`, the clause (S4) of that level with the same constants;
all steps up to this level have the block factor `L`. -/
theorem HypothesisLevels.levels {G : Gauge} {e : ℝ → ℝ} (h : HypothesisLevels G e) :
    ∃ (K : KernelChoices) (clip : Clip) (σ c κ θ₀ C : ℝ) (q first : ℕ) (L : Side),
      K.penalty = 3 ∧ K.frame_cut ≤ 1/5 ∧ K.predictor_cut ≤ 1 ∧
      0 < σ ∧ 0 < c ∧ 0 < κ ∧ 0 < θ₀ ∧ θ₀ ≤ 1/4 ∧ clip.direct ≤ 1 ∧ clip.linear < 1/16 ∧
      ∀ β₀ : ℝ, ∃ A : History G, A.Selected ∧ β₀ ≤ A.levels.clock.bar ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.J 0 = first ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q ∧
        (∀ k, (A.S.period k).val = (A.S.period 0).val + 4*k) ∧ (∀ p, Clauses A p) ∧
        ∀ m, (∀ j, j + 1 = m → Real.log ((A.S.denominator j).val : ℝ) < e A.levels.clock.bar) →
          A.levels.clock.J m = first ∧ (∀ j, j + 1 = m → A.S.block j = L) ∧
          (A.levels.params m).clip = clip ∧ (A.levels.params m).width = σ ∧ (A.levels.params m).paths = c ∧
          (A.levels.params m).supportExponent = κ ∧ A.levels.clock.theta (A.levels.clock.J m) = θ₀ ∧
          ∀ N p, m ≤ N → LevelClauses A N p m := by
  obtain ⟨K, h1, h2, h3, stage, first, θ, factor, C, q, -, H⟩ := h
  have par : ∀ A : History G, A.levels.clock.stage = stage → ∀ m, A.levels.clock.J m = first →
      A.levels.params m = stage first := by
    intro A e1 m e2
    change A.levels.clock.stage (A.levels.clock.J m) = _
    rw [e1, e2]
  obtain ⟨A, hA, -, e1, e2, -, e3, -, -, -, -, -⟩ := H 0
  have c0 := History.clauses_of_selected hA 0
  have ht := c0.tail
  have hx := c0.exponent
  rw [par A e1 0 e2] at ht
  rw [e2, e3] at hx
  refine ⟨K, (stage first).clip, (stage first).width, (stage first).paths, (stage first).supportExponent, θ first, C, q, first,
    factor first, h1, h2, h3, (stage first).width_pos, (stage first).paths_pos, (stage first).price_pos, hx.1, hx.2, ht.1, ht.2,
    fun β₀ => ?_⟩
  obtain ⟨A, hA, e0, e1, e2, -, e3, e4, hb, hk, hP, hl⟩ := H β₀
  refine ⟨A, hA, hb, e0, e2, hP, hk, fun p => History.clauses_of_selected hA p, fun m hm => ?_⟩
  have hJ : A.levels.clock.J m = first := History.first_stage e2 hl hm
  refine ⟨hJ, fun j hj => ?_, ?_, ?_, ?_, ?_, ?_, fun N p hN => History.level_clauses hA hN⟩
  · subst hj
    have h5 := A.levels.fits.sameFactor j
    rw [hJ, e4] at h5
    exact h5.symm
  · rw [par A e1 m hJ]
  · rw [par A e1 m hJ]
  · rw [par A e1 m hJ]
  · rw [par A e1 m hJ]
  · rw [hJ, e3]
end YM.RG
#print axioms YM.RG.History.level_clauses
#print axioms YM.RG.HypothesisLevels.levels
