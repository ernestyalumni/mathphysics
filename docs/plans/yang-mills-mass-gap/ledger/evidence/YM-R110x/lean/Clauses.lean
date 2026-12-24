import YM.RG.History
/-!
# YM-R110x: the clauses of hypothesis (S), derived from the definition of a selected history

`Clauses A p` lists what Section 2 of the note says about a history `A` on the cube with the period number `p`.
`clauses_of_selected`: every selected history satisfies them.  So the comparison of the note with the source is a
comparison of the note with the fields of `Clauses`.

`HypothesisS G` is hypothesis (S) in the terms of the source, `HypothesisS.clauses` the same in the terms of the note.

Two of the clauses are estimates and not definitions: the sum over the sites that bounds the remainder `E`
(`additive_le`), and the bound for the factor `g` when there is a large plaquette (`gas_le`).
-/
set_option autoImplicit false
noncomputable section
namespace YM.RG
open Lattice Wilson MeasureTheory Filter Set
open scoped Topology Matrix.Norms.Frobenius BigOperators

namespace Activities
variable {n : Side} {G : Gauge} {A : Activities G n} {p : BudgetPoint} {δ w : ℝ}

/-- Numbers that are charged to sites, with a budget per site. -/
theorem total_le {q : Site n → ℕ → ℝ} {b : ℕ → ℝ} {c : ℝ} (hb : Summable b)
    (hq : ∀ x, SumBudget (q x) c) (h : ∀ i, b i ≤ ∑ x, q x i) :
    ∑' i, b i ≤ (n.val : ℝ)^4 * c := by
  have h1 : ∑' i, b i ≤ ∑' i, ∑ x, q x i :=
    hb.tsum_le_tsum h (summable_sum fun x _ => (hq x).2.1)
  have h2 : ∑' i, ∑ x, q x i = ∑ x, ∑' i, q x i := Summable.tsum_finsetSum fun x _ => (hq x).2.1
  have h3 : ∑ x : Site n, ∑' i, q x i ≤ ∑ _x : Site n, c := Finset.sum_le_sum fun x _ => (hq x).2.2
  have h4 : ∑ _x : Site n, c = (n.val : ℝ)^4 * c := by
    rw [Finset.sum_const, Finset.card_univ, site_card, nsmul_eq_mul]; push_cast; rfl
  linarith

/-- The remainder is at most the number of sites times the budget per site. -/
theorem additive_le (H : A.Valid p δ w) (U : Config G n) : |A.additive p U| ≤ (n.val : ℝ)^4 * δ := by
  obtain ⟨b, hb, hB⟩ := H.boundE
  have hle : ∀ i, b i ≤ ∑ x, (if (A.reg i).site = x then p.mass (A.reg i).support (b i) else 0) := by
    intro i
    simp only [Finset.sum_ite_eq, Finset.mem_univ, if_true]
    exact p.loMass _ _ (hb i).1
  have hs : Summable b :=
    Summable.of_nonneg_of_le (fun i => (hb i).1) hle (summable_sum fun x _ => (hB x).2.1)
  have ht : ∀ i, ‖A.regularOccurrence p i U‖ ≤ b i := by
    intro i
    by_cases hh : Healthy p.threshold (A.reg i).support U
    · rw [regularOccurrence, masked_eq _ _ _ _ hh]
      exact (hb i).2 U hh [] (Nat.zero_le _) (by simp)
    · rw [regularOccurrence, masked_ne _ _ _ _ hh, norm_zero]; exact (hb i).1
  have h1 : ‖∑' i, A.regularOccurrence p i U‖ ≤ ∑' i, b i := tsum_of_norm_bounded hs.hasSum ht
  exact h1.trans (total_le hs hB hle)

/-- If some site is flagged, the empty family does not occur, and the sum over the nonempty families is small. -/
theorem gas_le (H : A.Valid p δ w) {U : Config G n} (h : flags p.threshold U ≠ ∅) :
    |A.gas p U| ≤ Real.exp ((n.val : ℝ)^4 * w) - 1 := by
  classical
  obtain ⟨b, hb, hB⟩ := H.boundK
  have h0 : ∀ i, 0 ≤ b i := fun i => (hb i).1
  have hle : ∀ i, b i ≤ ∑ x, (if x ∈ (A.forced i).support then p.mass (A.forced i).support (b i) else 0) := by
    intro i
    obtain ⟨x, hx⟩ := (A.forced i).inventory_ne.mono (A.forced i).inventory_sup
    have h1 := Finset.single_le_sum (f := fun y => if y ∈ (A.forced i).support then
      p.mass (A.forced i).support (b i) else 0) (fun y _ => (hB y).1 i) (Finset.mem_univ x)
    simp only [if_pos hx] at h1
    exact (p.loMass _ _ (h0 i)).trans h1
  have hs : Summable b := Summable.of_nonneg_of_le h0 hle (summable_sum fun x _ => (hB x).2.1)
  have htot : ∑' i, b i ≤ (n.val : ℝ)^4 * w := total_le hs hB hle
  let B (s : Finset ℕ) : ℝ := ∏ i ∈ s, b i - if s = ∅ then 1 else 0
  have hB0 : ∀ s, 0 ≤ B s := by
    intro s
    by_cases hs0 : s = ∅
    · simp [B, hs0]
    · simp only [B, if_neg hs0, sub_zero]; exact Finset.prod_nonneg fun i _ => h0 i
  have hterm : ∀ s, ‖A.gasOccurrence p s U‖ ≤ B s := by
    intro s
    by_cases hs0 : s = ∅
    · have hn : ¬ A.admissible p U s := by
        intro had
        apply h
        have h2 := had.2
        rw [hs0, Finset.biUnion_empty] at h2
        exact h2.symm
      rw [gasOccurrence, if_neg hn, norm_zero]; exact hB0 s
    · simp only [B, if_neg hs0, sub_zero]
      unfold gasOccurrence
      split
      · rw [norm_prod]; exact Finset.prod_le_prod (fun _ _ => norm_nonneg _) fun i _ => (hb i).2 U
      · rw [norm_zero]; exact Finset.prod_nonneg fun i _ => h0 i
  have hfin : ∀ S : Finset (Finset ℕ), ∑ s ∈ S, B s ≤ Real.exp (∑' i, b i) - 1 := by
    intro S
    have h1 : ∑ s ∈ S, B s ≤ ∑ s ∈ (S.biUnion id).powerset, B s := by
      apply Finset.sum_le_sum_of_subset_of_nonneg
      · intro s hs'; exact Finset.mem_powerset.2 (Finset.subset_biUnion_of_mem id hs')
      · intro s _ _; exact hB0 s
    have h2 : ∑ s ∈ (S.biUnion id).powerset, B s = ∏ i ∈ S.biUnion id, (1 + b i) - 1 := by
      simp only [B]
      rw [Finset.sum_sub_distrib, Finset.prod_one_add, Finset.sum_ite_eq']
      simp
    have h3 : ∏ i ∈ S.biUnion id, (1 + b i) ≤ Real.exp (∑ i ∈ S.biUnion id, b i) := by
      rw [Real.exp_sum]
      exact Finset.prod_le_prod (fun i _ => by linarith [h0 i]) fun i _ => by linarith [Real.add_one_le_exp (b i)]
    have h4 : ∑ i ∈ S.biUnion id, b i ≤ ∑' i, b i := hs.sum_le_tsum _ fun i _ => h0 i
    have h5 := Real.exp_le_exp.2 h4
    linarith
  have hsB : Summable B := summable_of_sum_le hB0 hfin
  have h5 : ∑' s, B s ≤ Real.exp (∑' i, b i) - 1 := hsB.tsum_le_of_sum_le hfin
  have h6 : ‖∑' s, A.gasOccurrence p s U‖ ≤ ∑' s, B s := tsum_of_norm_bounded hsB.hasSum hterm
  have h7 := Real.exp_le_exp.2 htot
  have h8 : |A.gas p U| ≤ ∑' s, B s := h6
  linarith
end Activities

/-- No flag means that no plaquette is large. -/
theorem flags_empty {n : Side} {G : Gauge} (t : ℝ) (U : Config G n) :
    flags t U = ∅ ↔ ∀ f : Face (Per n), G.chord (faceValue U f) ≤ t := by
  constructor
  · intro h f
    by_contra hf
    have hv : (touched f).Nonempty := by
      refine ⟨f.1, ?_⟩
      unfold touched
      rw [List.mem_toFinset]
      simp [square, visits]
    obtain ⟨x, hx⟩ := hv
    have h1 : x ∈ flags t U := (flags_spec t U x).2 ⟨f, hx, not_le.1 hf⟩
    rw [h] at h1; simp at h1
  · intro h
    rw [Finset.eq_empty_iff_forall_notMem]
    intro x hx
    obtain ⟨f, -, hf⟩ := (flags_spec t U x).1 hx
    exact absurd (h f) (not_le.2 hf)

namespace PathData
variable {n : Side} {G : Gauge}

/-- Without large plaquettes the square of the current counts everywhere. -/
theorem kept_of_small (c : Clip) {t : ℝ} (ht : 0 ≤ t) {U : Config G n}
    (h : ∀ f : Face (Per n), G.chord (faceValue U f) ≤ t) (x : Site n) : kept c t x U := fun f =>
  (h f).trans (le_mul_of_one_le_right ht (Real.one_le_exp (div_nonneg (Nat.cast_nonneg _) c.radius_pos.le)))

/-- The two constants of the clipped quadratic term. -/
theorem clip_small (R : PathData G) {c : Clip} (h : R.metric_zero c) : c.direct ≤ 1 ∧ c.linear < 1/16 := by
  have h1 : ∀ i : PlaqAxes, c.direct ≤ 1 := by
    intro i
    have h2 := h i i
    simp only [if_true] at h2
    have h3 : 0 ≤ ∑ k, R.symbol0 k i * R.symbol0 k i := Finset.sum_nonneg fun k _ => mul_self_nonneg _
    linarith
  have i : PlaqAxes := ⟨(0, 1), by decide⟩
  exact ⟨h1 i, by linarith [c.kink, h1 i]⟩
end PathData

/-- `μ = exp((log log b)²)`. -/
def mu (b : ℝ) : ℝ := Real.exp ((Real.log (Real.log b))^2)

/-- What Section 2 of the note says about a history on the cube with the period number `p`.
`b` is the bar, `P` the period, `L m` the block factors, `d N` their products. -/
structure Clauses {G : Gauge} (A : History G) (p : ℕ) : Prop where
  period_four : 4 ∣ (A.S.period p).val
  period_large : 100 * ((Real.log A.levels.clock.bar)^2 + 1) ≤ ((A.S.period p).val : ℝ)
  side_eq (m : ℕ) : (A.S.side m p).val = (A.S.period p).val * (A.S.denominator m).val
  den_zero : (A.S.denominator 0).val = 1
  den_succ (m : ℕ) : (A.S.denominator (m+1)).val = (A.S.denominator m).val * (A.S.block m).val
  blocks (m : ℕ) : Odd (A.S.block m).val ∧ 3 ≤ (A.S.block m).val
  /-- The block step from level `m+1` to level `m`: the radius of its patch, which is short against the cube, so the
  patch does not wind around it. -/
  patch_radius (m : ℕ) : (A.levels.clock.op m p).patch.radius = (A.levels.clock.J (m+1) + 3) * (A.S.block m).val
  patch_fits (m : ℕ) : 100 * ((A.levels.clock.op m p).patch.radius + 1) ≤ (A.S.side (m+1) p).val
  /-- The block step is a probability kernel (K1) and commutes with the gauge transformations (K2) and with the
  symmetries of the cube (K3). -/
  kernel (m : ℕ) (β : ℝ) : (A.levels.clock.op m p).IsKernel β G
  gauge (m : ℕ) (β : ℝ) (U : Config G (A.S.side (m+1) p)) (V : Config G (A.S.side m p)) (t) :
    (A.levels.clock.op m p).density β (Lattice.gauge t U)
      (Lattice.gauge (t ∘ (A.levels.clock.op m p).ratio.embed) V) = (A.levels.clock.op m p).density β U V
  symmetric (m : ℕ) (β : ℝ) (U : Config G (A.S.side (m+1) p)) (V : Config G (A.S.side m p)) (s : Signed)
      (b : Site (A.S.side m p)) :
    (A.levels.clock.op m p).density β (pull s ((A.levels.clock.op m p).ratio.embed b) U) (pull s b V) =
      (A.levels.clock.op m p).density β U V
  /-- (S1) -/
  finest (N : ℕ) : (A.rep N p N).eval = bare (A.β N p N)
  /-- (S2) -/
  steps (N m : ℕ) (h : m < N) :
    (A.rep N p m).eval = (A.levels.clock.op m p).push (A.β N p (m+1)) (A.rep N p (m+1)).eval
  /-- the integral is the same at every level: the partition function of the Wilson action on the finest lattice -/
  mass (N m : ℕ) (h : m ≤ N) :
    (∫ U, (A.rep N p m).eval U ∂prior G (A.S.side m p)) = partition G (A.S.side N p) (A.β N p N)
  /-- (S3) -/
  coarsest (N : ℕ) : A.β N p 0 = A.levels.clock.bar
  coupling (N m : ℕ) (h : m < N) :
    |A.β N p (m+1) - A.β N p m - G.slopeConstant * Real.log (A.S.block m).val| ≤ 1/16 * Real.log (A.S.block m).val
  asymptotic : Tendsto (fun N => A.β N p N / Real.log (A.S.denominator N).val) atTop (𝓝 G.slopeConstant)
  /-- (S4): the threshold for large plaquettes -/
  threshold (N : ℕ) : (A.rep N p 0).p.threshold = mu A.levels.clock.bar * (Real.sqrt A.levels.clock.bar)⁻¹
  /-- (S4): the form of the density.  The four sums of the action are those of `PathData.principal`. -/
  density (N : ℕ) (U : Config G (A.S.side 0 p)) : (A.rep N p 0).eval U =
    Real.exp ((A.rep N p 0).v * ((A.S.period p).val : ℝ)^4) *
      Real.exp (-(A.rep N p 0).path.inChannels (A.rep N p 0).clip (A.rep N p 0).p A.levels.clock.bar U
        - (A.rep N p 0).activities.additive (A.rep N p 0).p U) *
      (A.rep N p 0).activities.gas (A.rep N p 0).p U
  /-- (S4): the constants of the clipped quadratic term and the budgets of the coefficients -/
  clip (N : ℕ) : (A.rep N p 0).clip = (A.levels.params 0).clip
  budgets (N : ℕ) : (A.rep N p 0).path.Bounds (A.levels.params 0).clip (A.levels.params 0).width
    (A.levels.params 0).paths (2 * mu A.levels.clock.bar ^ A.levels.clock.theta (A.levels.clock.J 0))
  exponent : 0 < A.levels.clock.theta (A.levels.clock.J 0) ∧ A.levels.clock.theta (A.levels.clock.J 0) ≤ 1/4
  tail : (A.levels.params 0).clip.direct ≤ 1 ∧ (A.levels.params 0).clip.linear < 1/16
  /-- (S4): the remainder -/
  remainder (N : ℕ) (U : Config G (A.S.side 0 p)) :
    |(A.rep N p 0).activities.additive (A.rep N p 0).p U| ≤
      ((A.S.period p).val : ℝ)^4 * A.levels.clock.bar ^ (-(11/10) : ℝ)
  /-- (S4): the factor `g` -/
  no_large (N : ℕ) (U : Config G (A.S.side 0 p))
    (h : ∀ f : Face (Per (A.S.side 0 p)), G.chord (faceValue U f) ≤ (A.rep N p 0).p.threshold) :
    (A.rep N p 0).activities.gas (A.rep N p 0).p U = 1
  large (N : ℕ) (U : Config G (A.S.side 0 p))
    (h : ∃ f : Face (Per (A.S.side 0 p)), (A.rep N p 0).p.threshold < G.chord (faceValue U f)) :
    |(A.rep N p 0).activities.gas (A.rep N p 0).p U| ≤
      Real.exp (((A.S.period p).val : ℝ)^4 * Real.exp (-(mu A.levels.clock.bar ^ (1/5 : ℝ)))) - 1
  /-- (S5) -/
  stages (m : ℕ) : A.levels.clock.J m ≤ A.levels.clock.J 0 + m

namespace History
variable {G : Gauge} (A : History G)

theorem hatBeta_zero : A.levels.clock.hatBeta 0 = A.levels.clock.bar := by
  simp [Calendar.hatBeta]

theorem side_zero (p : ℕ) : (A.S.side 0 p).val = (A.S.period p).val := by
  simp [Schedule.side]

theorem log_block_pos (m : ℕ) : 0 < Real.log ((A.S.block m).val : ℝ) := by
  apply Real.log_pos
  have h := A.S.block_large m
  have h1 : 1 < (A.S.block m).val := by omega
  exact_mod_cast h1

variable {A}

theorem coupling_step (h : A.Selected) {N p m : ℕ} (hm : m < N) :
    |A.β N p (m+1) - A.β N p m - G.slopeConstant * Real.log (A.S.block m).val| ≤
      1/16 * Real.log (A.S.block m).val := by
  have h1 := (h.steps N p m hm).2
  have h2 := A.levels.fits.driftSmall m
  have hL := A.log_block_pos m
  have hJ : (4:ℝ) ≤ (A.levels.clock.J (m+1) : ℝ) := by exact_mod_cast A.levels.clock.adm (m+1)
  have h3 : (((A.levels.clock.J (m+1) : ℝ))^2)⁻¹ ≤ 1/16 := by
    have h16 : (16:ℝ) ≤ (A.levels.clock.J (m+1) : ℝ)^2 := by nlinarith
    have := inv_anti₀ (by norm_num : (0:ℝ) < 16) h16
    linarith
  have h4 : (A.levels.clock.params (m+1)).drift ≤
      (((A.levels.clock.J (m+1) : ℝ))^2)⁻¹ * Real.log ((A.S.block m).val : ℝ) := (div_le_iff₀ hL).1 h2
  exact h1.trans (h4.trans (mul_le_mul_of_nonneg_right h3 hL.le))

theorem coupling_limit (h : A.Selected) (p : ℕ) :
    Tendsto (fun N => A.β N p N / Real.log (A.S.denominator N).val) atTop (𝓝 G.slopeConstant) := by
  have hsc : ∀ N, Real.log ((A.S.denominator N).val : ℝ) = A.S.scale N := by
    intro N; simp [Schedule.scale, Schedule.a]
  rw [Metric.tendsto_nhds]
  intro ε hε
  have h1 := h.running (ε/2) (half_pos hε)
  have h2 : ∀ᶠ N in atTop, A.levels.clock.bar / A.S.scale N < ε/2 :=
    (tendsto_const_nhds.div_atTop A.S.divergent).eventually (gt_mem_nhds (half_pos hε))
  have h3 : ∀ᶠ N in atTop, 0 < A.S.scale N := A.S.divergent.eventually (eventually_gt_atTop 0)
  filter_upwards [h1, h2, h3] with N h1 h2 h3
  have h4 := h1 N p le_rfl
  have hb := A.levels.clock.bar_pos
  rw [Real.dist_eq, hsc]
  have e : A.β N p N / A.S.scale N - G.slopeConstant =
      (A.β N p N - A.levels.clock.hatBeta N) / A.S.scale N + A.levels.clock.bar / A.S.scale N := by
    unfold Calendar.hatBeta
    change _ = (A.β N p N - (A.levels.clock.bar + G.slopeConstant * A.S.scale N)) / A.S.scale N + _
    field_simp
    ring
  rw [e]
  have h5 : |(A.β N p N - A.levels.clock.hatBeta N) / A.S.scale N| ≤ ε/2 := by
    rw [abs_div, abs_of_pos h3, div_le_iff₀ h3]; exact h4
  have h6 : |A.levels.clock.bar / A.S.scale N| = A.levels.clock.bar / A.S.scale N := abs_of_pos (div_pos hb h3)
  calc _ ≤ |(A.β N p N - A.levels.clock.hatBeta N) / A.S.scale N| + |A.levels.clock.bar / A.S.scale N| := abs_add_le _ _
    _ < ε := by rw [h6]; linarith

theorem clauses_of_selected (h : A.Selected) (p : ℕ) : Clauses A p := by
  have hc : ∀ N, A.Conv N p 0 := fun N => h.represents N p 0 (Nat.zero_le N)
  have hbar := A.hatBeta_zero
  have hpos := A.levels.clock.bar_pos
  have hmon : A.levels.clock.monitor 0 = mu A.levels.clock.bar := by
    unfold Calendar.monitor mu; rw [hbar]
  have hcoup : A.levels.clock.hatCoupling 0 = (Real.sqrt A.levels.clock.bar)⁻¹ := by
    unfold Calendar.hatCoupling; rw [hbar]
  have hall : A.levels.clock.allowance 0 = A.levels.clock.bar ^ (-(11/10) : ℝ) := by
    unfold Calendar.allowance
    rw [hcoup, Real.sqrt_eq_rpow, ← Real.rpow_neg hpos.le, ← Real.rpow_mul hpos.le]
    norm_num
  have hfor : A.levels.clock.forcedAllowance 0 = Real.exp (-(mu A.levels.clock.bar ^ (1/5 : ℝ))) := by
    unfold Calendar.forcedAllowance; rw [hmon]
  have hthr : ∀ N, (A.rep N p 0).p.threshold = mu A.levels.clock.bar * (Real.sqrt A.levels.clock.bar)⁻¹ := by
    intro N
    rw [(hc N).vac]
    change A.levels.clock.hatCoupling 0 * A.levels.clock.monitor 0 = _
    rw [hcoup, hmon, mul_comm]
  have hside : ((A.S.side 0 p).val : ℝ) = ((A.S.period p).val : ℝ) := by rw [A.side_zero p]
  have hB : ∀ N, (A.rep N p 0).path.Bounds (A.levels.params 0).clip (A.levels.params 0).width
      (A.levels.params 0).paths (2 * mu A.levels.clock.bar ^ A.levels.clock.theta (A.levels.clock.J 0)) := by
    intro N
    have h1 := (hc N).good.paths
    rw [(hc N).clip] at h1
    have h2 : A.levels.clock.loopCap 0 = 2 * mu A.levels.clock.bar ^ A.levels.clock.theta (A.levels.clock.J 0) := by
      unfold Calendar.loopCap; rw [hmon]
    rw [← h2]; exact h1
  refine
    { period_four := A.S.period_four p
      period_large := ?_
      side_eq := fun m => by simp [Schedule.side]
      den_zero := by simp
      den_succ := fun m => by simp [Schedule.denominator]
      blocks := fun m => ⟨A.S.block_odd m, A.S.block_large m⟩
      patch_radius := fun m => rfl
      patch_fits := fun m => A.levels.fits.fitsPatch m p
      kernel := fun m β => A.levels.transition_mass m p β
      gauge := fun m β U V t => (A.levels.blocks m p).gauge β U V t
      symmetric := fun m β U V s b => (A.levels.blocks m p).symmetric β U V s b
      finest := fun N => (h.starts N p).2
      steps := fun N m hm => (h.steps N p m hm).1
      mass := fun N m hm => History.partition_eq A h N p m hm
      coarsest := fun N => h.reaches N p
      coupling := fun N m hm => coupling_step h hm
      asymptotic := coupling_limit h p
      threshold := hthr
      density := ?_
      clip := fun N => (hc N).clip
      budgets := hB
      exponent := ?_
      tail := (A.rep 0 p 0).path.clip_small (hB 0).metric
      remainder := ?_
      no_large := ?_
      large := ?_
      stages := ?_ }
  · have h1 := A.levels.fits.sizeT 0 p
    have h2 : ((100 * (A.levels.clock.coverSize 0 + 1) : ℕ) : ℝ) ≤ ((A.S.side 0 p).val : ℝ) := by exact_mod_cast h1
    have h3 : (Real.log (A.levels.clock.hatBeta 0))^2 ≤ (A.levels.clock.coverSize 0 : ℝ) := Nat.le_ceil _
    rw [hbar] at h3
    rw [hside] at h2
    push_cast at h2
    linarith
  · intro N U
    have h1 : (A.rep N p 0).beta = A.levels.clock.bar := h.reaches N p
    have h2 : (Fintype.card (Site (A.S.side 0 p)) : ℝ) = ((A.S.period p).val : ℝ)^4 := by
      rw [site_card]; push_cast; rw [hside]
    unfold Rep.eval Rep.exponent
    rw [h1, h2, ← Real.exp_add]
    congr 2
    ring
  · have h1 := A.levels.fits.thetaRange 0
    refine ⟨h1.1, h1.2.trans ?_⟩
    have hJ : (4:ℝ) ≤ (A.levels.clock.J 0 : ℝ) := by exact_mod_cast A.levels.clock.adm 0
    have := inv_anti₀ (by norm_num : (0:ℝ) < 4) hJ
    linarith
  · intro N U
    have h1 := Activities.additive_le (hc N).good.labels U
    rw [hall, hside] at h1
    exact h1
  · intro N U hU
    exact Activities.gas_one _ _ ((flags_empty _ U).2 hU)
  · intro N U hU
    have hne : flags (A.rep N p 0).p.threshold U ≠ ∅ := by
      intro he
      obtain ⟨f, hf⟩ := hU
      exact absurd ((flags_empty _ U).1 he f) (not_le.2 hf)
    have h1 := Activities.gas_le (hc N).good.labels hne
    rw [hfor, hside] at h1
    exact h1
  · intro m
    induction m with
    | zero => simp
    | succ m ih => have := A.levels.fits.stepSlow m; omega
end History

/-- Hypothesis (S) of the note YM-R110x for a group `G`, in the terms of the source.  Order of the choices: first the
kernel, the stages, the first stage, the exponents, the block factors, `C` and `q`; then an arbitrary lower bound
`β₀` for the bar; then the history. -/
def HypothesisS (G : Gauge) : Prop :=
  ∃ K : KernelChoices, K.penalty = 3 ∧ K.frame_cut ≤ 1/5 ∧ K.predictor_cut ≤ 1 ∧
    ∃ (stage : ℕ → Stage) (first : ℕ) (θ : ℕ → ℝ) (factor : ℕ → Side) (C : ℝ) (q : ℕ), 0 ≤ C ∧
      ∀ β₀ : ℝ, ∃ A : History G, A.Selected ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.stage = stage ∧
        A.levels.clock.J 0 = first ∧ A.levels.clock.J 1 = first ∧
        A.levels.clock.theta = θ ∧ A.levels.clock.factor = factor ∧
        β₀ ≤ A.levels.clock.bar ∧
        (∀ k, (A.S.period k).val = (A.S.period 0).val + 4*k) ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q

/-- The same hypothesis in the terms of the note.  `clip.direct`, `clip.linear`, `σ`, `c`, `θ₀`, `C`, `q` are the
constants called lambda, lambda', sigma, C_S, theta, C_S, q there, and `first` is J_*.  They do not depend on `β₀`. -/
theorem HypothesisS.clauses {G : Gauge} (h : HypothesisS G) :
    ∃ (K : KernelChoices) (clip : Clip) (σ c θ₀ C : ℝ) (q first : ℕ),
      K.penalty = 3 ∧ K.frame_cut ≤ 1/5 ∧ K.predictor_cut ≤ 1 ∧
      0 < σ ∧ 0 < c ∧ 0 < θ₀ ∧ θ₀ ≤ 1/4 ∧ clip.direct ≤ 1 ∧ clip.linear < 1/16 ∧
      ∀ β₀ : ℝ, ∃ A : History G, β₀ ≤ A.levels.clock.bar ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.J 0 = first ∧
        (A.levels.params 0).clip = clip ∧ (A.levels.params 0).width = σ ∧ (A.levels.params 0).paths = c ∧
        A.levels.clock.theta (A.levels.clock.J 0) = θ₀ ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q ∧
        (∀ k, (A.S.period k).val = (A.S.period 0).val + 4*k) ∧ ∀ p, Clauses A p := by
  obtain ⟨K, h1, h2, h3, stage, first, θ, factor, C, q, -, H⟩ := h
  have par : ∀ A : History G, A.levels.clock.stage = stage → A.levels.clock.J 0 = first →
      A.levels.params 0 = stage first := by
    intro A e1 e2
    change A.levels.clock.stage (A.levels.clock.J 0) = _
    rw [e1, e2]
  obtain ⟨A, hA, -, e1, e2, -, e3, -, -, -, -⟩ := H 0
  have c0 := History.clauses_of_selected hA 0
  have ht := c0.tail
  have hx := c0.exponent
  rw [par A e1 e2] at ht
  rw [e2, e3] at hx
  refine ⟨K, (stage first).clip, (stage first).width, (stage first).paths, θ first, C, q, first, h1, h2, h3,
    (stage first).width_pos, (stage first).paths_pos, hx.1, hx.2, ht.1, ht.2, fun β₀ => ?_⟩
  obtain ⟨A, hA, e0, e1, e2, -, e3, -, hb, hk, hP⟩ := H β₀
  refine ⟨A, hb, e0, e2, ?_, ?_, ?_, ?_, hP, hk, fun p => History.clauses_of_selected hA p⟩
  · rw [par A e1 e2]
  · rw [par A e1 e2]
  · rw [par A e1 e2]
  · rw [e2, e3]
end YM.RG
#print axioms YM.RG.History.clauses_of_selected
#print axioms YM.RG.HypothesisS.clauses
