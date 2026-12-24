import SectorStep
import Clauses
import YM.Trace2.BareEstimate
/-!
# YM-R110x, Proposition 8: the sectors keep their weights

`P A N p m H`: the probability, under the density of level `m` of a history of depth `N`, that the component field is flat
with holonomies in `H`.  `sectors_keep`: for a group with a large enough slope and for a large enough bar this number is
the same at the finest and at the coarsest level up to `14 P^4 exp (-bar/2)`, for all depths `N` and all sets `H`.

The estimate for the finest lattice (Lemma 6 of the note) is `YM.Trace2.BareEstimate.bare_tail` of the source: a chessboard
estimate for one plaquette, for every compact gauge group.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sectors
open Lattice Wilson RG MeasureTheory Set Filter
open scoped BigOperators Topology Matrix.Norms.Frobenius
open Trace2.BareEstimate (levy bare_tail)

variable {G : Gauge} {Γ : Type*} [Group Γ] {π : G.El →* Γ}

/-! ### The finest lattice -/

theorem law_real {n : Side} (β : ℝ) {E : Set (Config G n)} (hE : MeasurableSet E) :
    (∫ U in E, bare β U ∂prior G n) = (law G n β).real E * partition G n β := by
  have h3 : (law G n β).real E = ∫ U in E, bare β U / partition G n β ∂prior G n := by
    rw [integral_eq_lintegral_of_nonneg_ae
      (Eventually.of_forall fun U => (div_pos (bare_pos β U) (partition_pos β)).le)
      ((bare_cont β).div_const _).aestronglyMeasurable, measureReal_def, law, withDensity_apply _ hE]
    rfl
  rw [h3, integral_div, div_mul_cancel₀ _ (partition_pos β).ne']

theorem flat_meas (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (n : Side) : MeasurableSet {U : Config G n | FlatAt π U} := by
  have h := good_meas (G := G) hπ n univ
  have e : Good (G := G) π n univ = {U : Config G n | FlatAt π U} := by ext U; simp [Good]
  rwa [e] at h

/-- Lemma 6: on the finest lattice the component field is flat up to a small probability. -/
theorem finest_bad (hπ : ∀ u, π u ≠ 1 → G.price u = 1) {n : Side} (h4 : 4 ∣ n.val) {β : ℝ} (hβ : 1 ≤ β) :
    (law G n β).real {U : Config G n | FlatAt π U}ᶜ ≤ 6 * (n.val : ℝ)^4 * Real.exp (16 * levy G β - β) := by
  have hsub : {U : Config G n | FlatAt π U}ᶜ ⊆ ⋃ p : Face (Per n), {U | Real.sqrt 2 ≤ G.chord (faceValue U p)} := by
    intro U hU
    have h1 : ¬ ∀ p : Face (Per n), π (faceValue U p) = 1 := hU
    push Not at h1
    obtain ⟨p, hp⟩ := h1
    refine mem_iUnion.2 ⟨p, ?_⟩
    have h2 := G.chord_price (faceValue U p)
    rw [hπ _ hp, mul_one] at h2
    change Real.sqrt 2 ≤ _
    rw [← h2, Real.sqrt_sq (G.chord_nonneg _)]
  have hcard : (Fintype.card (Face (Per n)) : ℝ) = 6 * (n.val : ℝ)^4 := by
    have h1 : Fintype.card (Face (Per n)) = n.val^4 * Fintype.card PlaqAxes := by simp [Face, Four, Per, ZMod.card]
    have h2 : Fintype.card PlaqAxes = 6 := by decide
    rw [h1, h2]; push_cast; ring
  calc (law G n β).real {U : Config G n | FlatAt π U}ᶜ
      ≤ (law G n β).real (⋃ p : Face (Per n), {U | Real.sqrt 2 ≤ G.chord (faceValue U p)}) :=
        measureReal_mono hsub (measure_ne_top _ _)
    _ ≤ ∑ p : Face (Per n), (law G n β).real {U | Real.sqrt 2 ≤ G.chord (faceValue U p)} := measureReal_iUnion_fintype_le _
    _ ≤ ∑ _p : Face (Per n), Real.exp (16 * levy G β - β) := by
        refine Finset.sum_le_sum fun p _ => ?_
        have h1 := bare_tail G p h4 (r := Real.sqrt 2) (Real.sqrt_pos.2 (by norm_num)) hβ
        rw [Real.sq_sqrt (by norm_num), mul_div_assoc, div_self (by norm_num), mul_one] at h1
        exact h1
    _ = _ := by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, hcard]

/-! ### The noise -/

theorem penaltyZ_lower {c f : Side} (S : StepData c f) (hp : S.kernel.penalty = 3) {β : ℝ} (hβ : 1 ≤ β) :
    Real.exp (-(3/2) - Module.finrank ℝ G.Mat * Real.log (4 * Real.sqrt β)) ≤ S.penaltyZ β G := by
  set D := Module.finrank ℝ G.Mat
  have hR : 1 ≤ Real.sqrt β := Real.one_le_sqrt.2 hβ
  have hR0 : 0 < Real.sqrt β := by linarith
  set r : ℝ := (Real.sqrt β)⁻¹ with hr
  have hr0 : 0 < r := inv_pos.2 hR0
  have hr1 : r ≤ 1 := inv_le_one_of_one_le₀ hR
  have h1 := G.shell_ge r hr0 hr1
  have hi : Integrable (S.penaltyWeight (G := G) β) G.probHaar :=
    (S.penaltyWeight_cont β).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have h2 : ∀ v ∈ G.shell r, Real.exp (-(3/2)) ≤ S.penaltyWeight β v := by
    intro v hv
    apply Real.exp_le_exp.2
    have h3 := G.chord_price v
    have h4 : G.chord v ^ 2 ≤ r ^ 2 := pow_le_pow_left₀ (G.chord_nonneg v) hv 2
    have h5 : β * r^2 = 1 := by
      rw [hr, inv_pow, Real.sq_sqrt (by linarith)]; exact mul_inv_cancel₀ (by linarith)
    rw [hp]
    have h6 : β * G.price v ≤ 1/2 := by nlinarith
    linarith
  have h7 : Real.exp (-(3/2)) * G.probHaar.real (G.shell r) ≤ S.penaltyZ β G := by
    have h8 : ∫ _v in G.shell r, Real.exp (-(3/2)) ∂G.probHaar ≤ ∫ v in G.shell r, S.penaltyWeight β v ∂G.probHaar :=
      setIntegral_mono_on (integrableOn_const (measure_ne_top _ _)) hi.integrableOn (G.shell_meas r) h2
    rw [setIntegral_const, smul_eq_mul, mul_comm] at h8
    exact h8.trans (setIntegral_le_integral hi (Eventually.of_forall fun v => (Real.exp_pos _).le))
  refine le_trans (le_of_eq ?_) ((mul_le_mul_of_nonneg_left h1 (Real.exp_pos _).le).trans h7)
  have h9 : r / 4 = Real.exp (-Real.log (4 * Real.sqrt β)) := by
    rw [Real.exp_neg, Real.exp_log (by positivity), hr]; field_simp
  rw [h9, ← Real.exp_nat_mul, ← Real.exp_add]
  congr 1; ring

/-- For large `β` all powers of `β` are absorbed. -/
theorem large_beta (G : Gauge) : ∃ B : ℝ, 2 ≤ B ∧ ∀ β, B ≤ β → 16 * levy G β ≤ β / 2 := by
  set D : ℝ := (Module.finrank ℝ G.Mat : ℝ) with hDd
  have hD : 0 ≤ D := Nat.cast_nonneg _
  have h1 : ∀ᶠ x : ℝ in atTop, ‖Real.log x‖ ≤ (1 / (128 * D + 1)) * ‖x‖ :=
    Real.isLittleO_log_id_atTop.def (by positivity)
  have h2 : ∀ᶠ x : ℝ in atTop, 4 * (768 + 64 * D * Real.log 4) ≤ x := eventually_ge_atTop _
  obtain ⟨B, hB⟩ := eventually_atTop.1 (h1.and (h2.and (eventually_ge_atTop 2)))
  refine ⟨max B 2, le_max_right _ _, fun β hβ => ?_⟩
  obtain ⟨k1, k2, k3⟩ := hB β ((le_max_left _ _).trans hβ)
  have hb0 : 0 < β := by linarith
  have hl0 : 0 ≤ Real.log β := Real.log_nonneg (by linarith)
  rw [Real.norm_of_nonneg hl0, Real.norm_of_nonneg hb0.le] at k1
  have e1 : Real.log (4 * Real.sqrt β) = Real.log 4 + Real.log β / 2 := by
    rw [Real.log_mul (by norm_num) (Real.sqrt_pos.2 hb0).ne', Real.log_sqrt hb0.le]
  have e2 : (Fintype.card PlaqAxes : ℝ) = 6 := by
    have : Fintype.card PlaqAxes = 6 := by decide
    exact_mod_cast this
  have k4 : 32 * D * Real.log β ≤ β / 4 := by
    have h5 : 32 * D * Real.log β ≤ 32 * D * (1 / (128 * D + 1) * β) := mul_le_mul_of_nonneg_left k1 (by positivity)
    have h6 : 32 * D * (1 / (128 * D + 1)) ≤ 1/4 := by
      rw [mul_one_div, div_le_iff₀ (by positivity)]; linarith
    calc _ ≤ 32 * D * (1 / (128 * D + 1) * β) := h5
      _ = (32 * D * (1 / (128 * D + 1))) * β := by ring
      _ ≤ 1/4 * β := mul_le_mul_of_nonneg_right h6 hb0.le
      _ = β/4 := by ring
  unfold levy
  rw [e1, e2]
  change 16 * (8 * 6 + 4 * D * (Real.log 4 + Real.log β / 2)) ≤ β/2
  linarith

theorem leak_le {c f : Side} (S : StepData c f) (hp : S.kernel.penalty = 3) {β : ℝ} (hβ : 2 ≤ β)
    (h : 16 * levy G β ≤ β / 2) : leak S G β ≤ Real.exp (-β) := by
  have h1 := penaltyZ_lower (G := G) S hp (by linarith : (1:ℝ) ≤ β)
  have h2 : (Module.finrank ℝ G.Mat : ℝ) * Real.log (4 * Real.sqrt β) ≤ β/2 - 3/2 + 1 := by
    unfold levy at h
    have h3 : (0:ℝ) ≤ Fintype.card PlaqAxes := Nat.cast_nonneg _
    nlinarith
  unfold leak
  rw [hp]
  calc (S.penaltyZ β G)⁻¹ * Real.exp (-β * 3)
      ≤ (Real.exp (-(3/2) - Module.finrank ℝ G.Mat * Real.log (4 * Real.sqrt β)))⁻¹ * Real.exp (-β * 3) :=
        mul_le_mul_of_nonneg_right (inv_anti₀ (Real.exp_pos _) h1) (Real.exp_pos _).le
    _ = Real.exp (3/2 + Module.finrank ℝ G.Mat * Real.log (4 * Real.sqrt β) - β * 3) := by
        rw [← Real.exp_neg, ← Real.exp_add]; congr 1; ring
    _ ≤ Real.exp (-β) := Real.exp_le_exp.2 (by linarith)

/-! ### All levels of a history -/
variable {A : History G}

theorem rep_integrable (hA : A.Selected) {N p m : ℕ} (hm : m ≤ N) :
    Integrable (A.rep N p m).eval (prior G (A.S.side m p)) :=
  ((A.rep N p m).envelope (hA.represents N p m hm).good).integrable _

theorem rep_nonneg (hA : A.Selected) {N p m : ℕ} (hm : m ≤ N) : ∀ U, 0 ≤ (A.rep N p m).eval U := by
  induction hm using Nat.decreasingInduction with
  | self => intro U; rw [(hA.starts N p).2]; exact (bare_pos _ U).le
  | of_succ k hk ih =>
    intro U
    rw [(hA.steps N p k hk).1]
    exact push_nonneg _ _ ih U

variable (π) (A) in
/-- The probability at level `m` that the component field is flat with holonomies in `H`. -/
def P (N p m : ℕ) (H : Set (Axis → Γ)) : ℝ :=
  (∫ U in Good π (A.S.side m p) H, (A.rep N p m).eval U ∂prior G (A.S.side m p)) /
    partition G (A.S.side N p) (A.β N p N)

theorem P_finest (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (N p : ℕ) (H : Set (Axis → Γ)) :
    P π A N p N H = (law G (A.S.side N p) (A.β N p N)).real (Good π (A.S.side N p) H) := by
  unfold P
  rw [(hA.starts N p).2, law_real _ (good_meas hπ _ H), mul_div_cancel_right₀ _ (partition_pos _).ne']

theorem P_step (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hC : A.levels.clock.kernel.frame_cut ≤ 1/5)
    (hD : A.levels.clock.kernel.predictor_cut ≤ 1) {N p m : ℕ} (hm : m < N) (H : Set (Axis → Γ)) :
    P π A N p (m+1) H - 4 * ((A.S.side m p).val : ℝ)^4 * leak (A.levels.clock.op m p) G (A.β N p (m+1)) ≤
      P π A N p m H := by
  have hZ : 0 < partition G (A.S.side N p) (A.β N p N) := partition_pos _
  have h1 := push_good π (A.levels.clock.op m p) hπ (A.levels.blocks m p).branches hC hD (A.β N p (m+1)) H
    (rep_integrable hA (Nat.succ_le_of_lt hm)) (rep_nonneg hA (Nat.succ_le_of_lt hm))
  rw [History.partition_eq A hA N p (m+1) (Nat.succ_le_of_lt hm), ← (hA.steps N p m hm).1] at h1
  have hcard : (Fintype.card (Edge (Site (A.S.side m p))) : ℝ) = 4 * ((A.S.side m p).val : ℝ)^4 := by
    have h2 : Fintype.card (Edge (Site (A.S.side m p))) = (A.S.side m p).val^4 * 4 := by
      simp [Edge, Site, Four, Per, ZMod.card]
    rw [h2]; push_cast; ring
  rw [hcard] at h1
  unfold P
  rw [div_sub' hZ.ne', div_le_div_iff_of_pos_right hZ]
  linarith

theorem P_sum (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hC : A.levels.clock.kernel.frame_cut ≤ 1/5)
    (hD : A.levels.clock.kernel.predictor_cut ≤ 1) {N p : ℕ} (H : Set (Axis → Γ)) {k : ℕ} (hk : k ≤ N) :
    P π A N p k H - ∑ m ∈ Finset.range k,
      4 * ((A.S.side m p).val : ℝ)^4 * leak (A.levels.clock.op m p) G (A.β N p (m+1)) ≤ P π A N p 0 H := by
  induction k with
  | zero => simp
  | succ k ih =>
    have h1 := ih (by omega)
    have h2 := P_step (π := π) hA hπ hC hD (p := p) (Nat.lt_of_succ_le hk) H
    rw [Finset.sum_range_succ]
    linarith

/-- Two disjoint sets of holonomies have together at most the total probability. -/
theorem P_compl (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1) {N p m : ℕ} (hm : m ≤ N) (H : Set (Axis → Γ)) :
    P π A N p m H + P π A N p m Hᶜ ≤ 1 := by
  have hZ : 0 < partition G (A.S.side N p) (A.β N p N) := partition_pos _
  unfold P
  rw [← add_div, div_le_one hZ, ← History.partition_eq A hA N p m hm]
  have hd : Disjoint (Good (G := G) π (A.S.side m p) H) (Good π (A.S.side m p) Hᶜ) :=
    disjoint_left.2 fun U h1 h2 => h2.2 h1.2
  rw [← setIntegral_union hd (good_meas hπ _ _) (rep_integrable hA hm).integrableOn (rep_integrable hA hm).integrableOn]
  exact setIntegral_le_integral (rep_integrable hA hm) (Eventually.of_forall (rep_nonneg hA hm))

/-- On the finest lattice only the configurations without a flat component field are missing. -/
theorem P_compl_finest (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (N p : ℕ) (H : Set (Axis → Γ)) :
    1 - (law G (A.S.side N p) (A.β N p N)).real {U | FlatAt π U}ᶜ ≤ P π A N p N H + P π A N p N Hᶜ := by
  rw [P_finest hA hπ, P_finest hA hπ]
  have hd : Disjoint (Good (G := G) π (A.S.side N p) H) (Good π (A.S.side N p) Hᶜ) :=
    disjoint_left.2 fun U h1 h2 => h2.2 h1.2
  rw [← measureReal_union hd (good_meas hπ _ _)]
  have e : Good (G := G) π (A.S.side N p) H ∪ Good π (A.S.side N p) Hᶜ = {U | FlatAt π U} := by
    ext U; simp only [Good, mem_union, mem_setOf_eq, mem_compl_iff]; tauto
  rw [e, probReal_compl_eq_one_sub (flat_meas hπ _)]
  linarith

theorem den_ge (S : Schedule) (m : ℕ) : (3:ℝ)^m ≤ ((S.denominator m).val : ℝ) := by
  induction m with
  | zero => simp
  | succ m ih =>
    have h1 : ((S.denominator (m+1)).val : ℝ) = (S.denominator m).val * (S.block m).val := by
      simp [Schedule.denominator]
    have h2 : (3:ℝ) ≤ (S.block m).val := by exact_mod_cast S.block_large m
    rw [h1, pow_succ]
    exact mul_le_mul ih h2 (by norm_num) (Nat.cast_nonneg _)

/-- (S3): the coupling grows at least with the slope `s - 1/16`. -/
theorem coupling_lower (hA : A.Selected) {N p m : ℕ} (hm : m ≤ N) :
    A.levels.clock.bar + (G.slopeConstant - 1/16) * Real.log ((A.S.denominator m).val : ℝ) ≤ A.β N p m := by
  induction m with
  | zero => rw [hA.reaches N p]; simp
  | succ m ih =>
    have h1 := ih (by omega)
    have h2 := (abs_le.1 (History.coupling_step hA (p := p) (Nat.lt_of_succ_le hm))).1
    have h3 : Real.log ((A.S.denominator (m+1)).val : ℝ) =
        Real.log ((A.S.denominator m).val : ℝ) + Real.log ((A.S.block m).val : ℝ) := by
      rw [← Real.log_mul (by exact_mod_cast (A.S.denominator m).pos.ne') (by exact_mod_cast (A.S.block m).pos.ne')]
      congr 1; simp [Schedule.denominator]
    rw [h3]; linarith

/-- **Proposition 8.** -/
theorem sectors_keep (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hs : 9 ≤ G.slopeConstant - 1/16) :
    ∃ B : ℝ, ∀ A : History G, A.Selected → A.levels.clock.kernel.penalty = 3 →
      A.levels.clock.kernel.frame_cut ≤ 1/5 → A.levels.clock.kernel.predictor_cut ≤ 1 → B ≤ A.levels.clock.bar →
      ∀ (N p : ℕ) (H : Set (Axis → Γ)),
        |P π A N p 0 H - P π A N p N H| ≤
          14 * ((A.S.period p).val : ℝ)^4 * Real.exp (-(A.levels.clock.bar / 2)) := by
  obtain ⟨B, hB2, hB⟩ := large_beta G
  refine ⟨B, fun A hA hp hC hD hb N p H => ?_⟩
  set b := A.levels.clock.bar with hbd
  set V : ℝ := ((A.S.period p).val : ℝ)^4 with hV
  have hV0 : 0 ≤ V := by positivity
  let d (m : ℕ) : ℝ := ((A.S.denominator m).val : ℝ)
  have d1 : ∀ m, 1 ≤ d m := fun m => by
    change (1:ℝ) ≤ ((A.S.denominator m).val : ℝ)
    exact Nat.one_le_cast.2 (A.S.denominator m).pos
  have dpos : ∀ m, 0 < d m := fun m => by linarith [d1 m]
  have hside : ∀ m, ((A.S.side m p).val : ℝ)^4 = V * d m^4 := by
    intro m
    have : ((A.S.side m p).val : ℝ) = (A.S.period p).val * (A.S.denominator m).val := by simp [Schedule.side]
    rw [this, mul_pow]
  -- the couplings
  have hβ : ∀ m, m ≤ N → b + 9 * Real.log (d m) ≤ A.β N p m := by
    intro m hm
    have h1 := coupling_lower hA (p := p) hm
    have h2 := mul_le_mul_of_nonneg_right hs (Real.log_nonneg (d1 m))
    linarith
  have hexp : ∀ (m : ℕ) (k : ℕ), Real.exp (-(k * Real.log (d m))) = (d m ^ k)⁻¹ := by
    intro m k
    rw [Real.exp_neg, Real.exp_nat_mul, Real.exp_log (dpos m)]
  have hβB : ∀ m, m ≤ N → B ≤ A.β N p m := fun m hm => by
    have := hβ m hm; have := Real.log_nonneg (d1 m); linarith
  -- the noise of all levels
  have hnoise : ∑ m ∈ Finset.range N, 4 * ((A.S.side m p).val : ℝ)^4 *
      leak (A.levels.clock.op m p) G (A.β N p (m+1)) ≤ 8 * V * Real.exp (-(b/2)) := by
    have h1 : ∀ m ∈ Finset.range N, 4 * ((A.S.side m p).val : ℝ)^4 * leak (A.levels.clock.op m p) G (A.β N p (m+1)) ≤
        4 * V * Real.exp (-(b/2)) * (1/2)^m := by
      intro m hm
      have hm' : m + 1 ≤ N := Finset.mem_range.1 hm
      have h2 := leak_le (G := G) (A.levels.clock.op m p) hp (hB2.trans (hβB _ hm')) (hB _ (hβB _ hm'))
      have h3 : Real.log (d m) ≤ Real.log (d (m+1)) := by
        apply Real.log_le_log (dpos m)
        have : d (m+1) = d m * ((A.S.block m).val : ℝ) := by simp [d, Schedule.denominator]
        have h4 : (1:ℝ) ≤ (A.S.block m).val := by exact_mod_cast (A.S.block m).pos
        rw [this]; exact le_mul_of_one_le_right (dpos m).le h4
      have hb0 : 0 ≤ b := by linarith
      have h5 : Real.exp (-(A.β N p (m+1))) ≤ Real.exp (-(b/2)) * (d m ^ 9)⁻¹ := by
        rw [← hexp m 9, ← Real.exp_add]
        apply Real.exp_le_exp.2
        have := hβ _ hm'
        push_cast
        linarith
      have h6 : d m^4 * (d m ^ 9)⁻¹ ≤ (1/2)^m := by
        have h7 : (2:ℝ)^m ≤ d m := (pow_le_pow_left₀ (by norm_num) (by norm_num) m).trans (den_ge A.S m)
        have h8 : d m^4 * (d m ^ 9)⁻¹ = (d m ^ 5)⁻¹ := by
          have := (dpos m).ne'; field_simp
        rw [h8, one_div, inv_pow]
        apply inv_anti₀ (by positivity)
        exact h7.trans (le_self_pow₀ (d1 m) (by norm_num))
      calc 4 * ((A.S.side m p).val : ℝ)^4 * leak (A.levels.clock.op m p) G (A.β N p (m+1))
          ≤ 4 * (V * d m^4) * (Real.exp (-(b/2)) * (d m ^ 9)⁻¹) := by
            rw [hside m]
            exact mul_le_mul_of_nonneg_left (h2.trans h5) (by have := dpos m; positivity)
        _ = 4 * V * Real.exp (-(b/2)) * (d m^4 * (d m ^ 9)⁻¹) := by ring
        _ ≤ 4 * V * Real.exp (-(b/2)) * (1/2)^m := mul_le_mul_of_nonneg_left h6 (by positivity)
    refine (Finset.sum_le_sum h1).trans ?_
    rw [← Finset.mul_sum]
    have h2 : ∑ m ∈ Finset.range N, (1/2:ℝ)^m ≤ 2 := by
      have := summable_geometric_two.sum_le_tsum (Finset.range N) fun m _ => by positivity
      rwa [tsum_geometric_two] at this
    calc 4 * V * Real.exp (-(b/2)) * ∑ m ∈ Finset.range N, (1/2:ℝ)^m
        ≤ 4 * V * Real.exp (-(b/2)) * 2 := mul_le_mul_of_nonneg_left h2 (by positivity)
      _ = _ := by ring
  -- the finest lattice
  have hfine : (law G (A.S.side N p) (A.β N p N)).real {U | FlatAt π U}ᶜ ≤ 6 * V * Real.exp (-(b/2)) := by
    have h4 : 4 ∣ (A.S.side N p).val := by
      have : (A.S.side N p).val = (A.S.period p).val * (A.S.denominator N).val := by simp [Schedule.side]
      rw [this]; exact Dvd.dvd.mul_right (A.S.period_four p) _
    have hN := hβB N le_rfl
    have h1 := finest_bad (G := G) hπ h4 (by linarith : (1:ℝ) ≤ A.β N p N)
    refine h1.trans ?_
    have h2 := hB _ hN
    have h3 : Real.exp (16 * levy G (A.β N p N) - A.β N p N) ≤ Real.exp (-(b/2)) * (d N ^ 4)⁻¹ := by
      rw [← hexp N 4, ← Real.exp_add]
      apply Real.exp_le_exp.2
      have h5 := hβ N le_rfl
      have h6 := Real.log_nonneg (d1 N)
      push_cast
      linarith
    calc 6 * ((A.S.side N p).val : ℝ)^4 * Real.exp (16 * levy G (A.β N p N) - A.β N p N)
        ≤ 6 * (V * d N^4) * (Real.exp (-(b/2)) * (d N ^ 4)⁻¹) := by
          rw [hside N]
          exact mul_le_mul_of_nonneg_left h3 (by have := dpos N; positivity)
      _ = 6 * V * Real.exp (-(b/2)) := by have := (dpos N).ne'; field_simp
  have k1 := P_sum (π := π) hA hπ hC hD (p := p) H (le_refl N)
  have k2 := P_sum (π := π) hA hπ hC hD (p := p) Hᶜ (le_refl N)
  have k3 := P_compl (π := π) hA hπ (p := p) (Nat.zero_le N) H
  have k4 := P_compl_finest (π := π) hA hπ N p H
  have k5 : 0 ≤ V * Real.exp (-(b/2)) := by positivity
  rw [abs_le]
  constructor <;> linarith
end YM.Sectors
#print axioms YM.Sectors.sectors_keep
