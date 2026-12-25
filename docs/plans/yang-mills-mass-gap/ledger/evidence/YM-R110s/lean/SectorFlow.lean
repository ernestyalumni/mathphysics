import SectorWeightsSharp
/-!
# YM-R110s, equation (1) of YM-R110xv: Proposition 8 for functions of the field of level `m`

`Flow π A N p H F`: the density of the finest level is restricted to the sector `H` and pushed down, `F j` is the result at
level `j`.  So `(1/Z) ∫ φ F_m` is the expectation of `φ(U_m)` on the event that the **finest** field lies in the sector `H`.
`flow_sector`: in `L¹` this density differs from the density of level `m` restricted to the sector `H` of the field of
level `m` by at most `14 P^4 exp (-(1-η) bar)` times the partition function, for every depth `N`, level `m` and set `H`.
`flow_test`: hence for every bounded function `φ` the two expectations agree up to this number times the bound of `φ`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Sectors
open Lattice Wilson RG MeasureTheory Set Filter
open scoped BigOperators Topology Matrix.Norms.Frobenius

variable {G : Gauge} {Γ : Type*} [Group Γ] {π : G.El →* Γ} {A : History G}

variable (π) (A) in
/-- `F j` is the density of level `j` that comes from the finest density restricted to the sector `H`. -/
structure Flow (N p : ℕ) (H : Set (Axis → Γ)) (F : ∀ j, Config G (A.S.side j p) → ℝ) : Prop where
  top : F N = (Good π (A.S.side N p) H).indicator (A.rep N p N).eval
  step : ∀ j, j < N → F j = (A.levels.clock.op j p).push (A.β N p (j+1)) (F (j+1))

theorem exists_flow (N p : ℕ) (H : Set (Axis → Γ)) : ∃ F, Flow π A N p H F := by
  classical
  have h : ∀ k, k ≤ N → ∃ F : ∀ j, Config G (A.S.side j p) → ℝ,
      F N = (Good π (A.S.side N p) H).indicator (A.rep N p N).eval ∧
      ∀ j, N - k ≤ j → j < N → F j = (A.levels.clock.op j p).push (A.β N p (j+1)) (F (j+1)) := by
    intro k
    induction k with
    | zero =>
      intro _
      refine ⟨Function.update (fun _ _ => 0) N ((Good π (A.S.side N p) H).indicator (A.rep N p N).eval),
        Function.update_self _ _ _, fun j h1 h2 => ?_⟩
      omega
    | succ k ih =>
      intro hk
      obtain ⟨F, h1, h2⟩ := ih (by omega)
      obtain ⟨i, hi⟩ : ∃ i, i = N - (k+1) := ⟨_, rfl⟩
      refine ⟨Function.update F i ((A.levels.clock.op i p).push (A.β N p (i+1)) (F (i+1))), ?_, fun j h3 h4 => ?_⟩
      · rw [Function.update_of_ne (by omega)]; exact h1
      · rw [Function.update_of_ne (show j+1 ≠ i by omega)]
        by_cases h5 : j = i
        · subst h5; rw [Function.update_self]
        · rw [Function.update_of_ne h5]; exact h2 j (by omega) h4
  obtain ⟨F, h1, h2⟩ := h N le_rfl
  exact ⟨F, h1, fun j hj => h2 j (by omega) hj⟩

namespace Flow
variable {N p : ℕ} {H : Set (Axis → Γ)} {F F' : ∀ j, Config G (A.S.side j p) → ℝ}

theorem nonneg (h : Flow π A N p H F) (hA : A.Selected) {m : ℕ} (hm : m ≤ N) : ∀ U, 0 ≤ F m U := by
  induction hm using Nat.decreasingInduction with
  | self => intro U; rw [h.top]; exact indicator_nonneg (fun U _ => rep_nonneg hA le_rfl U) U
  | of_succ k hk ih => intro U; rw [h.step k hk]; exact push_nonneg _ _ ih U

theorem integrable (h : Flow π A N p H F) (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1) {m : ℕ} (hm : m ≤ N) :
    Integrable (F m) (prior G (A.S.side m p)) := by
  induction hm using Nat.decreasingInduction with
  | self => rw [h.top]; exact (rep_integrable hA le_rfl).indicator (good_meas hπ _ _)
  | of_succ k hk ih =>
    rw [h.step k hk]
    exact StepData.push_integrable ((A.levels.clock.op k p).isKernel (A.levels.blocks k p).branches _) _ ih

theorem mass (h : Flow π A N p H F) (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1) {m : ℕ} (hm : m ≤ N) :
    (∫ U, F m U ∂prior G (A.S.side m p)) = ∫ U, F N U ∂prior G (A.S.side N p) := by
  induction hm using Nat.decreasingInduction with
  | self => rfl
  | of_succ k hk ih =>
    rw [h.step k hk, StepData.push_integral ((A.levels.clock.op k p).isKernel (A.levels.blocks k p).branches _) _
      (h.integrable hA hπ hk)]
    exact ih

/-- The flows of a set of holonomies and of its complement are together at most the full density. -/
theorem add_le (h : Flow π A N p H F) (h' : Flow π A N p Hᶜ F') (hA : A.Selected)
    (hπ : ∀ u, π u ≠ 1 → G.price u = 1) {m : ℕ} (hm : m ≤ N) : ∀ U, F m U + F' m U ≤ (A.rep N p m).eval U := by
  induction hm using Nat.decreasingInduction with
  | self =>
    intro U
    rw [h.top, h'.top]
    have h0 := rep_nonneg hA (p := p) (le_refl N) U
    by_cases h1 : U ∈ Good π (A.S.side N p) H
    · have h2 : U ∉ Good π (A.S.side N p) Hᶜ := fun h3 => h3.2 h1.2
      rw [indicator_of_mem h1, indicator_of_notMem h2, add_zero]
    · rw [indicator_of_notMem h1, zero_add]
      by_cases h2 : U ∈ Good π (A.S.side N p) Hᶜ
      · exact (indicator_of_mem h2 _).le
      · rw [indicator_of_notMem h2]; exact h0
  | of_succ k hk ih =>
    intro V
    have hK := (A.levels.clock.op k p).isKernel (A.levels.blocks k p).branches (A.β N p (k+1))
    have i1 := h.integrable hA hπ hk
    have i2 := h'.integrable hA hπ hk
    have e := congrFun (StepData.push_add hK (F (k+1)) (F' (k+1)) i1 i2) V
    rw [h.step k hk, h'.step k hk, (hA.steps N p k hk).1]
    refine (le_of_eq e.symm).trans ?_
    exact integral_mono (StepData.push_slice hK V _ (i1.add i2)) (StepData.push_slice hK V _ (rep_integrable hA hk))
      fun U => mul_le_mul_of_nonneg_left (ih U) (hK.positive U V)

/-- The mass that leaves the sector on the way from the finest level down to level `m`. -/
theorem escape (h : Flow π A N p H F) (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1)
    (hC : A.levels.clock.kernel.frame_cut ≤ 1/5) (hD : A.levels.clock.kernel.predictor_cut ≤ 1) {m : ℕ} (hm : m ≤ N) :
    (∫ U in (Good π (A.S.side m p) H)ᶜ, F m U ∂prior G (A.S.side m p)) ≤
      (∑ j ∈ Finset.Ico m N, 4 * ((A.S.side j p).val : ℝ)^4 * leak (A.levels.clock.op j p) G (A.β N p (j+1))) *
        ∫ U, F N U ∂prior G (A.S.side N p) := by
  induction hm using Nat.decreasingInduction with
  | self =>
    rw [Finset.Ico_self, Finset.sum_empty, zero_mul, h.top, setIntegral_indicator (good_meas hπ _ _), compl_inter_self]
    simp
  | of_succ k hk ih =>
    have h1 := push_good π (A.levels.clock.op k p) hπ (A.levels.blocks k p).branches hC hD (A.β N p (k+1)) H
      (h.integrable hA hπ hk) (h.nonneg hA hk)
    have hcard : (Fintype.card (Edge (Site (A.S.side k p))) : ℝ) = 4 * ((A.S.side k p).val : ℝ)^4 := by
      have h2 : Fintype.card (Edge (Site (A.S.side k p))) = (A.S.side k p).val^4 * 4 := by
        simp [Edge, Site, Four, Per, ZMod.card]
      rw [h2]; push_cast; ring
    rw [← h.step k hk, hcard, h.mass hA hπ hk] at h1
    have e1 := integral_add_compl (good_meas (G := G) hπ (A.S.side k p) H) (h.integrable hA hπ hk.le)
    have e2 := integral_add_compl (good_meas (G := G) hπ (A.S.side (k+1) p) H) (h.integrable hA hπ hk)
    rw [h.mass hA hπ hk.le] at e1
    rw [h.mass hA hπ hk] at e2
    rw [Finset.sum_eq_sum_Ico_succ_bot hk, add_mul]
    linarith

/-- The distance in `L¹` in terms of the two errors. -/
theorem dist_le (h : Flow π A N p H F) (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1)
    (hC : A.levels.clock.kernel.frame_cut ≤ 1/5) (hD : A.levels.clock.kernel.predictor_cut ≤ 1) {m : ℕ} (hm : m ≤ N) :
    (∫ U, |F m U - (Good π (A.S.side m p) H).indicator (A.rep N p m).eval U| ∂prior G (A.S.side m p)) ≤
      (∑ j ∈ Finset.Ico m N, 4 * ((A.S.side j p).val : ℝ)^4 * leak (A.levels.clock.op j p) G (A.β N p (j+1)) +
        (law G (A.S.side N p) (A.β N p N)).real {U | FlatAt π U}ᶜ) * partition G (A.S.side N p) (A.β N p N) := by
  obtain ⟨F', h'⟩ := exists_flow (π := π) (A := A) N p Hᶜ
  have hZ : 0 < partition G (A.S.side N p) (A.β N p N) := partition_pos _
  have mG := good_meas (G := G) hπ (A.S.side m p) H
  have mG' := good_meas (G := G) hπ (A.S.side m p) Hᶜ
  have i1 := h.integrable hA hπ hm
  have i2 := h'.integrable hA hπ hm
  have i3 := rep_integrable hA (p := p) hm
  -- pointwise
  have hpt : ∀ U, |F m U - (Good π (A.S.side m p) H).indicator (A.rep N p m).eval U| ≤
      (Good π (A.S.side m p) H)ᶜ.indicator (F m) U + (Good π (A.S.side m p) Hᶜ)ᶜ.indicator (F' m) U +
        ((A.rep N p m).eval U - F m U - F' m U) := by
    intro U
    have a1 := h.nonneg hA hm U
    have a2 := h'.nonneg hA hm U
    have a3 := h.add_le h' hA hπ hm U
    have a4 : 0 ≤ (Good π (A.S.side m p) Hᶜ)ᶜ.indicator (F' m) U := indicator_nonneg (fun U _ => h'.nonneg hA hm U) U
    by_cases h1 : U ∈ Good π (A.S.side m p) H
    · have h2 : U ∈ (Good π (A.S.side m p) Hᶜ)ᶜ := fun h3 => h3.2 h1.2
      have h3 : U ∉ (Good π (A.S.side m p) H)ᶜ := fun h4 => h4 h1
      rw [indicator_of_mem h1, indicator_of_mem h2, indicator_of_notMem h3, abs_of_nonpos (by linarith)]
      linarith
    · rw [indicator_of_notMem h1, indicator_of_mem (show U ∈ (Good π (A.S.side m p) H)ᶜ from h1), sub_zero, abs_of_nonneg a1]
      linarith
  -- the masses
  have m1 : (∫ U, F N U ∂prior G (A.S.side N p)) = P π A N p N H * partition G (A.S.side N p) (A.β N p N) := by
    rw [h.top, integral_indicator (good_meas hπ _ _)]; unfold P; rw [div_mul_cancel₀ _ hZ.ne']
  have m2 : (∫ U, F' N U ∂prior G (A.S.side N p)) = P π A N p N Hᶜ * partition G (A.S.side N p) (A.β N p N) := by
    rw [h'.top, integral_indicator (good_meas hπ _ _)]; unfold P; rw [div_mul_cancel₀ _ hZ.ne']
  have m3 := History.partition_eq A hA N p m hm
  have c1 := P_compl (π := π) hA hπ (p := p) (le_refl N) H
  have c2 := P_compl_finest (π := π) hA hπ N p H
  have e1 := h.escape hA hπ hC hD hm
  have e2 := h'.escape hA hπ hC hD hm
  have i4 : Integrable (fun U => (A.rep N p m).eval U - F m U - F' m U) (prior G (A.S.side m p)) := (i3.sub i1).sub i2
  have i5 := i1.indicator mG.compl
  have i6 := i2.indicator mG'.compl
  have i7 : Integrable (fun U => |F m U - (Good π (A.S.side m p) H).indicator (A.rep N p m).eval U|)
      (prior G (A.S.side m p)) := (i1.sub (i3.indicator mG)).abs
  have k1 := integral_mono i7 ((i5.add i6).add i4) hpt
  have k2 : (∫ U, ((Good π (A.S.side m p) H)ᶜ.indicator (F m) U + (Good π (A.S.side m p) Hᶜ)ᶜ.indicator (F' m) U +
        ((A.rep N p m).eval U - F m U - F' m U)) ∂prior G (A.S.side m p)) =
      (∫ U in (Good π (A.S.side m p) H)ᶜ, F m U ∂prior G (A.S.side m p)) +
      (∫ U in (Good π (A.S.side m p) Hᶜ)ᶜ, F' m U ∂prior G (A.S.side m p)) +
      ((∫ U, (A.rep N p m).eval U ∂prior G (A.S.side m p)) - (∫ U, F m U ∂prior G (A.S.side m p)) -
        ∫ U, F' m U ∂prior G (A.S.side m p)) := by
    have l1 : (∫ U, ((Good π (A.S.side m p) H)ᶜ.indicator (F m) U + (Good π (A.S.side m p) Hᶜ)ᶜ.indicator (F' m) U +
        ((A.rep N p m).eval U - F m U - F' m U)) ∂prior G (A.S.side m p)) =
        (∫ U, ((Good π (A.S.side m p) H)ᶜ.indicator (F m) U + (Good π (A.S.side m p) Hᶜ)ᶜ.indicator (F' m) U)
          ∂prior G (A.S.side m p)) + ∫ U, ((A.rep N p m).eval U - F m U - F' m U) ∂prior G (A.S.side m p) :=
      integral_add (i5.add i6) i4
    have l2 : (∫ U, ((Good π (A.S.side m p) H)ᶜ.indicator (F m) U + (Good π (A.S.side m p) Hᶜ)ᶜ.indicator (F' m) U)
          ∂prior G (A.S.side m p)) = (∫ U, (Good π (A.S.side m p) H)ᶜ.indicator (F m) U ∂prior G (A.S.side m p)) +
          ∫ U, (Good π (A.S.side m p) Hᶜ)ᶜ.indicator (F' m) U ∂prior G (A.S.side m p) := integral_add i5 i6
    have l3 : (∫ U, ((A.rep N p m).eval U - F m U - F' m U) ∂prior G (A.S.side m p)) =
        (∫ U, ((A.rep N p m).eval U - F m U) ∂prior G (A.S.side m p)) - ∫ U, F' m U ∂prior G (A.S.side m p) :=
      integral_sub (i3.sub i1) i2
    have l4 : (∫ U, ((A.rep N p m).eval U - F m U) ∂prior G (A.S.side m p)) =
        (∫ U, (A.rep N p m).eval U ∂prior G (A.S.side m p)) - ∫ U, F m U ∂prior G (A.S.side m p) := integral_sub i3 i1
    rw [l1, l2, l3, l4, integral_indicator mG.compl, integral_indicator mG'.compl]
  rw [h.mass hA hπ hm, h'.mass hA hπ hm] at k2
  obtain ⟨s, hs⟩ : ∃ s, s = ∑ j ∈ Finset.Ico m N, 4 * ((A.S.side j p).val : ℝ)^4 *
      leak (A.levels.clock.op j p) G (A.β N p (j+1)) := ⟨_, rfl⟩
  obtain ⟨Z, hZe⟩ : ∃ Z, Z = partition G (A.S.side N p) (A.β N p N) := ⟨_, rfl⟩
  obtain ⟨t, ht⟩ : ∃ t, t = (law G (A.S.side N p) (A.β N p N)).real {U | FlatAt π U}ᶜ := ⟨_, rfl⟩
  have hs0 : 0 ≤ s := by
    rw [hs]; exact Finset.sum_nonneg fun j _ => mul_nonneg (by positivity) (leak_nonneg _ _)
  rw [m1] at e1 k2
  rw [m2] at e2 k2
  rw [m3] at k2
  rw [← hs, ← hZe] at e1 e2 ⊢
  rw [← hZe] at k2 hZ
  rw [← ht] at c2 ⊢
  obtain ⟨x, hx⟩ : ∃ x, x = P π A N p N H := ⟨_, rfl⟩
  obtain ⟨y, hy⟩ : ∃ y, y = P π A N p N Hᶜ := ⟨_, rfl⟩
  rw [← hx] at c1 c2 e1 k2
  rw [← hy] at c1 c2 e2 k2
  refine (k1.trans (le_of_eq k2)).trans ?_
  have q1 : s * (x * Z) + s * (y * Z) ≤ s * Z := by
    have : s * ((x + y) * Z) ≤ s * (1 * Z) := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right c1 hZ.le) hs0
    linarith
  have q2 : Z - x * Z - y * Z ≤ t * Z := by
    have : (1 - t) * Z ≤ (x + y) * Z := mul_le_mul_of_nonneg_right c2 hZ.le
    linarith
  linarith
end Flow

/-- **Proposition 8 in `L¹`.** -/
theorem flow_sector (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hs : 9 ≤ G.slopeConstant - 1/16)
    {η : ℝ} (hη : 0 < η) (hη' : η ≤ 1/2) :
    ∃ B : ℝ, ∀ A : History G, A.Selected → A.levels.clock.kernel.penalty = 3 →
      A.levels.clock.kernel.frame_cut ≤ 1/5 → A.levels.clock.kernel.predictor_cut ≤ 1 → B ≤ A.levels.clock.bar →
      ∀ (N p m : ℕ) (H : Set (Axis → Γ)) (F : ∀ j, Config G (A.S.side j p) → ℝ), m ≤ N → Flow π A N p H F →
        (∫ U, |F m U - (Good π (A.S.side m p) H).indicator (A.rep N p m).eval U| ∂prior G (A.S.side m p)) ≤
          14 * ((A.S.period p).val : ℝ)^4 * Real.exp (-((1 - η) * A.levels.clock.bar)) *
            partition G (A.S.side N p) (A.β N p N) := by
  obtain ⟨B, hB⟩ := level_bounds (π := π) hπ hs hη hη'
  refine ⟨B, fun A hA hp hC hD hb N p m H F hm hF => ?_⟩
  obtain ⟨h1, h2⟩ := hB A hA hp hb N p
  have h3 := (part_le (G := G) A (N := N) (p := p) (m := m)).trans h1
  refine (hF.dist_le hA hπ hC hD hm).trans (mul_le_mul_of_nonneg_right ?_ (partition_pos _).le)
  linarith

/-- **Equation (1) of YM-R110xv.**  For a bounded function `φ` of the field of level `m`: the expectation of `φ` on the
event that the finest field is in the sector `H`, and on the event that the field of level `m` is in the sector `H`. -/
theorem flow_test (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hs : 9 ≤ G.slopeConstant - 1/16)
    {η : ℝ} (hη : 0 < η) (hη' : η ≤ 1/2) :
    ∃ B : ℝ, ∀ A : History G, A.Selected → A.levels.clock.kernel.penalty = 3 →
      A.levels.clock.kernel.frame_cut ≤ 1/5 → A.levels.clock.kernel.predictor_cut ≤ 1 → B ≤ A.levels.clock.bar →
      ∀ (N p m : ℕ) (H : Set (Axis → Γ)) (F : ∀ j, Config G (A.S.side j p) → ℝ), m ≤ N → Flow π A N p H F →
      ∀ (φ : Config G (A.S.side m p) → ℝ) (M : ℝ), Measurable φ → (∀ U, |φ U| ≤ M) →
        |(∫ U, φ U * F m U ∂prior G (A.S.side m p)) / partition G (A.S.side N p) (A.β N p N) -
          (∫ U in Good π (A.S.side m p) H, φ U * (A.rep N p m).eval U ∂prior G (A.S.side m p)) /
            partition G (A.S.side N p) (A.β N p N)| ≤
          14 * ((A.S.period p).val : ℝ)^4 * Real.exp (-((1 - η) * A.levels.clock.bar)) * M := by
  obtain ⟨B, hB⟩ := flow_sector (π := π) hπ hs hη hη'
  refine ⟨B, fun A hA hp hC hD hb N p m H F hm hF φ M hφ hM => ?_⟩
  have h1 := hB A hA hp hC hD hb N p m H F hm hF
  have hZ : 0 < partition G (A.S.side N p) (A.β N p N) := partition_pos _
  have mG := good_meas (G := G) hπ (A.S.side m p) H
  have i1 := hF.integrable hA hπ hm
  have i3 := (rep_integrable hA (p := p) hm).indicator mG
  have hM' : ∀ U, ‖φ U‖ ≤ M := fun U => by rw [Real.norm_eq_abs]; exact hM U
  have j1 : Integrable (fun U => φ U * F m U) (prior G (A.S.side m p)) :=
    i1.bdd_mul hφ.aestronglyMeasurable (Eventually.of_forall hM')
  have j3 : Integrable (fun U => φ U * (Good π (A.S.side m p) H).indicator (A.rep N p m).eval U) (prior G (A.S.side m p)) :=
    i3.bdd_mul hφ.aestronglyMeasurable (Eventually.of_forall hM')
  have e1 : (∫ U in Good π (A.S.side m p) H, φ U * (A.rep N p m).eval U ∂prior G (A.S.side m p)) =
      ∫ U, φ U * (Good π (A.S.side m p) H).indicator (A.rep N p m).eval U ∂prior G (A.S.side m p) := by
    rw [← integral_indicator mG]
    refine integral_congr_ae (Eventually.of_forall fun U => ?_)
    by_cases h : U ∈ Good π (A.S.side m p) H
    · simp only [indicator_of_mem h]
    · simp only [indicator_of_notMem h, mul_zero]
  have hM0 : 0 ≤ M := (abs_nonneg _).trans (hM 1)
  rw [e1, ← sub_div, abs_div, abs_of_pos hZ, div_le_iff₀ hZ, ← integral_sub j1 j3]
  calc |∫ U, (φ U * F m U - φ U * (Good π (A.S.side m p) H).indicator (A.rep N p m).eval U) ∂prior G (A.S.side m p)|
      ≤ ∫ U, |φ U * F m U - φ U * (Good π (A.S.side m p) H).indicator (A.rep N p m).eval U| ∂prior G (A.S.side m p) :=
        abs_integral_le_integral_abs
    _ ≤ ∫ U, M * |F m U - (Good π (A.S.side m p) H).indicator (A.rep N p m).eval U| ∂prior G (A.S.side m p) := by
        refine integral_mono (j1.sub j3).abs ((i1.sub i3).abs.const_mul M) fun U => ?_
        change |φ U * F m U - φ U * _| ≤ M * |F m U - _|
        rw [← mul_sub, abs_mul]
        exact mul_le_mul_of_nonneg_right (hM U) (abs_nonneg _)
    _ = M * ∫ U, |F m U - (Good π (A.S.side m p) H).indicator (A.rep N p m).eval U| ∂prior G (A.S.side m p) :=
        integral_const_mul _ _
    _ ≤ M * (14 * ((A.S.period p).val : ℝ)^4 * Real.exp (-((1 - η) * A.levels.clock.bar)) *
          partition G (A.S.side N p) (A.β N p N)) := mul_le_mul_of_nonneg_left h1 hM0
    _ = _ := by ring
end YM.Sectors
#print axioms YM.Sectors.flow_sector
#print axioms YM.Sectors.flow_test
