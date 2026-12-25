import SectorWeights
/-!
# YM-R110x, Proposition 8 at every level and with an exponent as close to 1 as wanted

`SectorWeights.sectors_keep` compares the finest level with level 0 and has the error `14 P^4 exp (-bar/2)`.
Here the level is any `m ≤ N`, and the error is `14 P^4 exp (-(1-η) bar)` for any `0 < η ≤ 1/2`.
The note YM-R110xq needs an exponent above `.6917` at a level `m > 0`; YM-R110xv needs the same with `K` copies.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Sectors
open Lattice Wilson RG MeasureTheory Set Filter
open scoped BigOperators Topology Matrix.Norms.Frobenius
open Trace2.BareEstimate (levy)

variable {G : Gauge} {Γ : Type*} [Group Γ] {π : G.El →* Γ}

/-- For large `β` all powers of `β` are absorbed by `exp (η β)`. -/
theorem large_beta_eta (G : Gauge) {η : ℝ} (hη : 0 < η) :
    ∃ B : ℝ, 2 ≤ B ∧ ∀ β, B ≤ β → 16 * levy G β ≤ η * β := by
  set D : ℝ := (Module.finrank ℝ G.Mat : ℝ) with hDd
  have hD : 0 ≤ D := Nat.cast_nonneg _
  have h1 : ∀ᶠ x : ℝ in atTop, ‖Real.log x‖ ≤ (η / (64 * D + 1)) * ‖x‖ :=
    Real.isLittleO_log_id_atTop.def (by positivity)
  have h2 : ∀ᶠ x : ℝ in atTop, 2 * (768 + 64 * D * Real.log 4) / η ≤ x := eventually_ge_atTop _
  obtain ⟨B, hB⟩ := eventually_atTop.1 (h1.and (h2.and (eventually_ge_atTop 2)))
  refine ⟨max B 2, le_max_right _ _, fun β hβ => ?_⟩
  obtain ⟨k1, k2, k3⟩ := hB β ((le_max_left _ _).trans hβ)
  have hb0 : 0 < β := by linarith
  have hl0 : 0 ≤ Real.log β := Real.log_nonneg (by linarith)
  rw [Real.norm_of_nonneg hl0, Real.norm_of_nonneg hb0.le] at k1
  rw [div_le_iff₀ hη] at k2
  have e1 : Real.log (4 * Real.sqrt β) = Real.log 4 + Real.log β / 2 := by
    rw [Real.log_mul (by norm_num) (Real.sqrt_pos.2 hb0).ne', Real.log_sqrt hb0.le]
  have e2 : (Fintype.card PlaqAxes : ℝ) = 6 := by
    have : Fintype.card PlaqAxes = 6 := by decide
    exact_mod_cast this
  have k4 : 32 * D * Real.log β ≤ η * β / 2 := by
    have h5 : 32 * D * Real.log β ≤ 32 * D * (η / (64 * D + 1) * β) := mul_le_mul_of_nonneg_left k1 (by positivity)
    have h6 : 32 * D * (η / (64 * D + 1)) ≤ η / 2 := by
      rw [← mul_div_assoc, div_le_iff₀ (by positivity)]
      nlinarith
    calc _ ≤ 32 * D * (η / (64 * D + 1) * β) := h5
      _ = (32 * D * (η / (64 * D + 1))) * β := by ring
      _ ≤ η / 2 * β := mul_le_mul_of_nonneg_right h6 hb0.le
      _ = η * β / 2 := by ring
  unfold levy
  rw [e1, e2]
  change 16 * (8 * 6 + 4 * D * (Real.log 4 + Real.log β / 2)) ≤ η * β
  linarith

/-- The two error terms of Proposition 8: the noise of all steps together, and the finest lattice. -/
theorem level_bounds (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hs : 9 ≤ G.slopeConstant - 1/16)
    {η : ℝ} (hη : 0 < η) (hη' : η ≤ 1/2) :
    ∃ B : ℝ, ∀ A : History G, A.Selected → A.levels.clock.kernel.penalty = 3 → B ≤ A.levels.clock.bar → ∀ N p : ℕ,
      (∑ m ∈ Finset.range N, 4 * ((A.S.side m p).val : ℝ)^4 * leak (A.levels.clock.op m p) G (A.β N p (m+1)) ≤
        8 * ((A.S.period p).val : ℝ)^4 * Real.exp (-((1 - η) * A.levels.clock.bar))) ∧
      (law G (A.S.side N p) (A.β N p N)).real {U | FlatAt π U}ᶜ ≤
        6 * ((A.S.period p).val : ℝ)^4 * Real.exp (-((1 - η) * A.levels.clock.bar)) := by
  obtain ⟨B, hB2, hB⟩ := large_beta_eta G hη
  refine ⟨B, fun A hA hp hb N p => ?_⟩
  set b := A.levels.clock.bar with hbd
  set V : ℝ := ((A.S.period p).val : ℝ)^4 with hV
  have hV0 : 0 ≤ V := by positivity
  have hb0 : 0 ≤ b := by linarith
  let d (m : ℕ) : ℝ := ((A.S.denominator m).val : ℝ)
  have d1 : ∀ m, 1 ≤ d m := fun m => by
    change (1:ℝ) ≤ ((A.S.denominator m).val : ℝ)
    exact Nat.one_le_cast.2 (A.S.denominator m).pos
  have dpos : ∀ m, 0 < d m := fun m => by linarith [d1 m]
  have hside : ∀ m, ((A.S.side m p).val : ℝ)^4 = V * d m^4 := by
    intro m
    have : ((A.S.side m p).val : ℝ) = (A.S.period p).val * (A.S.denominator m).val := by simp [Schedule.side]
    rw [this, mul_pow]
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
  set e : ℝ := Real.exp (-((1 - η) * b)) with he
  have he0 : 0 < e := Real.exp_pos _
  -- the noise of all levels
  have hterm : ∀ m ∈ Finset.range N, 4 * ((A.S.side m p).val : ℝ)^4 * leak (A.levels.clock.op m p) G (A.β N p (m+1)) ≤
      4 * V * e * (1/2)^m := by
    intro m hm
    have hm' : m + 1 ≤ N := Finset.mem_range.1 hm
    have hx := hβB _ hm'
    have h2 := leak_le (G := G) (A.levels.clock.op m p) hp (hB2.trans hx)
      ((hB _ hx).trans (by nlinarith))
    have h3 : Real.log (d m) ≤ Real.log (d (m+1)) := by
      apply Real.log_le_log (dpos m)
      have : d (m+1) = d m * ((A.S.block m).val : ℝ) := by simp [d, Schedule.denominator]
      have h4 : (1:ℝ) ≤ (A.S.block m).val := by exact_mod_cast (A.S.block m).pos
      rw [this]; exact le_mul_of_one_le_right (dpos m).le h4
    have h5 : Real.exp (-(A.β N p (m+1))) ≤ e * (d m ^ 9)⁻¹ := by
      rw [he, ← hexp m 9, ← Real.exp_add]
      apply Real.exp_le_exp.2
      have := hβ _ hm'
      have h6 : (1 - η) * b ≤ b := by nlinarith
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
        ≤ 4 * (V * d m^4) * (e * (d m ^ 9)⁻¹) := by
          rw [hside m]
          exact mul_le_mul_of_nonneg_left (h2.trans h5) (by have := dpos m; positivity)
      _ = 4 * V * e * (d m^4 * (d m ^ 9)⁻¹) := by ring
      _ ≤ 4 * V * e * (1/2)^m := mul_le_mul_of_nonneg_left h6 (by positivity)
  have hnoise : ∑ m ∈ Finset.range N, 4 * ((A.S.side m p).val : ℝ)^4 *
      leak (A.levels.clock.op m p) G (A.β N p (m+1)) ≤ 8 * V * e := by
    refine (Finset.sum_le_sum hterm).trans ?_
    rw [← Finset.mul_sum]
    have h2 : ∑ m ∈ Finset.range N, (1/2:ℝ)^m ≤ 2 := by
      have := summable_geometric_two.sum_le_tsum (Finset.range N) fun m _ => by positivity
      rwa [tsum_geometric_two] at this
    calc 4 * V * e * ∑ m ∈ Finset.range N, (1/2:ℝ)^m
        ≤ 4 * V * e * 2 := mul_le_mul_of_nonneg_left h2 (by positivity)
      _ = _ := by ring
  -- the finest lattice
  have hfine : (law G (A.S.side N p) (A.β N p N)).real {U | FlatAt π U}ᶜ ≤ 6 * V * e := by
    have h4 : 4 ∣ (A.S.side N p).val := by
      have : (A.S.side N p).val = (A.S.period p).val * (A.S.denominator N).val := by simp [Schedule.side]
      rw [this]; exact Dvd.dvd.mul_right (A.S.period_four p) _
    have hN := hβB N le_rfl
    have h1 := finest_bad (G := G) hπ h4 (by linarith : (1:ℝ) ≤ A.β N p N)
    refine h1.trans ?_
    have h2 := hB _ hN
    have h3 : Real.exp (16 * levy G (A.β N p N) - A.β N p N) ≤ e * (d N ^ 4)⁻¹ := by
      rw [he, ← hexp N 4, ← Real.exp_add]
      apply Real.exp_le_exp.2
      have h5 := hβ N le_rfl
      have h6 := Real.log_nonneg (d1 N)
      have h7 : (1 - η) * (b + 9 * Real.log (d N)) ≤ (1 - η) * A.β N p N :=
        mul_le_mul_of_nonneg_left h5 (by linarith)
      have h8 : 4 * Real.log (d N) ≤ (1 - η) * (9 * Real.log (d N)) := by nlinarith
      push_cast
      nlinarith
    calc 6 * ((A.S.side N p).val : ℝ)^4 * Real.exp (16 * levy G (A.β N p N) - A.β N p N)
        ≤ 6 * (V * d N^4) * (e * (d N ^ 4)⁻¹) := by
          rw [hside N]
          exact mul_le_mul_of_nonneg_left h3 (by have := dpos N; positivity)
      _ = 6 * V * e := by have := (dpos N).ne'; field_simp
  exact ⟨hnoise, hfine⟩

variable {A : History G}

/-- From level `k` down to level `m`. -/
theorem P_sum_from (hA : A.Selected) (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hC : A.levels.clock.kernel.frame_cut ≤ 1/5)
    (hD : A.levels.clock.kernel.predictor_cut ≤ 1) {N p : ℕ} (H : Set (Axis → Γ)) {m k : ℕ} (hmk : m ≤ k) (hk : k ≤ N) :
    P π A N p k H - ∑ j ∈ Finset.Ico m k,
      4 * ((A.S.side j p).val : ℝ)^4 * leak (A.levels.clock.op j p) G (A.β N p (j+1)) ≤ P π A N p m H := by
  induction k, hmk using Nat.le_induction with
  | base => simp
  | succ k hmk ih =>
    have h1 := ih (by omega)
    have h2 := P_step (π := π) hA hπ hC hD (p := p) (Nat.lt_of_succ_le hk) H
    rw [Finset.sum_Ico_succ_top hmk]
    linarith

/-- The noise of the steps from level `N` down to level `m` is at most that of all steps. -/
theorem part_le (A : History G) {N p m : ℕ} :
    ∑ j ∈ Finset.Ico m N, 4 * ((A.S.side j p).val : ℝ)^4 * leak (A.levels.clock.op j p) G (A.β N p (j+1)) ≤
      ∑ j ∈ Finset.range N, 4 * ((A.S.side j p).val : ℝ)^4 * leak (A.levels.clock.op j p) G (A.β N p (j+1)) := by
  refine Finset.sum_le_sum_of_subset_of_nonneg ?_ fun j _ _ => ?_
  · intro j hj; exact Finset.mem_range.2 (Finset.mem_Ico.1 hj).2
  · exact mul_nonneg (by positivity) (leak_nonneg _ _)

/-- **Proposition 8 at every level, with the exponent `1 - η`.** -/
theorem sectors_keep_level (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hs : 9 ≤ G.slopeConstant - 1/16)
    {η : ℝ} (hη : 0 < η) (hη' : η ≤ 1/2) :
    ∃ B : ℝ, ∀ A : History G, A.Selected → A.levels.clock.kernel.penalty = 3 →
      A.levels.clock.kernel.frame_cut ≤ 1/5 → A.levels.clock.kernel.predictor_cut ≤ 1 → B ≤ A.levels.clock.bar →
      ∀ (N p m : ℕ) (H : Set (Axis → Γ)), m ≤ N →
        |P π A N p m H - P π A N p N H| ≤
          14 * ((A.S.period p).val : ℝ)^4 * Real.exp (-((1 - η) * A.levels.clock.bar)) := by
  obtain ⟨B, hB⟩ := level_bounds (π := π) hπ hs hη hη'
  refine ⟨B, fun A hA hp hC hD hb N p m₀ H hm₀ => ?_⟩
  obtain ⟨hnoise, hfine⟩ := hB A hA hp hb N p
  have hpart := (part_le (G := G) A (N := N) (p := p) (m := m₀)).trans hnoise
  have k1 := P_sum_from (π := π) hA hπ hC hD (p := p) H hm₀ (le_refl N)
  have k2 := P_sum_from (π := π) hA hπ hC hD (p := p) Hᶜ hm₀ (le_refl N)
  have k3 := P_compl (π := π) hA hπ (p := p) hm₀ H
  have k4 := P_compl_finest (π := π) hA hπ N p H
  have k5 : 0 ≤ ((A.S.period p).val : ℝ)^4 * Real.exp (-((1 - η) * A.levels.clock.bar)) := by positivity
  rw [abs_le]
  constructor <;> linarith

/-- The form that YM-R110xq uses: the exponent `3/4`. -/
theorem sectors_keep_three_quarters (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hs : 9 ≤ G.slopeConstant - 1/16) :
    ∃ B : ℝ, ∀ A : History G, A.Selected → A.levels.clock.kernel.penalty = 3 →
      A.levels.clock.kernel.frame_cut ≤ 1/5 → A.levels.clock.kernel.predictor_cut ≤ 1 → B ≤ A.levels.clock.bar →
      ∀ (N p m : ℕ) (H : Set (Axis → Γ)), m ≤ N →
        |P π A N p m H - P π A N p N H| ≤
          14 * ((A.S.period p).val : ℝ)^4 * Real.exp (-(3/4 * A.levels.clock.bar)) := by
  obtain ⟨B, h⟩ := sectors_keep_level (π := π) hπ hs (η := 1/4) (by norm_num) (by norm_num)
  refine ⟨B, fun A hA hp hC hD hb N p m H hm => ?_⟩
  have h1 := h A hA hp hC hD hb N p m H hm
  norm_num at h1 ⊢
  exact h1
end YM.Sectors
#print axioms YM.Sectors.level_bounds
#print axioms YM.Sectors.sectors_keep_level
#print axioms YM.Sectors.sectors_keep_three_quarters
