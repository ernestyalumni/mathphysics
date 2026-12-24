import BlockSectors
import YM.RG.Push
/-!
# YM-R110x, Proposition 8, first part: one block step

`Good π n H`: the configurations on the cube with `n` sites per side whose component field is flat, with holonomies in the
set `H`.  One block step sends `Good` of the fine lattice into `Good` of the coarse lattice, with the same `H`, unless the
noise on some coarse bond has a component different from 1.  `push_good`: so the weight of `Good` decreases by at most
`4 n^4 leak` in units of the total mass, for every nonnegative density.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sectors
open Lattice Wilson RG MeasureTheory Set Filter
open scoped BigOperators Topology Matrix.Norms.Frobenius

variable {G : Gauge} {Γ : Type*} [Group Γ] (π : G.El →* Γ)

/-- The holonomy of the component field along the axis `i`, starting at the origin. -/
def hol {n : Side} (U : Config G n) (i : Axis) : Γ := π (travel U 0 (List.replicate n.val (posDir i)))

/-- Flat component field, with holonomies in `H`. -/
def Good (n : Side) (H : Set (Axis → Γ)) : Set (Config G n) := {U | FlatAt π U ∧ hol π U ∈ H}

section Open
variable {π}

/-- The components are open, because the price is continuous and jumps to 1 outside the kernel of `π`. -/
theorem fiber_open (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (g : Γ) : IsOpen {u : G.El | π u = g} := by
  rw [isOpen_iff_mem_nhds]
  intro u hu
  have h1 : IsOpen {v : G.El | G.price (u⁻¹ * v) < 1} := isOpen_lt (by fun_prop) continuous_const
  have h2 : u ∈ {v : G.El | G.price (u⁻¹ * v) < 1} := by simp
  filter_upwards [h1.mem_nhds h2] with v hv
  have h3 : π (u⁻¹ * v) = 1 := by
    by_contra h; exact absurd (hπ _ h) (ne_of_lt hv)
  rw [map_mul, map_inv, inv_mul_eq_one] at h3
  exact h3.symm.trans hu

theorem good_open (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (n : Side) (H : Set (Axis → Γ)) :
    IsOpen (Good (G := G) π n H) := by
  have h1 : IsOpen {U : Config G n | FlatAt π U} := by
    have e : {U : Config G n | FlatAt π U} = ⋂ p : Face (Per n), (fun U => faceValue U p) ⁻¹' {u | π u = 1} := by
      ext U; simp [FlatAt]
    rw [e]
    exact isOpen_iInter_of_finite fun p => (fiber_open hπ 1).preimage (by unfold faceValue; fun_prop)
  have h2 : IsOpen {U : Config G n | hol π U ∈ H} := by
    rw [isOpen_iff_mem_nhds]
    intro U hU
    have h3 : IsOpen (⋂ i : Axis, (fun W : Config G n => travel W 0 (List.replicate n.val (posDir i))) ⁻¹'
        {u | π u = hol π U i}) :=
      isOpen_iInter_of_finite fun i => (fiber_open hπ _).preimage (by fun_prop)
    filter_upwards [h3.mem_nhds (mem_iInter.2 fun i => rfl)] with W hW
    have h4 : hol π W = hol π U := funext fun i => mem_iInter.1 hW i
    change hol π W ∈ H
    rw [h4]; exact hU
  exact h1.inter h2

theorem good_meas (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (n : Side) (H : Set (Axis → Γ)) :
    MeasurableSet (Good (G := G) π n H) := (good_open hπ n H).measurableSet
end Open

variable {c f : Side} (S : StepData c f)

/-- If no noise leaves the component 1, the coarse field is flat with the same holonomies. -/
theorem coarse_good (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hC : S.kernel.frame_cut ≤ 1/5)
    (hD : S.kernel.predictor_cut ≤ 1) {H : Set (Axis → Γ)} {U : Config G f} (hU : U ∈ Good π f H) (t : S.Choices)
    {V : Config G c} (hV : ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1) : V ∈ Good π c H := by
  obtain ⟨s, hs⟩ := exists_potential (flat_cover π hU.1 0)
  set L : ℕ := S.patch.L.val with hL
  -- the coarse field has the potential x ↦ s (L x)
  have key : ∀ (x : Cover) (i : Axis), s (L • (x + step i)) = s (L • x) * comp π (expandAt 0 V) (x,i) := by
    intro x i
    have h1 : π (V (wrap c x + 0, i)) = straightComp π S U (wrap c x + 0, i) := by
      have h2 := hV (wrap c x + 0, i)
      rw [map_mul, map_inv, mul_inv_eq_one] at h2
      rw [h2]; exact prediction_component π S hπ hC hD hU.1 t _
    have h3 : straightComp π S U (wrap c x + 0, i) = (s (L • x))⁻¹ * s (L • x + L • step i) := by
      unfold straightComp
      have h4 := travel_at (0 : Site f) U (L • x) (List.replicate L (posDir i))
      have h5 : S.ratio.embed (wrap c x + 0) = wrap f (L • x) + 0 := by
        rw [add_zero, add_zero, Ratio.embed_wrap]; rfl
      change π (travel U (S.ratio.embed (wrap c x + 0)) (List.replicate L (posDir i))) = _
      rw [h5, ← h4, map_travel, travel_potential hs, stop_replicate]
    change _ = s (L • x) * π (V (wrap c x + 0, i))
    rw [h1, h3, mul_inv_cancel_left, smul_add]
  constructor
  · intro p
    obtain ⟨y, ⟨⟨i, j⟩, hij⟩⟩ := p
    have h1 := travel_at (0 : Site c) V (lift y) (square i j)
    rw [wrap_lift, add_zero] at h1
    change π (travel V y (square i j)) = 1
    rw [← h1, map_travel, travel_potential (s := fun x => s (L • x)) key, square_stop, inv_mul_cancel]
  · have h2 : hol π V = hol π U := by
      funext i
      have h1 := travel_at (0 : Site c) V 0 (List.replicate c.val (posDir i))
      have h3 := travel_at (0 : Site f) U 0 (List.replicate f.val (posDir i))
      rw [map_zero, zero_add] at h1 h3
      unfold hol
      rw [← h1, ← h3, map_travel, map_travel, travel_potential (s := fun x => s (L • x)) key, travel_potential hs,
        stop_replicate, stop_replicate]
      simp only [smul_zero, zero_add]
      rw [← mul_smul, mul_comm L, S.sizes]
    change hol π V ∈ H
    rw [h2]; exact hU.2

/-- The weight of the components different from 1 in the law of the noise on one bond is at most this number. -/
def leak (G : Gauge) (β : ℝ) : ℝ := (S.penaltyZ β G)⁻¹ * Real.exp (-β * S.kernel.penalty)

theorem leak_nonneg (β : ℝ) : 0 ≤ leak S G β := mul_nonneg (inv_pos.2 (S.penaltyZ_pos β)).le (Real.exp_pos _).le

theorem factor_mass (β : ℝ) (Q : G.El) :
    (∫ u : G.El, (S.penaltyZ β G)⁻¹ * S.penaltyWeight β (u * Q⁻¹) ∂G.probHaar) = 1 := by
  have h := (measurePreserving_mul_right G.probHaar Q⁻¹).integral_comp
    ((Homeomorph.mulRight Q⁻¹).measurableEmbedding) (S.penaltyWeight β)
  rw [integral_const_mul, h, ← StepData.penaltyZ, inv_mul_cancel₀ (S.penaltyZ_pos β).ne']

open scoped Classical in
/-- The probability that the noise on some bond has a component different from 1. -/
theorem noise_tail (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (β : ℝ) (Q : Config G c) :
    (∫ V, S.noise β Q V * (if ∀ e, π (V e * (Q e)⁻¹) = 1 then 0 else 1) ∂prior G c) ≤
      Fintype.card (Edge (Site c)) * leak S G β := by
  let F (e b : Edge (Site c)) (u : G.El) : ℝ :=
    if b = e then leak S G β else (S.penaltyZ β G)⁻¹ * S.penaltyWeight β (u * (Q b)⁻¹)
  have hZ : 0 < (S.penaltyZ β G)⁻¹ := inv_pos.2 (S.penaltyZ_pos β)
  have hF0 : ∀ e b u, 0 ≤ F e b u := by
    intro e b u
    simp only [F]
    split_ifs
    · exact leak_nonneg S β
    · exact mul_nonneg hZ.le (Real.exp_pos _).le
  have hFc : ∀ e b, Continuous (F e b) := by
    intro e b
    simp only [F]
    split_ifs
    · exact continuous_const
    · exact continuous_const.mul ((S.penaltyWeight_cont β).comp (continuous_id.mul continuous_const))
  have hle : ∀ V : Config G c, S.noise β Q V * (if ∀ e, π (V e * (Q e)⁻¹) = 1 then 0 else 1) ≤ ∑ e, ∏ b, F e b (V b) := by
    intro V
    split_ifs with h
    · rw [mul_zero]; exact Finset.sum_nonneg fun e _ => Finset.prod_nonneg fun b _ => hF0 e b _
    · push Not at h
      obtain ⟨e, he⟩ := h
      rw [mul_one]
      refine le_trans ?_ (Finset.single_le_sum (f := fun e => ∏ b, F e b (V b))
        (fun e _ => Finset.prod_nonneg fun b _ => hF0 e b _) (Finset.mem_univ e))
      unfold StepData.noise
      refine Finset.prod_le_prod (fun b _ => mul_nonneg hZ.le (Real.exp_pos _).le) fun b _ => ?_
      simp only [F]
      split_ifs with hb
      · subst hb
        unfold leak StepData.penaltyWeight
        rw [hπ _ he, mul_one]
      · exact le_rfl
  have hc : ∀ e, Continuous fun V : Config G c => ∏ b, F e b (V b) := fun e =>
    continuous_finsetProd _ fun b _ => (hFc e b).comp (continuous_apply b)
  have hi : ∀ e, Integrable (fun V : Config G c => ∏ b, F e b (V b)) (prior G c) := fun e =>
    (hc e).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have hv : ∀ e, (∫ V, ∏ b, F e b (V b) ∂prior G c) = leak S G β := by
    intro e
    unfold prior
    rw [integral_fintype_prod_eq_prod (fun b u => F e b u), Finset.prod_eq_single e]
    · simp [F]
    · intro b _ hb
      simp only [F, if_neg hb]
      exact factor_mass S β (Q b)
    · simp
  refine (integral_mono_of_nonneg (Eventually.of_forall fun V => ?_) (integrable_finsetSum _ fun e _ => hi e)
    (Eventually.of_forall hle)).trans ?_
  · refine mul_nonneg (Finset.prod_nonneg fun b _ => mul_nonneg hZ.le (Real.exp_pos _).le) ?_
    split_ifs <;> norm_num
  · rw [integral_finsetSum _ fun e _ => hi e]
    simp only [hv, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, le_refl]

/-- From a good fine configuration the kernel leaves the good set with probability at most `4 c^4 leak`. -/
theorem density_bad (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hB : S.patch.Branches S.kernel G)
    (hC : S.kernel.frame_cut ≤ 1/5) (hD : S.kernel.predictor_cut ≤ 1) (β : ℝ) {H : Set (Axis → Γ)} {U : Config G f}
    (hU : U ∈ Good π f H) :
    (∫ V, (Good π c H)ᶜ.indicator (fun V => S.density β U V) V ∂prior G c) ≤
      Fintype.card (Edge (Site c)) * leak S G β := by
  classical
  have hm := (good_meas (G := G) hπ c H).compl
  have e : ∀ V, (Good π c H)ᶜ.indicator (fun V => S.density β U V) V =
      ∑ t, S.likelihood U t * (Good π c H)ᶜ.indicator (fun V => S.noise β (S.prediction U t) V) V := by
    intro V
    by_cases h : V ∈ (Good π c H)ᶜ
    · simp only [indicator_of_mem h]; rfl
    · simp only [indicator_of_notMem h, mul_zero, Finset.sum_const_zero]
  have hi : ∀ t, Integrable (fun V => (Good π c H)ᶜ.indicator (fun V => S.noise β (S.prediction U t) V) V) (prior G c) :=
    fun t => (S.noise_integrable β _).indicator hm
  rw [integral_congr_ae (Eventually.of_forall e), integral_finsetSum _ fun t _ => (hi t).const_mul _]
  have hb : ∀ t, (∫ V, (Good π c H)ᶜ.indicator (fun V => S.noise β (S.prediction U t) V) V ∂prior G c) ≤
      Fintype.card (Edge (Site c)) * leak S G β := by
    intro t
    refine le_trans (integral_mono_of_nonneg (Eventually.of_forall fun V => ?_) ?_ (Eventually.of_forall fun V => ?_))
      (noise_tail π S hπ β (S.prediction U t))
    · refine indicator_nonneg (fun V _ => ?_) V
      exact Finset.prod_nonneg fun b _ => mul_nonneg (inv_pos.2 (S.penaltyZ_pos β)).le (Real.exp_pos _).le
    · have hms : MeasurableSet {V : Config G c | ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1} := by
        have e1 : {V : Config G c | ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1} =
            ⋂ e, (fun V : Config G c => V e * (S.prediction U t e)⁻¹) ⁻¹' {u | π u = 1} := by ext V; simp
        rw [e1]
        exact (isOpen_iInter_of_finite fun e => (fiber_open hπ 1).preimage (by fun_prop)).measurableSet
      have h1 := (S.noise_integrable β (S.prediction U t)).indicator hms.compl
      refine h1.congr (Eventually.of_forall fun V => ?_)
      by_cases h : V ∈ {V : Config G c | ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1}
      · change _ = _ * (if ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1 then (0:ℝ) else 1)
        have h' : ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1 := h
        rw [indicator_of_notMem (by simpa using h), if_pos h', mul_zero]
      · change _ = _ * (if ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1 then (0:ℝ) else 1)
        have h' : ¬ ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1 := h
        rw [indicator_of_mem (show V ∈ _ᶜ from h), if_neg h', mul_one]
    · have h0 : 0 ≤ S.noise β (S.prediction U t) V :=
        Finset.prod_nonneg fun b _ => mul_nonneg (inv_pos.2 (S.penaltyZ_pos β)).le (Real.exp_pos _).le
      by_cases h : ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1
      · have h1 := coarse_good π S hπ hC hD hU t h
        change (Good π c H)ᶜ.indicator (fun V => S.noise β (S.prediction U t) V) V ≤
          S.noise β (S.prediction U t) V * (if ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1 then (0:ℝ) else 1)
        rw [indicator_of_notMem (by simpa using h1), if_pos h, mul_zero]
      · change (Good π c H)ᶜ.indicator (fun V => S.noise β (S.prediction U t) V) V ≤
          S.noise β (S.prediction U t) V * (if ∀ e, π (V e * (S.prediction U t e)⁻¹) = 1 then (0:ℝ) else 1)
        rw [if_neg h, mul_one]
        exact indicator_le_self' (fun _ _ => h0) V
  calc ∑ t, ∫ V, S.likelihood U t * (Good π c H)ᶜ.indicator (fun V => S.noise β (S.prediction U t) V) V ∂prior G c
      ≤ ∑ t, S.likelihood U t * (Fintype.card (Edge (Site c)) * leak S G β) := by
        refine Finset.sum_le_sum fun t _ => ?_
        rw [integral_const_mul]
        exact mul_le_mul_of_nonneg_left (hb t) (S.likelihood_pos U t)
    _ = Fintype.card (Edge (Site c)) * leak S G β := by rw [← Finset.sum_mul, S.chosen hB U, one_mul]

/-- **One block step.**  The weight of the good set decreases by at most `4 c^4 leak` times the total mass. -/
theorem push_good (hπ : ∀ u, π u ≠ 1 → G.price u = 1) (hB : S.patch.Branches S.kernel G)
    (hC : S.kernel.frame_cut ≤ 1/5) (hD : S.kernel.predictor_cut ≤ 1) (β : ℝ) (H : Set (Axis → Γ))
    {F : Config G f → ℝ} (hF : Integrable F (prior G f)) (h0 : ∀ U, 0 ≤ F U) :
    (∫ U in Good π f H, F U ∂prior G f) - Fintype.card (Edge (Site c)) * leak S G β * ∫ U, F U ∂prior G f ≤
      ∫ V in Good π c H, S.push β F V ∂prior G c := by
  have hK : S.IsKernel β G := S.isKernel hB β
  have mf := good_meas (G := G) hπ f H
  have mc := good_meas (G := G) hπ c H
  set F' : Config G f → ℝ := (Good π f H).indicator F with hF'
  have iF' : Integrable F' (prior G f) := hF.indicator mf
  have p0 : ∀ U, 0 ≤ F' U := fun U => indicator_nonneg (fun U _ => h0 U) U
  have ple : ∀ U, F' U ≤ F U := fun U => indicator_le_self' (fun U _ => h0 U) U
  have iP := StepData.push_integrable hK F hF
  have iP' := StepData.push_integrable hK F' iF'
  have e1 : (∫ V, S.push β F' V ∂prior G c) = ∫ U in Good π f H, F U ∂prior G f := by
    rw [StepData.push_integral hK F' iF', hF', integral_indicator mf]
  have hmono : ∀ V, S.push β F' V ≤ S.push β F V := by
    intro V
    refine integral_mono (StepData.push_slice hK V F' iF') (StepData.push_slice hK V F hF) fun U => ?_
    exact mul_le_mul_of_nonneg_left (ple U) (hK.positive U V)
  have e2 : (∫ V in Good π c H, S.push β F' V ∂prior G c) ≤ ∫ V in Good π c H, S.push β F V ∂prior G c :=
    setIntegral_mono iP'.integrableOn iP.integrableOn hmono
  have e3 := integral_add_compl mc iP'
  -- the part that leaves the good set
  have e4 : (∫ V in (Good π c H)ᶜ, S.push β F' V ∂prior G c) ≤
      Fintype.card (Edge (Site c)) * leak S G β * ∫ U, F U ∂prior G f := by
    rw [← integral_indicator mc.compl]
    let Φ (V : Config G c) (U : Config G f) : ℝ := (Good π c H)ᶜ.indicator (fun V => S.density β U V * F' U) V
    have h1 : ∀ V, (Good π c H)ᶜ.indicator (S.push β F') V = ∫ U, Φ V U ∂prior G f := by
      intro V
      by_cases h : V ∈ (Good π c H)ᶜ
      · rw [indicator_of_mem h]
        refine integral_congr_ae (Eventually.of_forall fun U => ?_)
        simp only [Φ, indicator_of_mem h, smul_eq_mul]
      · rw [indicator_of_notMem h]
        simp only [Φ, indicator_of_notMem h, integral_zero]
    have h2 : Integrable (Function.uncurry Φ) ((prior G c).prod (prior G f)) := by
      have h3 := (StepData.push_integrand hK F' iF').swap
      have h4 := h3.indicator (mc.compl.prod MeasurableSet.univ)
      refine h4.congr (Eventually.of_forall fun p => ?_)
      obtain ⟨V, U⟩ := p
      by_cases h : V ∈ (Good π c H)ᶜ
      · have h5 : ((V, U) : Config G c × Config G f) ∈ (Good π c H)ᶜ ×ˢ (univ : Set (Config G f)) := ⟨h, mem_univ _⟩
        rw [indicator_of_mem h5]
        simp only [Function.uncurry, Φ, indicator_of_mem h, Function.comp, Prod.swap, smul_eq_mul]
      · have h5 : ((V, U) : Config G c × Config G f) ∉ (Good π c H)ᶜ ×ˢ (univ : Set (Config G f)) := fun h6 => h h6.1
        rw [indicator_of_notMem h5]
        simp only [Function.uncurry, Φ, indicator_of_notMem h]
    rw [integral_congr_ae (Eventually.of_forall h1), integral_integral_swap h2]
    have h3 : ∀ U, (∫ V, Φ V U ∂prior G c) ≤ Fintype.card (Edge (Site c)) * leak S G β * F U := by
      intro U
      have h4 : ∀ V, Φ V U = (Good π c H)ᶜ.indicator (fun V => S.density β U V) V * F' U := by
        intro V
        by_cases h : V ∈ (Good π c H)ᶜ
        · simp only [Φ, indicator_of_mem h]
        · simp only [Φ, indicator_of_notMem h, zero_mul]
      rw [integral_congr_ae (Eventually.of_forall h4), integral_mul_const]
      by_cases hU : U ∈ Good π f H
      · have h5 := density_bad π S hπ hB hC hD β hU
        rw [hF', indicator_of_mem hU]
        exact mul_le_mul_of_nonneg_right h5 (h0 U)
      · rw [hF', indicator_of_notMem hU, mul_zero]
        exact mul_nonneg (mul_nonneg (Nat.cast_nonneg _) (leak_nonneg S β)) (h0 U)
    rw [← integral_const_mul]
    exact integral_mono h2.integral_prod_right (hF.const_mul _) h3
  linarith

/-- The step keeps densities nonnegative. -/
theorem push_nonneg (β : ℝ) {F : Config G f → ℝ} (h0 : ∀ U, 0 ≤ F U) (V : Config G c) :
    0 ≤ S.push β F V := integral_nonneg fun U => mul_nonneg (S.density_positive β U V) (h0 U)
end YM.Sectors
#print axioms YM.Sectors.push_good
