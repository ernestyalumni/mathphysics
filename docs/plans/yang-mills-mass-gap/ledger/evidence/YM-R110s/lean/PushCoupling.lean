import YM.RG.History
import YM.SectorNext.VACUUM_NORMALIZATION.Noise
import YM.Push.BETA_TRANSPORT.Noise
/-!
# YM-R110s: one block step at two couplings

`S.push β F V` is the integral of `F` against the kernel of one block step.  We compare `push β (g β) V` with
`push β' (g β') V` for nonnegative densities `g`, if

* `g β ≤ exp D * g β'` pointwise, and
* the total mass of `g β'` is at most `M` times `push β' (g β') V` (for the flat field `V` this follows from the form of
  the pushed density).

Result (`push_coupling`): the logarithm grows by at most
`D + |β - β'| / β' * (number of coarse bonds * shellBill β' + log M)`.  Nothing else about the densities enters.
The proof uses that `x ↦ exp x` is convex, that is the monotonicity of the L^p norms of the noise.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Sectors.Coupling
open MeasureTheory Lattice Wilson RG Filter Set
open Push.BetaTransport
open scoped BigOperators Topology Matrix.Norms.Frobenius

section gibbs
variable {α : Type*} [MeasurableSpace α] {H : α → ℝ} {A : ℝ} {μ : Measure α} [IsProbabilityMeasure μ]

theorem tangent (h : Gibbs.EnergyEstimate H A) (b s : ℝ) :
    Gibbs.Z μ H b * Real.exp (-s * Gibbs.mean μ H b) ≤ Gibbs.Z μ H (b+s) := by
  have hz := h.Z_pos (μ := μ) b
  obtain ⟨m, hm⟩ : ∃ m, m = Gibbs.mean μ H b := ⟨_, rfl⟩
  have i0 : Integrable (Gibbs.factor H b) μ := h.factor_integrable b
  have i1 : Integrable (fun x => Gibbs.factor H b x * H x) μ :=
    i0.mul_bdd h.measurable.aestronglyMeasurable (Eventually.of_forall h.norm_le)
  have e1 : (∫ x, Gibbs.factor H b x * H x ∂μ) = Gibbs.Z μ H b * m := by
    rw [hm, Gibbs.mean]
    simp only [Gibbs.tilt, mul_assoc, integral_const_mul]
    rw [mul_inv_cancel_left₀ hz.ne']
  have e2 : (∫ x, (Gibbs.factor H b x - s * (Gibbs.factor H b x * H x - m * Gibbs.factor H b x)) ∂μ) = Gibbs.Z μ H b := by
    have j1 : Integrable (fun x => Gibbs.factor H b x * H x - m * Gibbs.factor H b x) μ := i1.sub (i0.const_mul m)
    rw [integral_sub i0 (j1.const_mul s), integral_const_mul, integral_sub i1 (i0.const_mul m), integral_const_mul, e1]
    change Gibbs.Z μ H b - s * (Gibbs.Z μ H b * m - m * Gibbs.Z μ H b) = _
    ring
  have i3 : Integrable (fun x => Gibbs.factor H b x - s * (Gibbs.factor H b x * H x - m * Gibbs.factor H b x)) μ :=
    i0.sub ((i1.sub (i0.const_mul m)).const_mul s)
  rw [← hm, ← e2, ← integral_mul_const]
  refine integral_mono (i3.mul_const _) (h.factor_integrable (b+s)) fun x => ?_
  have k : 1 + -s * (H x - m) ≤ Real.exp (-s * (H x - m)) := by linarith [Real.add_one_le_exp (-s * (H x - m))]
  have e3 : Gibbs.factor H (b+s) x = Gibbs.factor H b x * Real.exp (-s * m) * Real.exp (-s * (H x - m)) := by
    unfold Gibbs.factor; rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
  have p : 0 ≤ Gibbs.factor H b x * Real.exp (-s * m) := (mul_pos (Gibbs.factor_pos H b x) (Real.exp_pos _)).le
  calc (Gibbs.factor H b x - s * (Gibbs.factor H b x * H x - m * Gibbs.factor H b x)) * Real.exp (-s * m)
      = Gibbs.factor H b x * Real.exp (-s * m) * (1 + -s * (H x - m)) := by ring
    _ ≤ _ := by rw [e3]; exact mul_le_mul_of_nonneg_left k p

theorem mean_log (h : Gibbs.EnergyEstimate H A) (b : ℝ) : b * Gibbs.mean μ H b ≤ -Real.log (Gibbs.Z μ H b) := by
  have hz := h.Z_pos (μ := μ) b
  have h1 := tangent (μ := μ) h b (-b)
  rw [add_neg_cancel, Gibbs.Z_zero, neg_neg] at h1
  have h2 := Real.log_le_log (mul_pos hz (Real.exp_pos _)) h1
  rw [Real.log_mul hz.ne' (Real.exp_pos _).ne', Real.log_exp, Real.log_one] at h2
  linarith

theorem Z_anti (h : Gibbs.EnergyEstimate H A) {b c : ℝ} (hbc : b ≤ c) : Gibbs.Z μ H c ≤ Gibbs.Z μ H b := by
  refine integral_mono (h.factor_integrable c) (h.factor_integrable b) fun x => ?_
  unfold Gibbs.factor
  exact Real.exp_le_exp.2 (by nlinarith [h.nonneg x])

theorem log_diff (h : Gibbs.EnergyEstimate H A) {b c : ℝ} (hb : 0 < b) (hbc : b ≤ c) :
    0 ≤ Real.log (Gibbs.Z μ H b) - Real.log (Gibbs.Z μ H c) ∧
      Real.log (Gibbs.Z μ H b) - Real.log (Gibbs.Z μ H c) ≤ (c-b)/b * (-Real.log (Gibbs.Z μ H b)) := by
  have hz := h.Z_pos (μ := μ) b
  have hw := h.Z_pos (μ := μ) c
  refine ⟨sub_nonneg.2 (Real.log_le_log hw (Z_anti h hbc)), ?_⟩
  have h1 := tangent (μ := μ) h b (c-b)
  rw [add_sub_cancel] at h1
  have h2 := Real.log_le_log (mul_pos hz (Real.exp_pos _)) h1
  rw [Real.log_mul hz.ne' (Real.exp_pos _).ne', Real.log_exp] at h2
  have h3 : (c-b) * Gibbs.mean μ H b ≤ (c-b)/b * (-Real.log (Gibbs.Z μ H b)) := by
    have := mul_le_mul_of_nonneg_left (mean_log (μ := μ) h b) (div_nonneg (sub_nonneg.2 hbc) hb.le)
    calc (c-b) * Gibbs.mean μ H b = (c-b)/b * (b * Gibbs.mean μ H b) := by field_simp
      _ ≤ _ := this
  linarith
end gibbs

variable {G : Gauge} {c f : Side} (S : StepData c f)

/-- The price of the noise between a prediction and the coarse field. -/
def cost (V : Config G c) (U : Config G f) (t : S.Choices) : ℝ :=
  S.kernel.penalty * ∑ b, G.price (V b * (S.prediction U t b)⁻¹)

theorem cost_nonneg (V : Config G c) (U : Config G f) (t : S.Choices) : 0 ≤ cost S V U t :=
  mul_nonneg S.kernel.penalty_pos.le (Finset.sum_nonneg fun _ _ => (G.price_range _).1)

/-- The number of coarse bonds. -/
abbrev bonds (c : Side) : ℕ := Fintype.card (Edge (Site c))

theorem noise_eq (β : ℝ) (V : Config G c) (U : Config G f) (t : S.Choices) :
    S.noise β (S.prediction U t) V = ((S.penaltyZ β G)⁻¹)^(bonds c) * Real.exp (-β * cost S V U t) := by
  unfold StepData.noise StepData.penaltyWeight cost
  rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, ← Real.exp_sum]
  congr 2
  rw [Finset.mul_sum, Finset.mul_sum]
  exact Finset.sum_congr rfl fun b _ => by ring

/-- The kernel without its normalisation. -/
def core (β : ℝ) (V : Config G c) (U : Config G f) : ℝ := ∑ t, S.likelihood U t * Real.exp (-β * cost S V U t)

theorem density_eq (β : ℝ) (V : Config G c) (U : Config G f) :
    S.density β U V = ((S.penaltyZ β G)⁻¹)^(bonds c) * core S β V U := by
  unfold StepData.density core
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun t _ => by rw [noise_eq]; ring

theorem core_nonneg (β : ℝ) (V : Config G c) (U : Config G f) : 0 ≤ core S β V U :=
  Finset.sum_nonneg fun t _ => mul_nonneg (S.likelihood_pos U t) (Real.exp_pos _).le

theorem core_anti {β β' : ℝ} (h : β' ≤ β) (V : Config G c) (U : Config G f) : core S β V U ≤ core S β' V U := by
  refine Finset.sum_le_sum fun t _ => mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) (S.likelihood_pos U t)
  nlinarith [cost_nonneg S V U t]

theorem core_le_one (hK : S.patch.Branches S.kernel G) {β : ℝ} (hβ : 0 ≤ β) (V : Config G c) (U : Config G f) :
    core S β V U ≤ 1 := by
  calc core S β V U ≤ ∑ t, S.likelihood U t * 1 := by
        refine Finset.sum_le_sum fun t _ => mul_le_mul_of_nonneg_left (Real.exp_le_one_iff.2 ?_) (S.likelihood_pos U t)
        nlinarith [cost_nonneg S V U t]
    _ = 1 := by rw [← Finset.sum_mul, S.chosen hK, one_mul]

/-- Convexity of the exponential function, summed over the choices of the block step. -/
theorem core_convex (hK : S.patch.Branches S.kernel G) {β β' : ℝ} (h0 : 0 < β) (h : β ≤ β') (l : ℝ)
    (V : Config G c) (U : Config G f) :
    core S β V U ≤ Real.exp (-(β/β') * l) * (β/β' * Real.exp l * core S β' V U + (1 - β/β')) := by
  have h1 : 0 < β' := h0.trans_le h
  have ha : 0 ≤ β/β' := (div_pos h0 h1).le
  have hb : 0 ≤ 1 - β/β' := sub_nonneg.2 ((div_le_one h1).2 h)
  have key : ∀ t, Real.exp (-β * cost S V U t) ≤
      Real.exp (-(β/β') * l) * (β/β' * Real.exp l * Real.exp (-β' * cost S V U t) + (1 - β/β')) := by
    intro t
    have h2 := convexOn_exp.2 (mem_univ (l - β' * cost S V U t)) (mem_univ (0:ℝ)) ha hb (by ring)
    simp only [smul_eq_mul, mul_zero, add_zero, Real.exp_zero, mul_one] at h2
    have h3 : Real.exp (-β * cost S V U t) = Real.exp (-(β/β') * l) * Real.exp (β/β' * (l - β' * cost S V U t)) := by
      rw [← Real.exp_add]; congr 1; field_simp; ring
    rw [h3]
    refine mul_le_mul_of_nonneg_left (h2.trans (le_of_eq ?_)) (Real.exp_pos _).le
    rw [mul_assoc, ← Real.exp_add]; congr 3; ring
  calc core S β V U ≤ ∑ t, S.likelihood U t * (Real.exp (-(β/β') * l) *
        (β/β' * Real.exp l * Real.exp (-β' * cost S V U t) + (1 - β/β'))) :=
        Finset.sum_le_sum fun t _ => mul_le_mul_of_nonneg_left (key t) (S.likelihood_pos U t)
    _ = Real.exp (-(β/β') * l) * (β/β' * Real.exp l * core S β' V U + (1 - β/β') * ∑ t, S.likelihood U t) := by
        unfold core
        rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, Finset.mul_sum]
        exact Finset.sum_congr rfl fun t _ => by ring
    _ = _ := by rw [S.chosen hK, mul_one]

theorem core_integrable (hK : S.patch.Branches S.kernel G) (β : ℝ) (V : Config G c) {F : Config G f → ℝ}
    (hF : Integrable F (prior G f)) : Integrable (fun U => core S β V U * F U) (prior G f) := by
  have h1 := StepData.push_slice (S.isKernel hK β) V F hF
  have h2 := h1.const_mul ((S.penaltyZ β G)^(bonds c))
  refine h2.congr (Eventually.of_forall fun U => ?_)
  have hz := S.penaltyZ_pos β (G := G)
  show (S.penaltyZ β G)^(bonds c) * (S.density β U V • F U) = _
  rw [density_eq, smul_eq_mul, ← mul_assoc, ← mul_assoc, ← mul_pow, mul_inv_cancel₀ hz.ne', one_pow, one_mul]

theorem push_eq (β : ℝ) (F : Config G f → ℝ) (V : Config G c) :
    S.push β F V = ((S.penaltyZ β G)⁻¹)^(bonds c) * ∫ U, core S β V U * F U ∂(prior G f) := by
  unfold StepData.push
  rw [← integral_const_mul]
  exact integral_congr_ae (Eventually.of_forall fun U => by
    show S.density β U V • F U = _
    rw [density_eq, smul_eq_mul, mul_assoc])

/-- The normalisation of the noise on one bond, at two couplings. -/
theorem penalty_diff {b b' : ℝ} (hb : 0 < b) (h : b ≤ b') :
    0 ≤ Real.log (S.penaltyZ b G) - Real.log (S.penaltyZ b' G) ∧
      Real.log (S.penaltyZ b G) - Real.log (S.penaltyZ b' G) ≤ (b'-b)/b * SectorNext.Vacuum.shellBill G S b := by
  have k := log_diff (μ := G.probHaar) (link_estimate (G := G) S) hb h
  rw [← link_Z, ← link_Z] at k
  refine ⟨k.1, k.2.trans (mul_le_mul_of_nonneg_left ?_ (div_nonneg (sub_nonneg.2 h) hb.le))⟩
  have h1 := Real.log_le_log (Real.exp_pos _) (SectorNext.Vacuum.pZ_lo (G := G) S b)
  rw [Real.log_exp] at h1
  linarith

theorem shellBill_nonneg (S : StepData c f) (β : ℝ) : 0 ≤ SectorNext.Vacuum.shellBill G S β := by
  unfold SectorNext.Vacuum.shellBill
  have h1 : 1 ≤ 4 * (1 + |β|) := by linarith [abs_nonneg β]
  have h2 := S.kernel.penalty_pos
  have h3 := Real.log_nonneg h1
  positivity

/-- **One block step at two couplings.** -/
theorem push_coupling (hK : S.patch.Branches S.kernel G) {β β' D M : ℝ} (h0 : 0 < β) (h0' : 0 < β') (hM1 : 1 ≤ M)
    {g g' : Config G f → ℝ} (hg : Integrable g (prior G f)) (hg' : Integrable g' (prior G f)) (h1 : ∀ U, 0 ≤ g' U)
    (hD : ∀ U, g U ≤ Real.exp D * g' U) (V : Config G c)
    (hp : 0 < S.push β g V) (hp' : 0 < S.push β' g' V)
    (hM : ∫ U, g' U ∂(prior G f) ≤ M * S.push β' g' V) :
    Real.log (S.push β g V) - Real.log (S.push β' g' V) ≤
      D + |β - β'|/β' * (bonds c * SectorNext.Vacuum.shellBill G S β' + Real.log M) := by
  have hz := S.penaltyZ_pos β (G := G)
  have hz' := S.penaltyZ_pos β' (G := G)
  obtain ⟨I, hI⟩ : ∃ I, I = ∫ U, core S β V U * g U ∂(prior G f) := ⟨_, rfl⟩
  obtain ⟨J, hJ⟩ : ∃ J, J = ∫ U, core S β V U * g' U ∂(prior G f) := ⟨_, rfl⟩
  obtain ⟨I', hI'⟩ : ∃ I', I' = ∫ U, core S β' V U * g' U ∂(prior G f) := ⟨_, rfl⟩
  obtain ⟨m, hm⟩ : ∃ m, m = ∫ U, g' U ∂(prior G f) := ⟨_, rfl⟩
  have e : S.push β g V = ((S.penaltyZ β G)⁻¹)^(bonds c) * I := by rw [hI]; exact push_eq S β g V
  have e' : S.push β' g' V = ((S.penaltyZ β' G)⁻¹)^(bonds c) * I' := by rw [hI']; exact push_eq S β' g' V
  have pz : 0 < ((S.penaltyZ β G)⁻¹)^(bonds c) := pow_pos (inv_pos.2 hz) _
  have pz' : 0 < ((S.penaltyZ β' G)⁻¹)^(bonds c) := pow_pos (inv_pos.2 hz') _
  have Ip : 0 < I := pos_of_mul_pos_right (e ▸ hp) pz.le
  have Ip' : 0 < I' := pos_of_mul_pos_right (e' ▸ hp') pz'.le
  have hIJ : I ≤ Real.exp D * J := by
    rw [hI, hJ, ← integral_const_mul]
    refine integral_mono (core_integrable S hK β V hg) ((core_integrable S hK β V hg').const_mul _) fun U => ?_
    show core S β V U * g U ≤ Real.exp D * (core S β V U * g' U)
    calc core S β V U * g U ≤ core S β V U * (Real.exp D * g' U) :=
          mul_le_mul_of_nonneg_left (hD U) (core_nonneg S β V U)
      _ = _ := by ring
  have Jp : 0 < J := by
    by_contra hc
    have := mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos D).le (not_lt.1 hc)
    linarith
  have hs := shellBill_nonneg (G := G) S β'
  have hB : (0:ℝ) ≤ bonds c := Nat.cast_nonneg _
  -- the mass of `g'` against `I'`
  have hIm : I' ≤ m := by
    rw [hI', hm]
    refine integral_mono (core_integrable S hK β' V hg') hg' fun U => ?_
    exact mul_le_of_le_one_left (h1 U) (core_le_one S hK h0'.le V U)
  have mp : 0 < m := Ip'.trans_le hIm
  have Mp : 0 < M := zero_lt_one.trans_le hM1
  have hmass : Real.log m - Real.log I' ≤ bonds c * SectorNext.Vacuum.shellBill G S β' + Real.log M := by
    have a1 := Real.log_le_log mp (hm ▸ hM)
    rw [e', Real.log_mul Mp.ne' (mul_pos pz' Ip').ne', Real.log_mul pz'.ne' Ip'.ne', Real.log_pow, Real.log_inv] at a1
    have a2 := Real.log_le_log (Real.exp_pos _) (SectorNext.Vacuum.pZ_lo (G := G) S β')
    rw [Real.log_exp] at a2
    nlinarith [mul_le_mul_of_nonneg_left a2 hB]
  have hmass0 : 0 ≤ Real.log m - Real.log I' := sub_nonneg.2 (Real.log_le_log Ip' hIm)
  have hlogI : Real.log I ≤ D + Real.log J := by
    have := Real.log_le_log Ip hIJ
    rwa [Real.log_mul (Real.exp_pos D).ne' Jp.ne', Real.log_exp] at this
  rw [e, e', Real.log_mul pz.ne' Ip.ne', Real.log_mul pz'.ne' Ip'.ne', Real.log_pow, Real.log_pow, Real.log_inv, Real.log_inv]
  rcases le_total β' β with hc | hc
  · -- larger coupling: the kernel without normalisation decreases
    have hJ' : J ≤ I' := by
      rw [hJ, hI']
      refine integral_mono (core_integrable S hK β V hg') (core_integrable S hK β' V hg') fun U => ?_
      exact mul_le_mul_of_nonneg_right (core_anti S hc V U) (h1 U)
    have b1 := Real.log_le_log Jp hJ'
    have b2 := (penalty_diff (G := G) S h0' hc).2
    have b3 : |β - β'| = β - β' := abs_of_nonneg (sub_nonneg.2 hc)
    have b4 : 0 ≤ (β - β')/β' := div_nonneg (sub_nonneg.2 hc) h0'.le
    have b5 : 0 ≤ Real.log M + (bonds c) * SectorNext.Vacuum.shellBill G S β' := by linarith
    rw [b3]
    have b6 := mul_le_mul_of_nonneg_left b2 hB
    have b7 : 0 ≤ Real.log M := Real.log_nonneg hM1
    nlinarith [mul_nonneg b4 b7]
  · -- smaller coupling: convexity
    have b1 := (penalty_diff (G := G) S h0 hc).1
    have b3 : |β - β'| = β' - β := by rw [abs_sub_comm]; exact abs_of_nonneg (sub_nonneg.2 hc)
    have ha : 0 ≤ β/β' := (div_pos h0 h0').le
    have hb : 0 ≤ 1 - β/β' := sub_nonneg.2 ((div_le_one h0').2 hc)
    obtain ⟨l, hl⟩ : ∃ l, l = Real.log m - Real.log I' := ⟨_, rfl⟩
    have hel : Real.exp l * I' = m := by
      rw [hl, Real.exp_sub, Real.exp_log mp, Real.exp_log Ip', div_mul_cancel₀ _ Ip'.ne']
    have hJ' : J ≤ Real.exp (-(β/β') * l) * m := by
      have k1 : J ≤ ∫ U, Real.exp (-(β/β') * l) * (β/β' * Real.exp l * (core S β' V U * g' U) + (1 - β/β') * g' U)
          ∂(prior G f) := by
        rw [hJ]
        refine integral_mono (core_integrable S hK β V hg') ?_ fun U => ?_
        · exact (((core_integrable S hK β' V hg').const_mul _).add (hg'.const_mul _)).const_mul _
        · calc core S β V U * g' U ≤ _ := mul_le_mul_of_nonneg_right (core_convex S hK h0 hc l V U) (h1 U)
            _ = _ := by ring
      have k2 : (∫ U, Real.exp (-(β/β') * l) * (β/β' * Real.exp l * (core S β' V U * g' U) + (1 - β/β') * g' U)
          ∂(prior G f)) = Real.exp (-(β/β') * l) * (β/β' * Real.exp l * I' + (1 - β/β') * m) := by
        rw [integral_const_mul, integral_add ((core_integrable S hK β' V hg').const_mul _) (hg'.const_mul _),
          integral_const_mul, integral_const_mul, ← hI', ← hm]
      rw [k2] at k1
      refine k1.trans (le_of_eq ?_)
      rw [mul_assoc (β/β'), hel]; ring
    have b4 := Real.log_le_log Jp hJ'
    rw [Real.log_mul (Real.exp_pos _).ne' mp.ne', Real.log_exp] at b4
    have b5 : Real.log m = l + Real.log I' := by rw [hl]; ring
    have b6 : Real.log J - Real.log I' ≤ (1 - β/β') * l := by rw [b5] at b4; linarith
    have b7 : (1 - β/β') * l ≤ (1 - β/β') * (bonds c * SectorNext.Vacuum.shellBill G S β' + Real.log M) :=
      mul_le_mul_of_nonneg_left (hl ▸ hmass) hb
    have b8 : (β' - β)/β' = 1 - β/β' := by field_simp
    rw [b3, b8]
    have b9 := mul_nonneg hB b1
    linarith

end YM.Sectors.Coupling
#print axioms YM.Sectors.Coupling.push_coupling
