import YM.Vac.Shelter
import YM.Work.H03
import Clauses
import PushCoupling
/-!
# YM-R110s: the empty density at two couplings

`Blank R`: the density `R` has no regular terms and no cluster weights.  Its value is `exp (v V - I(U))` on the fields without a
large plaquette and `0` on all others (`blank_eval`).

* `channels_diff`: on a field without a large plaquette the action of one level changes by at most
  `|β - β'| V slopeBudget` with the coupling; `slopeBudget` is of the order of the square of the threshold.
* `mass_le`: the integral of a lawful density is at most `exp (V (excess + w))` times its value at the flat field.
* `blank_step`: after one block step the logarithms of the two values at the flat field differ by at most
  `|β - β'| V slopeBudget + |β - β'| / β' (bonds * shellBill β' + V_c (excess + w))`.

No cluster expansion is used here, only `push_coupling`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Sectors.Coupling
open MeasureTheory Lattice Wilson RG Filter Set
open scoped BigOperators Topology Matrix.Norms.Frobenius

variable {G : Gauge} {n : Side}

theorem flags_pull {t : ℝ} {U : Config G n} (h : flags t U = ∅) (s : Signed) (b : Site n) :
    flags t (pull s b U) = ∅ := by
  have hf := Work.H03.flags_send s b t U
  rw [h] at hf
  exact Finset.image_eq_empty.mp hf

section action
variable {R : PathData G} {C : Clip} {p : BudgetPoint} {σ A Λ : ℝ}

theorem ell_small (h : R.Bounds C σ A Λ) {t : ℝ} {U : Config G n}
    (hU : ∀ f : Face (Per n), G.chord (faceValue U f) ≤ t) (x : Face (Per n)) : ‖R.ell U x‖ ≤ A * t := by
  obtain ⟨-, hg, hg'⟩ := h.rows x.2
  have t0 : 0 ≤ t := (G.chord_nonneg _).trans (hU x)
  let f i := |(R.row x.2 i).1| * Real.exp (σ * (R.row x.2 i).2.length)
  have he (i) : ‖R.ellTerms x i U‖ ≤ f i * t := by
    let k := (R.row x.2 i).2
    let c : Face (Per n) := (wrap n k.offset + x.1, k.plaq)
    have hc : faceValue (expandAt x.1 U) (k.offset, k.plaq) = faceValue U c := travel_at ..
    have hl : ‖k.atSite U x.1‖ ≤ t := by
      rw [Slot.atSite, Slot.eval, G.norm_adjoint, hc]; exact (G.curvature_norm _).trans (hU c)
    rw [PathData.ellTerms, norm_smul, Real.norm_eq_abs]
    refine mul_le_mul ?_ hl (norm_nonneg _) (by unfold f; positivity)
    exact le_mul_of_one_le_right (abs_nonneg _) (Real.one_le_exp (mul_nonneg h.width.le (by positivity)))
  have hv := (PathData.ell_dominated R h x).absolute U
  unfold PathData.ell
  refine le_trans (norm_tsum_le_tsum_norm hv) (le_trans (hv.tsum_le_tsum he (hg.mul_right _)) ?_)
  rw [tsum_mul_right]
  exact mul_le_mul_of_nonneg_right hg' t0

theorem base_small (h : R.Bounds C σ A Λ) {U : Config G n} (hU : flags p.threshold U = ∅) (x : Face (Per n)) :
    R.baseTerm C p U x ≤ C.direct * p.threshold^2/2 + (A * p.threshold)^2/2 := by
  have hc := (flags_empty _ U).1 hU
  have hh := hc x
  have ht' := ell_small h hc x
  unfold PathData.baseTerm PathData.clipped
  rw [if_pos hh]
  apply add_le_add
  · have h1 := C.quadratic_pos.le
    have h2 := G.chord_nonneg (faceValue U x)
    gcongr
  split
  · exact div_le_div_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg _) ht' 2) (by positivity)
  positivity

/-- The part of the action that is multiplied by the coupling, in one channel. -/
def slope1 (R : PathData G) (C : Clip) (p : BudgetPoint) (U : Config G n) : ℝ :=
  (∑ f, R.baseTerm C p U f) + ∑ x : Site n, (PathData.atomSeries R.cubic p U x + PathData.atomSeries R.quartic p U x)

/-- Bound per site for `slope1` on fields without a plaquette larger than `t`. -/
def slopeBudget (C : Clip) (A t : ℝ) : ℝ := baseBudget C A t + (A*t^3 + A*t^4)

theorem slope1_abs (h : R.Bounds C σ A Λ) {U : Config G n} (hU : flags p.threshold U = ∅) :
    |slope1 R C p U| ≤ Fintype.card (Site n) * slopeBudget C A p.threshold := by
  have hs : ∑ f, R.baseTerm C p U f ≤ (Fintype.card (Site n) : ℝ) * baseBudget C A p.threshold := by
    apply le_trans (Finset.sum_le_sum fun f (_ : f ∈ Finset.univ) => base_small h hU f)
    simp [Face, mul_add, Site, mul_assoc, baseBudget]
  have h0 : 0 ≤ ∑ f, R.baseTerm C p U f := Finset.sum_nonneg fun x _ => R.base_nonneg C p U x
  have hk (x : Site n) : |PathData.atomSeries R.cubic p U x + PathData.atomSeries R.quartic p U x| ≤
      A*p.threshold^3 + A*p.threshold^4 :=
    (abs_add_le _ _).trans <| add_le_add (atomVolume _ _ _ _ h.width h.three) (atomVolume _ _ _ _ h.width h.four)
  have H := (Finset.abs_sum_le_sum_abs (fun x : Site n => PathData.atomSeries R.cubic p U x +
    PathData.atomSeries R.quartic p U x) Finset.univ).trans (Finset.sum_le_sum fun i _ => hk i)
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at H
  unfold slope1 slopeBudget
  rw [mul_add]
  refine (abs_add_le _ _).trans (add_le_add ?_ H)
  rw [abs_of_nonneg h0]; exact hs

/-- The action of one level at two couplings, on a field without a large plaquette. -/
theorem channels_diff (h : R.Bounds C σ A Λ) {U : Config G n} (hU : flags p.threshold U = ∅) (β β' : ℝ) :
    |R.inChannels C p β U - R.inChannels C p β' U| ≤
      |β - β'| * (Fintype.card (Site n) * slopeBudget C A p.threshold) := by
  have e (s : Signed) : R.principal C p β (pull s 0 U) - R.principal C p β' (pull s 0 U) =
      (β - β') * slope1 R C p (pull s 0 U) := by
    unfold PathData.principal slope1; ring
  have h1 (s : Signed) : |R.principal C p β (pull s 0 U) - R.principal C p β' (pull s 0 U)| ≤
      |β - β'| * (Fintype.card (Site n) * slopeBudget C A p.threshold) := by
    rw [e, abs_mul]; exact mul_le_mul_of_nonneg_left (slope1_abs h (flags_pull hU s 0)) (abs_nonneg _)
  unfold PathData.inChannels
  have hc : (0:ℝ) < Fintype.card Signed := by exact_mod_cast Fintype.card_pos
  rw [← mul_sub, ← Finset.sum_sub_distrib, abs_mul, abs_of_nonneg (inv_nonneg.2 hc.le)]
  have h2 := (Finset.abs_sum_le_sum_abs (fun s : Signed => R.principal C p β (pull s 0 U) -
    R.principal C p β' (pull s 0 U)) Finset.univ).trans (Finset.sum_le_sum fun s _ => h1 s)
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at h2
  rw [inv_mul_le_iff₀ hc]; exact h2
end action

section blank

/-- A density without regular terms and without cluster weights. -/
structure Blank (R : Rep G n) : Prop where
  e : ∀ i U, R.activities.E i U = 0
  k : ∀ i U, R.activities.K i U = 0

theorem blank_additive {R : Rep G n} (h : Blank R) (U : Config G n) : R.activities.additive R.p U = 0 := by
  unfold Activities.additive
  have h1 : ∀ i, R.activities.regularOccurrence R.p i U = 0 := by
    intro i
    unfold Activities.regularOccurrence
    by_cases hh : Healthy R.p.threshold (R.activities.reg i).support U
    · rw [masked_eq _ _ _ _ hh]; exact h.e i U
    · exact masked_ne _ _ _ _ hh
  simp [h1]

theorem blank_gas {R : Rep G n} (h : Blank R) {U : Config G n} (hU : flags R.p.threshold U ≠ ∅) :
    R.activities.gas R.p U = 0 := by
  classical
  unfold Activities.gas
  have h1 : ∀ b, R.activities.gasOccurrence R.p b U = 0 := by
    intro b
    unfold Activities.gasOccurrence
    split
    next had =>
      rcases b.eq_empty_or_nonempty with rfl | ⟨i, hi⟩
      · exact absurd (by simpa using had.2.symm) hU
      · exact Finset.prod_eq_zero hi (h.k i U)
    next => rfl
  simp [h1]

theorem blank_eval {R : Rep G n} (h : Blank R) {U : Config G n} (hU : flags R.p.threshold U = ∅) :
    R.eval U = Real.exp (R.v * Fintype.card (Site n) - R.path.inChannels R.clip R.p R.beta U) := by
  unfold Rep.eval Rep.exponent
  rw [blank_additive h, Activities.gas_one _ _ hU, sub_zero, mul_one]

theorem blank_zero {R : Rep G n} (h : Blank R) {U : Config G n} (hU : flags R.p.threshold U ≠ ∅) : R.eval U = 0 := by
  unfold Rep.eval
  rw [blank_gas h hU, mul_zero]

theorem blank_nonneg {R : Rep G n} (h : Blank R) (U : Config G n) : 0 ≤ R.eval U := by
  by_cases hU : flags R.p.threshold U = ∅
  · rw [blank_eval h hU]; exact (Real.exp_pos _).le
  · exact (blank_zero h hU).ge

/-- Two empty densities with the same data except the coupling. -/
theorem blank_le {R R' : Rep G n} (h : Blank R) (h' : Blank R') {σ A Λ : ℝ} (hp : R.path = R'.path) (hc : R.clip = R'.clip)
    (ht : R.p = R'.p) (hv : R.v = R'.v) (hB : R'.path.Bounds R'.clip σ A Λ) (U : Config G n) :
    R.eval U ≤ Real.exp (|R.beta - R'.beta| * (Fintype.card (Site n) * slopeBudget R'.clip A R'.p.threshold)) *
      R'.eval U := by
  by_cases hU : flags R'.p.threshold U = ∅
  · have hU' : flags R.p.threshold U = ∅ := by rw [ht]; exact hU
    rw [blank_eval h hU', blank_eval h' hU, ← Real.exp_add, hp, hc, ht, hv]
    apply Real.exp_le_exp.2
    have h1 := channels_diff hB hU R.beta R'.beta
    have h2 := (abs_le.1 h1).1
    linarith
  · have hU' : flags R.p.threshold U ≠ ∅ := by rw [ht]; exact hU
    rw [blank_zero h hU', blank_zero h' hU, mul_zero]
end blank

section mass
variable {R : Rep G n} {σ A Λ δ w : ℝ}

/-- The sum over the exact covers is at most `exp (V w)`. -/
theorem gas_top (h : R.Lawful σ A Λ δ w) (hw : 0 ≤ w) (U : Config G n) :
    R.activities.gas R.p U ≤ Real.exp (Fintype.card (Site n) * w) := by
  have hc : (Fintype.card (Site n) : ℝ) = (n.val : ℝ)^4 := by rw [site_card]; push_cast; rfl
  have h0 : (0:ℝ) ≤ (n.val : ℝ)^4 * w := by positivity
  rw [hc]
  by_cases hU : flags R.p.threshold U = ∅
  · rw [Activities.gas_one _ _ hU]; exact Real.one_le_exp h0
  · have h1 := (le_abs_self _).trans (Activities.gas_le h.labels hU)
    linarith

/-- The integral of a lawful density is not much larger than `exp (v V)`, its value at the flat field. -/
theorem mass_le (h : R.Lawful σ A Λ δ w) (hw : 0 ≤ w) (hs : 0 ≤ R.beta) :
    ∫ U, R.eval U ∂(prior G n) ≤ Real.exp (R.scalar + Fintype.card (Site n) * (R.exCost A Λ δ + w)) := by
  have h1 (U : Config G n) : R.eval U ≤ Real.exp (R.scalar + Fintype.card (Site n) * (R.exCost A Λ δ + w)) := by
    unfold Rep.eval
    have a1 := Real.exp_le_exp.2 (R.exponent_hi h hs U)
    refine (mul_le_mul_of_nonneg_left (gas_top h hw U) (Real.exp_pos _).le).trans ?_
    refine (mul_le_mul_of_nonneg_right a1 (Real.exp_pos _).le).trans (le_of_eq ?_)
    rw [← Real.exp_add]; congr 1; ring
  have h2 := integral_mono ((R.envelope h).integrable (prior G n)) (integrable_const _) h1
  simpa using h2
end mass

/-- **One block step of the empty density at two couplings.** -/
theorem blank_step {c f : Side} (S : StepData c f) (hK : S.patch.Branches S.kernel G) {R R' : Rep G f} {Q : Rep G c}
    {σ A Λ δ w σ' A' Λ' δ' w' : ℝ}
    (h : Blank R) (h' : Blank R') (hp : R.path = R'.path) (hc : R.clip = R'.clip) (ht : R.p = R'.p) (hv : R.v = R'.v)
    (hR : R.Lawful σ A Λ δ w) (hR' : R'.Lawful σ A Λ δ w) (hQ : Q.Lawful σ' A' Λ' δ' w') (hw : 0 ≤ w')
    (hβ : 0 < R.beta) (hβ' : 0 < R'.beta) (hQβ : 0 ≤ Q.beta) (hx : 0 ≤ Q.exCost A' Λ' δ')
    (e : Q.eval = S.push R'.beta R'.eval) (hpos : 0 < S.push R.beta R.eval 1) (hQ1 : Q.eval 1 = Real.exp Q.scalar) :
    Real.log (S.push R.beta R.eval 1) - Real.log (S.push R'.beta R'.eval 1) ≤
      |R.beta - R'.beta| * (Fintype.card (Site f) * slopeBudget R'.clip A R'.p.threshold) +
        |R.beta - R'.beta| / R'.beta * (bonds c * SectorNext.Vacuum.shellBill G S R'.beta +
          Fintype.card (Site c) * (Q.exCost A' Λ' δ' + w')) := by
  have i1 := (R.envelope hR).integrable (prior G f)
  have i2 := (R'.envelope hR').integrable (prior G f)
  have hker : S.IsKernel R'.beta G := S.isKernel hK R'.beta
  have e1 : ∫ U, R'.eval U ∂(prior G f) = ∫ V, Q.eval V ∂(prior G c) := by
    rw [e]; exact (StepData.push_integral hker _ i2).symm
  have e2 : S.push R'.beta R'.eval 1 = Real.exp Q.scalar := by rw [← e, hQ1]
  have hM := mass_le hQ hw hQβ
  have h0 : 0 ≤ (Fintype.card (Site c) : ℝ) * (Q.exCost A' Λ' δ' + w') := by positivity
  have key := push_coupling S hK hβ hβ' (M := Real.exp (Fintype.card (Site c) * (Q.exCost A' Λ' δ' + w')))
    (Real.one_le_exp h0) i1 i2 (blank_nonneg h') (blank_le h h' hp hc ht hv hR'.paths) 1 hpos
    (by rw [e2]; exact Real.exp_pos _)
    (by rw [e1, e2, ← Real.exp_add]; refine hM.trans (le_of_eq ?_); congr 1; ring)
  rwa [Real.log_exp] at key

end YM.Sectors.Coupling
#print axioms YM.Sectors.Coupling.channels_diff
#print axioms YM.Sectors.Coupling.mass_le
#print axioms YM.Sectors.Coupling.blank_step
