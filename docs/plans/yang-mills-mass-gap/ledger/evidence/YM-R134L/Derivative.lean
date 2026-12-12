import Spectrum

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR134
open Real Finset Set Filter
open scoped Topology

/-! Growth along the short direction. Differentiation takes place only
on finite nonzero spectra. Avoid taking the logarithm of a zero cost by
handling the empty residual spectrum separately. -/

variable {B : Budget} {ι : Type*}

def coef (s t a : ℝ) : ℝ := a/(1+s) - a^2/(1+t)

def profileDeriv (I : Finset ι) (x : ι → ℝ) (v : ℝ) : ℝ :=
  2 * ∑ i ∈ I, log (x i) *
    coef (mass I (atoms x v)) (quad I (atoms x v)) (atoms x v i)

variable {I : Finset ι} {x : ι → ℝ} {v : ℝ}

lemma Good.profile_deriv (H : Good I x) (hv : 1 ≤ v) :
    HasDerivAt (profile I x) (profileDeriv I x v) v := by
  let a := atoms x v
  have ha := H.power hv
  have sp : 0 < 1 + mass I a := add_pos_of_pos_of_nonneg zero_lt_one ha.mass_nonneg
  have tp : 0 < 1 + quad I a := add_pos_of_pos_of_nonneg zero_lt_one (quad_nonneg _ _)
  have da : ∀ i ∈ I, HasDerivAt (fun z => x i ^ z) (a i * log (x i)) v :=
    fun i hi => (Real.hasStrictDerivAt_const_rpow (H.pos i hi) v).hasDerivAt
  have ds : HasDerivAt (fun z => mass I (atoms x z)) (∑ i ∈ I, a i * log (x i)) v :=
    HasDerivAt.fun_sum da
  have dt : HasDerivAt (fun z => quad I (atoms x z))
      (∑ i ∈ I, 2*(a i)^2 * log (x i)) v := by
    unfold quad
    apply HasDerivAt.fun_sum
    intro i hi
    have der := (da i hi).pow 2
    convert der using 1
    · funext z; rfl
    change 2 * (x i ^ v)^2 * log (x i) =
        ↑(2:ℕ) * (x i ^ v) ^ ((2:ℕ)-1) * (x i ^ v * log (x i))
    norm_num
    ring
  have dl := (((ds.const_add 1).log sp.ne').const_mul 2).sub ((dt.const_add 1).log tp.ne')
  convert dl using 1
  · funext z; rfl
  unfold profileDeriv
  rw [Finset.sum_div,Finset.sum_div,Finset.mul_sum,Finset.mul_sum,← Finset.sum_sub_distrib]
  apply sum_congr rfl
  intro i _
  unfold coef
  dsimp only [a]
  ring

lemma coef_nonneg {a s t : ℝ} (pa : 0 ≤ a) (le : a ≤ s) (small : s ≤ B.radius) (pt : 0 ≤ t) :
    0 ≤ coef s t a := by
  have ps := pa.trans le
  refine sub_nonneg.mpr ?_
  rw [div_le_div_iff₀ (by positivity) (by positivity),sq,mul_assoc]
  apply mul_le_mul_of_nonneg_left _ pa
  nlinarith [mul_le_mul_of_nonneg_right (le.trans (small.trans B.radius_small)) ps,
    small.trans B.radius_small]

lemma sum_coef (H : Good I x) :
    (∑ i ∈ I, coef (mass I x) (quad I x) (x i)) =
      1/(1+quad I x) - 1/(1+mass I x) := by
  simp only [coef,Finset.sum_sub_distrib,← Finset.sum_div]
  change mass I x / (1 + mass I x) - quad I x / (1 + quad I x) = _
  have hs := H.mass_nonneg
  have ht := quad_nonneg I x
  field_simp
  ring

lemma Good.weighted_deriv (H : Good I x) (hv : 1 ≤ v)
    (small : mass I (atoms x v) ≤ B.radius) :
    2 * (1/(1+quad I (atoms x v)) - 1/(1+mass I (atoms x v))) *
      (-log (mass I (atoms x v))) ≤ -v * profileDeriv I x v := by
  have A := H.power hv
  rw [← sum_coef A, mul_assoc,Finset.sum_mul,profileDeriv,mul_left_comm (-v)]
  conv_rhs => rhs; rw [Finset.mul_sum]
  refine mul_le_mul_of_nonneg_left (sum_le_sum ?_) (by norm_num)
  intro i hi
  have ap := A.pos i hi
  have bound := neg_le_neg (Real.log_le_log ap (A.le_mass hi))
  have nn := coef_nonneg ap.le (A.le_mass hi) small (quad_nonneg I (atoms x v))
  have eq : log (atoms x v i) = v * log (x i) := Real.log_rpow (H.pos i hi) _
  refine (mul_le_mul_of_nonneg_left bound nn).trans_eq ?_
  rw [eq]
  ring

theorem Good.log_slope (H : Good I x) (ne : I.Nonempty)
    (small : level I x < B.cut) (hv : 1 ≤ v) :
    (profileDeriv I x v / profile I x v) * v ≤
      log (profile I x v) - log 2 + B.eps := by
  let a := atoms x v
  have A := H.power hv
  have ps : 0 < mass I a := A.mass_pos ne
  have nt := quad_nonneg I a
  have lp : 0 < profile I x v := A.level_pos ne
  have sz : mass I a ≤ B.radius := (H.mass_le hv).trans (H.small_mass small).le
  have q := bracket ps.le sz nt A.quad_sq
  have nv : 0 ≤ -log (mass I a) := by linarith [log_small ps sz]
  have l := slope_cap ps sz nt A.quad_sq
  have c : profile I x v * (log 2 - log (profile I x v) - B.eps) ≤
      -v * profileDeriv I x v := by
    refine (mul_le_mul_of_nonneg_left l lp.le).trans ?_
    rw [← mul_assoc]
    exact (mul_le_mul_of_nonneg_right q nv).trans (H.weighted_deriv hv sz)
  rw [div_mul_eq_mul_div, div_le_iff₀ lp]
  linarith only [c]

/-- Integrate the logarithmic derivative via an antitone quotient. -/
theorem Good.profile_contract (H : Good I x) (small : level I x < B.cut)
    {h : ℝ} (hp : 0 ≤ h) :
    profile I x (1+h) ≤ level I x ^ (1 + h) * exp (h * (B.eps - log 2)) := by
  by_cases ne : I.Nonempty
  · let f (v : ℝ) := (log (profile I x v) - log 2 + B.eps)/v
    let df (v : ℝ) := ((profileDeriv I x v / profile I x v) * v -
      (log (profile I x v) - log 2 + B.eps) * 1)/v^2
    have der : ∀ v : ℝ, 1 ≤ v → HasDerivAt f (df v) v := by
      intro v hv
      have p : 0 < profile I x v := (H.power hv).level_pos ne
      exact ((((H.profile_deriv hv).log p.ne').sub_const (log 2)).add_const
        (B.eps)).div (hasDerivAt_id' v) (by linarith)
    have anti : AntitoneOn f (Ici 1) := by
      refine antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici _)
        (fun v hv => (der v hv).continuousAt.continuousWithinAt)
        (fun v hv => (der v (interior_subset hv)).hasDerivWithinAt) ?_
      intro v hv
      have le := H.log_slope ne small (show 1 ≤ v from interior_subset hv)
      exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (by rwa [mul_one])) (sq_nonneg _)
    have a : 1 ≤ 1+h := by linarith
    have drop := anti (show 1 ∈ Ici (1:ℝ) from Set.mem_Ici.mpr le_rfl) (show 1+h ∈ Ici (1:ℝ) from Set.mem_Ici.mpr a) a
    unfold f at drop
    rw [profile_one,div_one,div_le_iff₀ (by positivity)] at drop
    rw [Real.rpow_def_of_pos (H.level_pos ne), ← Real.exp_add]
    have p : 0 < profile I x (1+h) := (H.power a).level_pos ne
    apply (Real.log_le_iff_le_exp p).1
    linarith only [drop]
  · rw [Finset.not_nonempty_iff_eq_empty.mp ne]
    simp only [profile,level,mass,quad,Finset.sum_empty,loss,add_zero,Real.log_one,
      mul_zero,sub_zero]
    exact mul_nonneg (Real.rpow_nonneg le_rfl _) (Real.exp_pos _).le

#print axioms Good.log_slope
#print axioms Good.profile_contract

end YMR134
end
