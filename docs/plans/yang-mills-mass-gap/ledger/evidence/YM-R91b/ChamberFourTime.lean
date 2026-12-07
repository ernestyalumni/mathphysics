import YM.OS.Core
import FourTime

set_option autoImplicit false
noncomputable section

namespace YM.OS.Chamber
open Filter Set
open scoped InnerProductSpace NNReal Topology
variable {G : Gauge} {L : Register G} {S : Table L} {a : Axis} (C : Chamber S a)

/-- Real diagonal OS time correlation, including its vacuum component. -/
def wordCorrelation (t : ℝ≥0) (z : Future L a →₀ ℂ) : ℝ :=
  (inner ℂ (C.GNS.stems z) (C.flow.E t (C.GNS.stems z))).re

theorem translated_stems (t : ℝ≥0) (z : Future L a →₀ ℂ) :
    C.flow.E t (C.GNS.stems z) = timed C.GNS t z := by
  induction z using Finsupp.induction_linear with
  | zero => simp
  | add x y hx hy => simp only [map_add, hx, hy]
  | single v c =>
    simp only [Kernel.Gram.stems, timed, Finsupp.linearCombination_single, map_smul, C.atBirth]

theorem wordCorrelation_eq_translate (t : ℝ≥0) (z : Future L a →₀ ℂ) :
    C.wordCorrelation t z = (inner ℂ (C.GNS.stems z) (timed C.GNS t z)).re := by
  rw [wordCorrelation, C.translated_stems]

theorem heat_pow (t : ℝ≥0) (n : ℕ) : (C.flow.E t)^n = C.flow.E (n • t) := by
  induction n with
  | zero => simp [C.flow.eZero]; rfl
  | succ n ih => rw [pow_succ, ih, succ_nsmul, C.flow.time]; rfl

theorem heat_selfAdjoint (t : ℝ≥0) : IsSelfAdjoint (C.flow.E t) := C.flow.sym t

private theorem scalar_left (r : ℝ) (x y : C.GNS.H) :
    (inner ℂ (r • x) y).re = r*(inner ℂ x y).re := by
  rw [← Complex.coe_smul, inner_smul_left]
  simp

private theorem stencil_vector (t : ℝ≥0) (q : ℝ) (v : C.GNS.H) :
    (inner ℂ ((cfc (YMFourTime.gapPolynomial q) (C.flow.E t)) v) v).re =
      q*(inner ℂ v (C.flow.E 0 v)).re - (2*q+1)*(inner ℂ v (C.flow.E t v)).re +
        (q+2)*(inner ℂ v (C.flow.E (2 • t) v)).re - (inner ℂ v (C.flow.E (3 • t) v)).re := by
  rw [YMFourTime.operator_stencil _ (C.heat_selfAdjoint t) q]
  simp only [C.flow.eZero, ContinuousLinearMap.id_apply,
    sub_apply, add_apply,
    smul_apply, Algebra.algebraMap_eq_smul_one,
    one_apply_eq_self, inner_sub_left, inner_add_left,
    Complex.sub_re, Complex.add_re, C.scalar_left, C.heat_pow,
    C.flow.swing]

theorem stencil_form (t : ℝ≥0) (q : ℝ) (z : Future L a →₀ ℂ) :
    (inner ℂ ((cfc (YMFourTime.gapPolynomial q) (C.flow.E t)) (C.GNS.stems z))
      (C.GNS.stems z)).re =
      q*C.wordCorrelation 0 z - (2*q+1)*C.wordCorrelation t z +
        (q+2)*C.wordCorrelation (2 • t) z - C.wordCorrelation (3 • t) z := C.stencil_vector t q (C.GNS.stems z)

/-- The four observed translates on each finite complex future-word combination suffice.
The fixed space can have any dimension. -/
theorem chamber_four_time_spectrum (t : ℝ≥0) (q : ℝ)
    (words : ∀ z : Future L a →₀ ℂ,
      0 ≤ q*C.wordCorrelation 0 z - (2*q+1)*C.wordCorrelation t z +
        (q+2)*C.wordCorrelation (2 • t) z - C.wordCorrelation (3 • t) z) :
    ∀ x ∈ spectrum ℝ (C.flow.E t), x ≤ q ∨ x = 1 := by
  apply YMFourTime.dense_criterion (C.flow.E t) (C.heat_selfAdjoint t) q
    (fun z : Future L a →₀ ℂ => C.GNS.stems z) C.GNS.whole
  simpa only [C.stencil_form] using words

/-- The native heat operators are positive by the half-time semigroup law. -/
theorem heat_nonneg (t : ℝ≥0) : 0 ≤ C.flow.E t := by
  let h := C.flow.E (t/2)
  have split : t / 2 + t / 2 = t := by simp
  have form : C.flow.E t = star h * h := by
    rw [← split, C.flow.time]
    change _ = (C.flow.E (t/2)).adjoint * C.flow.E (t/2)
    rw [C.flow.sym]
    rfl
  rw [form]
  exact star_mul_self_nonneg _

/-- A pair of widely separated times has the same ground contribution. Their
difference is geometrically small. The two times can be arbitrarily far apart. -/
theorem power_difference (t : ℝ≥0) (q : ℝ) (hq : 0 ≤ q) (h1 : q ≤ 1)
    (spec : ∀ x ∈ spectrum ℝ (C.flow.E t), x ≤ q ∨ x = 1)
    (n k : ℕ) :
    ‖C.flow.E (n • t) - C.flow.E ((n+k) • t)‖ ≤ q^n := by
  rw [← C.heat_pow, ← C.heat_pow]
  have hs := C.heat_selfAdjoint t
  rw [← cfc_pow_id (R := ℝ) (C.flow.E t) n hs, ← cfc_pow_id (R := ℝ) (C.flow.E t) (n+k) hs,
      ← cfc_sub (fun x : ℝ => x^n) (fun x : ℝ => x^(n+k)) (C.flow.E t)]
  apply norm_cfc_le (pow_nonneg hq n)
  intro x hx
  rcases spec x hx with h | rfl
  · have hx0 : 0 ≤ x := spectrum_nonneg_of_nonneg (C.heat_nonneg t) hx
    have hx1 : x ≤ 1 := h.trans h1
    have hk : x^k ≤ 1 := pow_le_one₀ hx0 hx1
    rw [Real.norm_eq_abs, pow_add, ← mul_one_sub]
    rw [abs_of_nonneg (mul_nonneg (pow_nonneg hx0 _) (sub_nonneg.mpr hk))]
    exact (mul_le_of_le_one_right (pow_nonneg hx0 _) (sub_le_self _ (pow_nonneg hx0 _))).trans
      (pow_le_pow_left₀ hx0 h n)
  · simp [pow_nonneg hq]

/-- Quantitative convergence to the source's actual projection onto the whole
common fixed space. -/
theorem ground_decay_of_spectrum (t : ℝ≥0) (ht : 0 < t) (q : ℝ) (hq : 0 ≤ q) (h1 : q ≤ 1)
    (spec : ∀ x ∈ spectrum ℝ (C.flow.E t), x ≤ q ∨ x = 1)
    (n : ℕ) (v : C.GNS.H) :
    ‖C.flow.E (n • t) v - C.flow.orth v‖ ≤ q^n * ‖v‖ := by
  have htime : Tendsto (fun k : ℕ => ((n+k) • t)) atTop atTop := by
    have step : Tendsto (fun k : ℕ => k • t) atTop atTop := by
      simpa only [nsmul_eq_mul] using (tendsto_natCast_atTop_atTop (R := ℝ≥0)).atTop_mul_const' ht
    exact step.comp (tendsto_atTop_mono (fun k => Nat.le_add_left k n) tendsto_id)
  have lim := (C.flow.emerges v).comp htime
  apply le_of_tendsto' ((tendsto_const_nhds.sub lim).norm)
  intro k
  let A := C.flow.E (n • t) - C.flow.E ((n+k) • t)
  calc
    _ = ‖A v‖ := rfl
    _ ≤ ‖A‖ * ‖v‖ := A.le_opNorm v
    _ ≤ q^n * ‖v‖ := mul_le_mul_of_nonneg_right
      (C.power_difference t q hq h1 spec n k) (norm_nonneg v)

/-- Quantitative convergence to the source's actual projection onto the whole
common fixed space. -/
theorem chamber_ground_decay (t : ℝ≥0) (ht : 0 < t) (q : ℝ) (hq : 0 ≤ q) (h1 : q ≤ 1)
    (words : ∀ z : Future L a →₀ ℂ,
      0 ≤ q*C.wordCorrelation 0 z - (2*q+1)*C.wordCorrelation t z +
        (q+2)*C.wordCorrelation (2 • t) z - C.wordCorrelation (3 • t) z)
    (n : ℕ) (v : C.GNS.H) :
    ‖C.flow.E (n • t) v - C.flow.orth v‖ ≤ q^n * ‖v‖ :=
  C.ground_decay_of_spectrum t ht q hq h1 (C.chamber_four_time_spectrum t q words) n v

/-- A finite-time heat step is injective even when zero lies in its continuous
spectrum. Strong continuity at zero and repeated halving suffice. -/
theorem heat_ker (t : ℝ≥0) : (C.flow.E t).ker = ⊥ := by
  apply (Submodule.eq_bot_iff _).mpr
  intro v hv
  change C.flow.E t v = 0 at hv
  have half (u : ℝ≥0) (h : C.flow.E (u+u) v = 0) : C.flow.E u v = 0 := by
    apply (inner_self_eq_zero (𝕜 := ℂ)).mp
    rw [C.flow.swing, ← ContinuousLinearMap.comp_apply, ← C.flow.time, h, inner_zero_right]
  let r : ℝ≥0 := 1/2
  have hr : r + r = 1 := by norm_num [r]
  have vanishes (n : ℕ) : C.flow.E (t*r^n) v = 0 := by
    induction n with
    | zero => simpa using hv
    | succ n ih =>
      apply half
      rwa [pow_succ, ← mul_assoc, ← mul_add, hr, mul_one]
  have times : Tendsto (fun n : ℕ => t*r^n) atTop (𝓝 0) := by
    simpa using (NNReal.tendsto_pow_atTop_nhds_zero_of_lt_one (show r < 1 by norm_num [r])).const_mul t
  have lim := ((C.flow.continuousE v).tendsto 0).comp times
  have zeroLim : Tendsto (fun n : ℕ => C.flow.E (t*r^n) v) atTop (𝓝 0) := by
    simpa only [vanishes] using (tendsto_const_nhds : Tendsto (fun _ : ℕ => (0 : C.GNS.H)) atTop (𝓝 0))
  simpa only [C.flow.eZero, ContinuousLinearMap.id_apply] using tendsto_nhds_unique lim zeroLim

theorem translated_dense (s : ℝ≥0) :
    DenseRange (fun z : Future L a →₀ ℂ => C.flow.E s (C.GNS.stems z)) := by
  have hd : DenseRange (C.flow.E s) := by
    change Dense (((C.flow.E s).range : Submodule ℂ C.GNS.H) : Set C.GNS.H)
    rw [Submodule.dense_iff_topologicalClosure_eq_top, Submodule.topologicalClosure_eq_top_iff,
        (C.flow.E s).orthogonal_range, C.flow.sym, C.heat_ker]
  exact hd.comp C.GNS.whole (C.flow.E s).continuous

private theorem pair_shift (s t : ℝ≥0) (v : C.GNS.H) :
    inner ℂ (C.flow.E s v) (C.flow.E t (C.flow.E s v)) =
      inner ℂ v (C.flow.E (s+s+t) v) := by
  have times : s+s+t = s+(t+s) := by ac_rfl
  rw [C.flow.swing, times, C.flow.time s (t+s), C.flow.time t s]
  rfl

/-- A fixed strictly positive separation can be chosen before testing the
actual four translated word correlators. -/
theorem shifted_chamber_spectrum (t delay : ℝ≥0) (q : ℝ)
    (words : ∀ z : Future L a →₀ ℂ,
      0 ≤ q*C.wordCorrelation delay z - (2*q+1)*C.wordCorrelation (delay+t) z +
        (q+2)*C.wordCorrelation (delay+2 • t) z - C.wordCorrelation (delay+3 • t) z) :
    ∀ x ∈ spectrum ℝ (C.flow.E t), x ≤ q ∨ x = 1 := by
  let s := delay/2
  have duplicate : s+s=delay := by simp [s]
  apply YMFourTime.dense_criterion (C.flow.E t) (C.heat_selfAdjoint t) q
    (fun z : Future L a →₀ ℂ => C.flow.E s (C.GNS.stems z)) (C.translated_dense s)
  intro z
  rw [C.stencil_vector]
  simp only [C.pair_shift, duplicate, add_zero]
  exact words z

/-- Arbitrary later real times retain the estimate after each completed step.
The ground projection and all time operators belong to the same native chamber. -/
theorem shifted_ground_decay (t delay : ℝ≥0) (ht : 0 < t) (q : ℝ) (hq : 0 ≤ q) (h1 : q ≤ 1)
    (words : ∀ z : Future L a →₀ ℂ,
      0 ≤ q*C.wordCorrelation delay z - (2*q+1)*C.wordCorrelation (delay+t) z +
        (q+2)*C.wordCorrelation (delay+2 • t) z - C.wordCorrelation (delay+3 • t) z)
    (n : ℕ) (remainder : ℝ≥0) (v : C.GNS.H) :
    ‖C.flow.E (remainder+n • t) v - C.flow.orth v‖ ≤ q^n * ‖v‖ := by
  have fixed := (C.flow.fixed (C.flow.orth v)).mp (C.flow.ground.starProjection_apply_mem v) remainder
  let y := C.flow.E (n • t) v - C.flow.orth v
  have translated : C.flow.E (remainder+n • t) v - C.flow.orth v = C.flow.E remainder y := by
    rw [C.flow.time, ContinuousLinearMap.comp_apply]
    simp only [y, map_sub, fixed]
  rw [translated]
  calc
    _ ≤ ‖C.flow.E remainder‖ * ‖y‖ := (C.flow.E remainder).le_opNorm y
    _ ≤ ‖y‖ := mul_le_of_le_one_left (norm_nonneg _) (C.flow.shrinks _)
    _ ≤ q^n * ‖v‖ := C.ground_decay_of_spectrum t ht q hq h1
      (C.shifted_chamber_spectrum t delay q words) n v

#print axioms shifted_ground_decay
#print axioms ground_decay_of_spectrum
#print axioms heat_ker
#print axioms translated_dense
#print axioms shifted_chamber_spectrum
#print axioms heat_nonneg
#print axioms power_difference
#print axioms chamber_ground_decay
#print axioms translated_stems
#print axioms wordCorrelation_eq_translate
#print axioms heat_pow
#print axioms heat_selfAdjoint
#print axioms stencil_form
#print axioms chamber_four_time_spectrum
end YM.OS.Chamber
