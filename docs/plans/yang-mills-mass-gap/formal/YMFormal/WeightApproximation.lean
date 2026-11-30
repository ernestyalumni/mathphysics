import Mathlib

open MeasureTheory
open scoped BigOperators

namespace YMFormal

/-- A positive relative approximation of each local weight survives integration. -/
theorem integral_weight_sandwich {Ω ι : Type*} [MeasurableSpace Ω] [Fintype ι]
    (μ : Measure Ω) (w v : ι → Ω → ℝ) (c : ℝ) (hc : 0 ≤ c)
    (hw : ∀ i x, 0 ≤ w i x) (hl : ∀ i x, c*w i x ≤ v i x)
    (hu : ∀ i x, v i x ≤ w i x)
    (hW : Integrable (fun x => ∏ i, w i x) μ)
    (hV : Integrable (fun x => ∏ i, v i x) μ) :
    c^(Fintype.card ι) * (∫ x, (∏ i, w i x) ∂μ) ≤ (∫ x, (∏ i, v i x) ∂μ) ∧
    (∫ x, (∏ i, v i x) ∂μ) ≤ ∫ x, (∏ i, w i x) ∂μ := by
  refine ⟨?_, ?_⟩
  · rw [← integral_const_mul]
    refine integral_mono (hW.const_mul (c ^ Fintype.card ι)) hV fun x => ?_
    have hprod : c ^ Fintype.card ι * ∏ i, w i x = ∏ i, (c * w i x) := by
      rw [Finset.prod_mul_distrib, Finset.prod_const c, Finset.card_univ]
    rw [hprod]
    exact Finset.prod_le_prod₀ (fun i _ => mul_nonneg hc (hw i x)) (fun i _ => hl i x)
  · exact integral_mono hV hW fun x =>
      Finset.prod_le_prod₀ (fun i _ => le_trans (mul_nonneg hc (hw i x)) (hl i x))
        (fun i _ => hu i x)

/-- The signed log errors on a box of P plaquettes and its double enter with opposite signs. -/
theorem rectangular_log_sandwich (c zs vs zd vd : ℝ) (p : ℕ) (hc : 0 < c)
    (hs : 0 < zs) (hd : 0 < zd) (hsl : c^p * zs ≤ vs) (hsu : vs ≤ zs)
    (hdl : c^(2*p) * zd ≤ vd) (hdu : vd ≤ zd) :
    |(2*Real.log zs-Real.log zd)-(2*Real.log vs-Real.log vd)| ≤
      -((2*p : ℕ) : ℝ)*Real.log c := by
  have hvs : 0 < vs := lt_of_lt_of_le (mul_pos (pow_pos hc p) hs) hsl
  have hvd : 0 < vd := lt_of_lt_of_le (mul_pos (pow_pos hc (2 * p)) hd) hdl
  have hsl_log := Real.log_le_log (mul_pos (pow_pos hc p) hs) hsl
  have hsu_log := Real.log_le_log hvs hsu
  have hdl_log := Real.log_le_log (mul_pos (pow_pos hc (2 * p)) hd) hdl
  have hdu_log := Real.log_le_log hvd hdu
  rw [Real.log_mul (pow_ne_zero _ (ne_of_gt hc)) (ne_of_gt hs), Real.log_pow] at hsl_log
  rw [Real.log_mul (pow_ne_zero _ (ne_of_gt hc)) (ne_of_gt hd), Real.log_pow] at hdl_log
  push_cast at hsl_log hdl_log ⊢
  apply abs_le.mpr
  constructor <;> linarith

/-- Exponential tilting gives an explicit uniform remainder with no asymptotic constants. -/
theorem exponential_polynomial_tail (x : ℝ) (hx : 0 ≤ x) (k : ℕ) :
    Real.exp x - (∑ j ∈ Finset.range k, x^j/(j.factorial : ℝ)) ≤
      Real.exp (2*x)/(2:ℝ)^k := by
  let f (y : ℝ) (j : ℕ) := y^j / (j.factorial : ℝ)
  have series (y : ℝ) : Real.exp y = ∑' j, f y j := by
    rw [Real.exp_eq_exp_ℝ, NormedSpace.exp_eq_tsum_div]
  have sums (y : ℝ) : Summable (f y) := Real.summable_pow_div_factorial y
  have split (y : ℝ) := (sums y).sum_add_tsum_nat_add k
  have tail (j : ℕ) : (2:ℝ)^k * f x (j+k) ≤ f (2*x) (j+k) := by
    have hp : (2:ℝ)^k ≤ 2^(j+k) := by
      exact pow_le_pow_right₀ (by norm_num) (by omega)
    have hterm : 0 ≤ f x (j+k) := by dsimp [f]; positivity
    have h := mul_le_mul_of_nonneg_right hp hterm
    simpa [f, mul_pow, mul_div_assoc] using h
  have hs := ((summable_nat_add_iff k).2 (sums x)).mul_left ((2:ℝ)^k)
  have ht := ((summable_nat_add_iff k).2 (sums (2*x)))
  have bound := hs.tsum_le_tsum tail ht
  rw [tsum_mul_left] at bound
  have hpos : 0 ≤ ∑ j ∈ Finset.range k, f (2*x) j := by
    exact Finset.sum_nonneg (fun j _ => by dsimp [f]; positivity)
  rw [series x, series (2*x)]
  change (∑' j, f x j) - (∑ j ∈ Finset.range k, f x j) ≤ _
  apply (le_div_iff₀ (by positivity : (0:ℝ)<2^k)).mpr
  rw [← split x, ← split (2*x), add_sub_cancel_left, mul_comm]
  linarith

/-- Ordered excited-spectrum majorization with a separate lower bound on the leading eigenvalue. -/
theorem excited_trace_majorization (a b : ℕ → ℝ) (L top : ℝ) (hL : 0 < L)
    (ht : L ≤ top) (ha : Summable a) (hb : Summable b)
    (h0 : ∀ j, 0 ≤ a j) (hab : ∀ j, a j ≤ b j) :
    (∑' j, a j / top) ≤ (∑' j, b j) / L := by
  rw [tsum_div_const]
  have h1 := ha.tsum_le_tsum hab hb
  have h2 : 0 ≤ ∑' j, a j := tsum_nonneg h0
  exact (div_le_div_of_nonneg_left h2 hL ht).trans
    (div_le_div_of_nonneg_right h1 hL.le)


/-- Relative error of the degree k−1 Taylor polynomial on the whole positive interval [0,b].
The numerator is unshifted because the common plaquette normalization cancels in the ratio. -/
theorem relative_taylor_interval (x b : ℝ) (hx : 0 ≤ x) (hxb : x ≤ b) (k : ℕ) :
    (1-Real.exp b/(2:ℝ)^k)*Real.exp x ≤
      ∑ j ∈ Finset.range k, x^j/(j.factorial : ℝ) := by
  have he := exponential_polynomial_tail x hx k
  have hxexp : Real.exp (2*x) = Real.exp x * Real.exp x := by
    rw [two_mul, Real.exp_add]
  rw [hxexp] at he
  have hmul := mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr hxb) (Real.exp_pos x).le
  have hr := div_le_div_of_nonneg_right hmul (by positivity : (0:ℝ) ≤ 2^k)
  nlinarith [show Real.exp b / (2:ℝ)^k * Real.exp x = Real.exp b * Real.exp x / 2^k by ring]

/-- The explicit 4D tolerance that converts a finite polynomial cost to the widened F03 seed. -/
theorem certified_cost_of_polynomial (n : ℕ) (hn : 0 < n) (δ zs vs zd vd : ℝ)
    (hδ : 0 ≤ δ) (hhalf : δ ≤ 1/2) (htol : 69120*(n:ℝ)^4*δ ≤ 1)
    (hs : 0 < zs) (hd : 0 < zd)
    (hsl : (1-δ)^(48*n^4)*zs ≤ vs) (hsu : vs ≤ zs)
    (hdl : (1-δ)^(2*(48*n^4))*zd ≤ vd) (hdu : vd ≤ zd)
    (hfinite : 2*Real.log vs-Real.log vd ≤ 7/360) :
    2*Real.log zs-Real.log zd ≤ 1/45 := by
  have hc : 0 < 1-δ := by linarith
  have hlog := Real.log_le_sub_one_of_pos (inv_pos.mpr hc)
  rw [Real.log_inv] at hlog
  have hinter : (1-δ)⁻¹-1 ≤ 2*δ := by
    rw [sub_le_iff_le_add, ← one_div, div_le_iff₀ hc]
    nlinarith [mul_nonneg hδ (show 0 ≤ 1-2*δ by linarith)]
  have hr := rectangular_log_sandwich (1-δ) zs vs zd vd (48*n^4) hc hs hd hsl hsu hdl hdu
  have hb := (le_abs_self _).trans hr
  push_cast at hb
  have hN : (0:ℝ) ≤ 96*(n:ℝ)^4 := by positivity
  have h := mul_le_mul_of_nonneg_left (hlog.trans hinter) hN
  nlinarith only [hb, h, hfinite, htol]

end YMFormal
