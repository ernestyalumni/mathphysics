import Stokes
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

set_option autoImplicit false
noncomputable section
namespace YM.Independent.WilsonStrips

/-- The SU(2) Fricke identity implies that a triple of small traces has
commutator chord at least one. The polynomial identity is independently checked. -/
theorem small_trace_commutator (x y z a h : ℝ)
    (fricke : a=2*(x^2+y^2+z^2-2*x*y*z)-1)
    (chord : h^2=2*(1-a)) (hn : 0≤h)
    (hx : |x|≤1/3) (hy : |y|≤1/3) (hz : |z|≤1/3) : 1≤h := by
  have square (s : ℝ) (hs : |s|≤1/3) : s^2≤1/9 := by
    have p := pow_le_pow_left₀ (abs_nonneg s) hs 2
    norm_num [sq_abs] at p ⊢
    linarith
  have xyz : |x*y*z| ≤ (1/3:ℝ)*(1/3)*(1/3) := by
    rw [abs_mul,abs_mul]
    exact mul_le_mul (mul_le_mul hx hy (abs_nonneg _) (by norm_num)) hz (abs_nonneg _) (by norm_num)
  have lo := (abs_le.mp xyz).1
  by_contra! bad
  nlinarith [square x hx,square y hy,square z hz,mul_pos (sub_pos.mpr bad) (by linarith : 0<1+h)]

/-- Pointwise entropy inequality integrated under the normalized reference law. -/
theorem boltzmann_entropy (rho Z v : ℝ) (positive : 0<rho) (zpos : 0<Z)
    (boltzmann : rho=Real.exp (-v)/Z) : rho*v≤-rho*Real.log Z+(1-rho) := by
  have loglaw : Real.log rho = -v-Real.log Z := by
    rw [boltzmann,Real.log_div (Real.exp_pos _).ne' zpos.ne',Real.log_exp]
  have hl := Real.log_le_sub_one_of_pos (inv_pos.mpr positive)
  rw [Real.log_inv] at hl
  have scaled := mul_le_mul_of_nonneg_left hl positive.le
  rw [mul_sub,mul_inv_cancel₀ positive.ne',mul_one,loglaw] at scaled
  linarith

/-- Taking expectations of the three rounded center-odd correlations and
the strip errors leaves one identifiable binary witness. -/
theorem growth_obstruction (P x y z A : ℝ) (pp : 0<P)
    (summed : 1-16*A≤x+y+z) (small : A≤1/64)
    (ux : P≤1-x^2/2) (uy : P≤1-y^2/2) (uz : P≤1-z^2/2) :
    P≤31/32 ∧ (1/45:ℝ)< -Real.log P := by
  have single (r : ℝ) (hr : 1/4≤r) (hp : P≤1-r^2/2) : P≤31/32 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hr) (by linarith : 0≤r+1/4)]
  have big : 1/4≤x ∨ 1/4≤y ∨ 1/4≤z := by by_contra! h; linarith [h.1,h.2.1,h.2.2]
  have bound : P≤31/32 := big.elim (fun hx => single x hx ux)
    (fun h => h.elim (fun hy => single y hy uy) (fun hz => single z hz uz))
  exact ⟨bound,by linarith [Real.log_le_sub_one_of_pos pp]⟩

#print axioms small_trace_commutator
#print axioms boltzmann_entropy
#print axioms growth_obstruction
end YM.Independent.WilsonStrips
end
