import HigherTail
import MeanTail

/-! The clipped zero-lag loss and approximation by bounded continuous
marks are equivalent for the long-period laws. -/
set_option autoImplicit false
set_option maxHeartbeats 2600000
noncomputable section
namespace YMR148
open Filter YM YMR134S YMR139 YMR147
open scoped Topology Classical

variable {A : ℝ}

theorem residual_loss (ha : 0 < A) (x : ℂ) : ‖x-clip A x‖^2 ≤ loss A x := by
  have lo := scale_range ha x
  have eq : x-clip A x = ((1 - scale A x : ℝ) : ℂ) * x := by
    simp only [clip,Complex.ofReal_sub,Complex.ofReal_one]
    ring
  rw [eq,norm_mul,Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (sub_nonneg.mpr lo.2),
    loss, clip_norm ha, ← radius ha x]
  have p : 0 ≤ scale A x * (1-scale A x) :=
    mul_nonneg lo.1 (sub_nonneg.mpr lo.2)
  linarith only [mul_nonneg p (sq_nonneg ‖x‖)]

variable {Γ : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n : Γ → ℕ} {f : (r : Γ) → Test H (n r)}

theorem approx_iff_small (hb : ∀ᶠ r in F, 0 ≤ β r) (hn : ∀ᶠ r in F, 0 < n r) :
    Approximable F β n f ↔ SmallTails F β n f := by
  refine ⟨small_of_approx hb hn,?_⟩
  intro ok ε he
  obtain ⟨A,ha,good⟩ := ok ε he
  refine ⟨A,ha,?_⟩
  filter_upwards [hb,hn,good] with r b k q
  refine ⟨cap ha (f r),cap_bound ha (f r),?_⟩
  have w := tail_compare (u := -1) (v := -1) b k ha
    (f r) (residual (f r) (cap ha (f r))) (by
      intro x
      rw [neg_one_mul,neg_one_mul,neg_le_neg_iff]
      exact residual_loss ha ((f r).f x))
  linarith only [w,q]

theorem small_of_limits {B : ℝ}
    (upper : ∀ e : ℝ, 0 < e → ∀ᶠ r in F, atLag (β r) (f r) 0 ≤ B+e)
    (lower : ∀ e : ℝ, 0 < e → ∃ A : ℝ, ∃ ha : 0 < A, ∀ᶠ r in F,
      B-e ≤ atLag (β r) (cap ha (f r)) 0) : SmallTails F β n f := by
  intro ε he
  obtain ⟨A,ha,good⟩ := lower (ε/2) (by positivity)
  refine ⟨A,ha,?_⟩
  filter_upwards [upper (ε/2) (by positivity),good] with r p q
  unfold tail
  linarith only [p,q]

#print axioms residual_loss
#print axioms approx_iff_small
#print axioms small_of_limits
end YMR148
end
