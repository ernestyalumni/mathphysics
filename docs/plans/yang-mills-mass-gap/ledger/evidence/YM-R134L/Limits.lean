import Raw

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR134
open Real Finset Set Filter
open scoped Topology

/-! Fixed-regulator transfer approximation. Dimension and normalization
may depend on the quadrature order. A single sequence supplies all lengths
on one fixed transverse box. -/

def MomentLimit (f : ℕ → ℝ) : Prop :=
  ∃ (d : ℕ → ℕ) (w : (j : ℕ) → Fin (d j) → ℝ),
    (∀ j i, 0 ≤ w j i) ∧
      ∀ k : ℕ, 0 < k → Tendsto (fun j => moment (w j) k) atTop (𝓝 (exp (f k)))

def AxisMoments (g : BoxLog) : Prop :=
  ∀ b c d : ℕ, 0 < b → 0 < c → 0 < d → MomentLimit (axis g b c d)

variable {f : ℕ → ℝ} {g : BoxLog}

/-- Strict slack in the mixed-box bound permits passage from approximating
spectra to the limiting costs. The power of the limiting cost is continuous
even at zero. -/
theorem rules_of_limits {B : Budget} {G : ℕ → ℕ → ℝ}
    (ev : ∀ᶠ j in atTop, Rules B (G j))
    (lim : ∀ k, 0 < k → Tendsto (fun j => G j k) atTop (𝓝 (f k))) : Rules B f := by
  have C : ∀ m, 0 < m → Tendsto (fun j => cost (G j) m) atTop (𝓝 (cost f m)) := by
    intro m hm
    exact ((lim m hm).const_mul 2).sub (lim (2*m) (by omega))
  have D : ∀ m, 0 < m → Tendsto (fun j => dilation (G j) m) atTop (𝓝 (dilation f m)) := by
    intro m hm
    exact ((lim (2*m) (by omega)).const_mul _).sub (lim (2*(m+1)) (by omega))
  constructor
  · intro m hm
    exact ge_of_tendsto (C m hm) (ev.mono fun _ h => h.nn m hm)
  · intro m hm
    exact ge_of_tendsto (D m hm) (ev.mono fun _ h => h.grow m hm)
  · intro m hm small
    refine le_of_tendsto_of_tendsto (D m hm) ((C m hm).const_mul _) ?_
    filter_upwards [ev, (C m hm).eventually (gt_mem_nhds small)] with j hj sm
    exact hj.entropy m hm sm
  · intro m hm small
    have hpow := (C m hm).rpow_const (p:=1+1/(m:ℝ)) (.inr (by positivity))
    refine le_of_tendsto_of_tendsto (C (m+1) (by omega)) (hpow.mul_const _) ?_
    filter_upwards [ev, (C m hm).eventually (gt_mem_nhds small)] with j hj sm
    exact hj.contract m hm sm

theorem MomentLimit.rules (M : MomentLimit f) (B : Budget) : Rules B f := by
  obtain ⟨d,w,nn,lim⟩ := M
  have pos := (lim 1 (by decide)).eventually (lt_mem_nhds (Real.exp_pos _))
  refine rules_of_limits (G:=fun j => raw (w j)) ?_ ?_
  · filter_upwards [pos] with j hj
    apply raw_rules B (nn j)
    by_contra! hbad
    change 0 < moment (w j) 1 at hj
    unfold moment at hj
    exact (not_le.mpr hj) (sum_nonpos fun i _ => by simpa using hbad i)
  · intro k hk
    simpa only [Real.log_exp,raw] using (lim k hk).log (Real.exp_pos _).ne'

theorem AxisMoments.rules (M : AxisMoments g) (B : Budget) : AxisRules B g :=
  fun b c d hb hc hd => (M b c d hb hc hd).rules B

/-- One-unit growth from the rectangular moment hypothesis. -/
theorem rectangle_growth (B : Budget) (S : Symmetry g) (M : AxisMoments g)
    {m n : ℕ} (hm : B.start ≤ m) (hmn : m ≤ n) (seed : boxCost g m ≤ B.bound) :
    B.scale * boxCost g n ≤ (B.scale * boxCost g m) ^ ((n : ℝ) / m) :=
  growth_of_rules S (M.rules B) hm hmn seed

#print axioms MomentLimit.rules
#print axioms rectangle_growth

end YMR134
end
