import BoundedStep
import TraceTail

/-! Remove the cutoff after the comparison, at a fixed three-lag
window. There is no prescribed relation between height and tolerance. -/
set_option autoImplicit false
set_option maxHeartbeats 3100000
noncomputable section
namespace YMR148
open Filter YM YMR134S YMR139 YMR142 YMR147
open scoped Topology BigOperators Classical

variable {Γ : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {m n : Γ → ℕ} {j : ℕ} {x y : ℝ}

def SmallTails (F : Filter Γ) (β : Γ → ℝ) (n : Γ → ℕ)
    (f : (r : Γ) → Test H (n r)) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ A : ℝ, ∃ ha : 0 < A, ∀ᶠ r in F, tail (β r) ha (f r) ≤ ε

def Bracket (F : Filter Γ) (β : Γ → ℝ) (n m : Γ → ℕ)
    (f : (r : Γ) → Test H (n r)) (j : ℕ) (x y : ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ᶠ r in F,
    increment (β r) (f r) (m r) j ≤ x + ε ∧
    y - ε ≤ increment (β r) (f r) (m r) (j+1)

theorem fit_at (scale : SeparatedScales F m n) (j : ℕ) :
    ∀ᶠ r in F, Fit (n r) (m r) j := by
  let a := 2*j+4
  filter_upwards [scale.1.eventually (eventually_ge_atTop 1),
    scale.2.eventually (eventually_ge_atTop (a:ℝ))] with r h g
  have pos : 0 < (m r : ℝ) := by exact_mod_cast (show 0 < m r by omega)
  have big : a*m r ≤ n r := by exact_mod_cast (le_div_iff₀ pos).mp g
  unfold a at big
  rw [Nat.add_mul,Nat.mul_assoc] at big
  exact ⟨by decide,by decide,by omega,by omega⟩

theorem perturb {N M : ℕ} {b A ε : ℝ} (f : Test H N)
    (ha : 0 < A) (hb : 0 ≤ b) (h₀ : Fit N M j) (h₁ : Fit N M (j+1))
    (h₂ : Fit N M (j+2)) (small : tail b ha f ≤ ε)
    (low : increment b f M j ≤ x + ε)
    (high : y - ε ≤ increment b f M (j+1))
    (step : increment b (cap ha f) M (j+1) ≤
      (99/100:ℝ)^2 * increment b (cap ha f) M j + 4*ε) :
    y ≤ (99/100:ℝ)^2*x + 10*ε := by
  have a := abs_le.mp ((haar_cut f hb ha (fit_lag h₀)).trans small)
  have c := abs_le.mp ((haar_cut f hb ha (fit_lag h₁)).trans small)
  have d := abs_le.mp ((haar_cut f hb ha (fit_lag h₂)).trans small)
  unfold increment at low high step
  linarith only [a.1,a.2,c.2,d.1,low,high,step]

theorem remove_cut (scale : SeparatedScales F m n) (seed : RawSeed F H β m)
    (f : (r : Γ) → Test H (n r)) (ui : SmallTails F β n f)
    (window : Bracket F β n m f j x y) : y ≤ (99/100:ℝ)^2 * x := by
  by_contra! bad
  let ε := (y-(99/100:ℝ)^2*x)/11
  have hp : 0 < ε := div_pos (sub_pos.mpr bad) (by norm_num)
  obtain ⟨A,ha,small⟩ := ui ε hp
  have decay := vanishing_tail (q := 99/100) (by norm_num) (by norm_num) scale
  have tiny := decay.eventually (gt_mem_nhds (show 0 < ε^2/(A^2*A^2) by positivity))
  obtain ⟨r,⟨hb,sc⟩,⟨hm,hn⟩,h₀,h₁,h₂,t,u,⟨lo,hi⟩⟩ :=
    ((seed_of_raw scale.1 seed).and_eventually
      ((eventual_room scale 512).and ((fit_at scale j).and
        ((fit_at scale (j+1)).and ((fit_at scale (j+2)).and
          (tiny.and (small.and (window ε hp)))))))).exists
  have margin := YMR134.wilson_graph_margin_wide H hb hm hn
    (by norm_num) (by norm_num) sc
  rw [show (1699/100:ℝ)*(99/1699) = 99/100 by norm_num] at margin
  have step := bounded_step (f r) ha hb hp h₀ h₁ h₂ margin t.le
  have win := perturb (f r) ha hb h₀ h₁ h₂ u lo hi step
  unfold ε at win
  linarith only [win,bad]

#print axioms fit_at
#print axioms perturb
#print axioms remove_cut
end YMR148
end
