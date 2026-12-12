import Spatial
import Realization

set_option autoImplicit false
set_option maxHeartbeats 1800000

noncomputable section
namespace YMR165
open YMR134 YM Real Filter
open scoped Topology

variable (G : Gauge) {β : ℝ} {m n h : ℕ}

/-- Actual periodic integrals, at an arbitrary common nonnegative coupling. -/
theorem wilson_rectangle (hb : 0 ≤ β) (hm : 0 < m) (hmn : m ≤ n) (hmh : m ≤ h) :
    let f := axis (logBox (wilson G β)) (2*n) (2*n) (2*n)
    0 ≤ cost f h ∧ cost f h ≤ stretch m n ^ 3 * kappa G β m :=
  YMR165.rectangle (wilson_symmetry G β).logBox
    ((wilson_transfers G hb).moments (wilson_positive G β)) hm hmn hmh

theorem wilson_diagonal (hb : 0 ≤ β) (hm : 0 < m) (hmn : m ≤ n) :
    0 ≤ kappa G β n ∧ kappa G β n ≤ (2 * (n:ℝ) / m - 1)^3 * kappa G β m :=
  wilson_rectangle G hb hm hmn hmn

/-- Normalize by the actual count of transverse sites. -/
def volume (n : ℕ) : ℝ := (2 * (n:ℝ)) ^ 3

def density (G : Gauge) (β : ℝ) (n : ℕ) := kappa G β n / volume n

theorem density_le (hb : 0 ≤ β) (hm : 0 < m) (hmn : m ≤ n) :
    0 ≤ density G β n ∧ density G β n ≤ 8 * density G β m := by
  have hn := hm.trans_le hmn
  obtain ⟨lo,hi⟩ := wilson_diagonal G hb hm hmn
  have kn := (wilson_diagonal G hb hm le_rfl).1
  have pos : 0 ≤ 2 * (n:ℝ) / m - 1 := zero_le_one.trans (stretch_ge hm hmn)
  unfold density volume
  refine ⟨div_nonneg lo (by positivity), ?_⟩
  have u : kappa G β n ≤ (2 * (n:ℝ) / m)^3 * kappa G β m :=
    hi.trans (mul_le_mul_of_nonneg_right
      (pow_le_pow_left₀ pos (sub_le_self _ zero_le_one) 3) kn)
  apply (div_le_div_of_nonneg_right u (show 0 ≤ (2 * (n:ℝ)) ^ 3 by positivity)).trans_eq
  field_simp
  ring

/-- The source side may depend on the coupling and index. No rate or
ordering on the index set is needed beyond eventual size conditions. -/
theorem density_limit {ι : Type*} {l : Filter ι} {t : ι → ℝ} {a b : ι → ℕ}
    (ev : ∀ᶠ i in l, 0 ≤ t i ∧ 0 < a i ∧ a i ≤ b i)
    (lim : Tendsto (fun i => density G (t i) (a i)) l (𝓝 0)) :
    Tendsto (fun i => density G (t i) (b i)) l (𝓝 0) := by
  have bd := ev.mono (fun i h => density_le G h.1 h.2.1 h.2.2)
  have top : Tendsto (fun i => 8 * density G (t i) (a i)) l (𝓝 0) := by
    simpa only [mul_zero] using lim.const_mul 8
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds top
    (bd.mono fun _ h => h.1) (bd.mono fun _ h => h.2)

#print axioms wilson_rectangle
#print axioms wilson_diagonal
#print axioms density_le
#print axioms density_limit

end YMR165
end
