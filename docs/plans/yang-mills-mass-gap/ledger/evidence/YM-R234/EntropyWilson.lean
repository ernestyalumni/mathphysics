import StripCost
import Uniform

set_option autoImplicit false
set_option maxHeartbeats 1600000

noncomputable section
namespace YMR234
open YMR134 YM YMR168 Real Filter

variable {a b : ℝ}

theorem strict_ratio (ha : 0 < a) (hb : 0 < b)
    (h : 2*log a - log b ≤ 1/20) : 50*a^2 < 53*b := by
  have hr : 1/20 < log (53/50) :=
    lt_of_lt_of_le (by norm_num) (YMR134.log_bounds (z := 53/50) (by norm_num)).1
  have hc : log (a^2/b) < log (53/50) := by
    rw [Real.log_div (by positivity) hb.ne', Real.log_pow]
    push_cast
    exact lt_of_le_of_lt h hr
  have hlt := (Real.log_lt_log_iff (by positivity) (by positivity)).mp hc
  linarith only [(div_lt_iff₀ hb).mp hlt]

variable (G : Gauge) {t q : ℝ} {m N J : ℕ} {A C : ℕ → ℝ}

theorem wilson_strict (hm : 0 < m) (h : Chain Step t m q N J (kappa G t m) A C)
    (small : budget t m q N J C ≤ 1/20) :
    50 * wilson G t m (2*m) (2*m) (2*m) ^ 2 <
    53 * wilson G t (2*m) (2*m) (2*m) (2*m) := by
  have hp : 0 < 2*m := by omega
  exact strict_ratio (wilson_positive G t _ _ _ _ hm hp hp hp)
    (wilson_positive G t _ _ _ _ hp hp hp hp) ((strip_budget h).trans small)

theorem wilson_six (hm : 0 < m) (h : Chain Step t m q N J (kappa G t m) A C)
    (small : budget t m q N J C ≤ 1/20) :
    Six G t m :=
  ⟨h.pos.le, (wilson_strict G hm h small).le⟩

theorem residual_six (hm : 0 < m)
    (h : Chain ResidualStep t m q N J (kappa G t m) A C)
    (small : budget t m q N J C ≤ 1/20) :
    Six G t m :=
  wilson_six G hm (of_residual h) small

theorem later (hm : 512 ≤ m) (h : Chain Step t m q N J (kappa G t m) A C)
    (small : budget t m q N J C ≤ 1/20) :
    CubeTest G t (1200*m) ∧ StripTest G t (600*m) :=
  tests_of_six G hm (wilson_six G (by omega) h small)

/-- An abstract collection of numerical inequalities, without an
identification with any mutual information on the lattice. -/
def Witness (t : ℝ) (m : ℕ) : Prop :=
  0 < m ∧ ∃ q N J A C, Chain Step t m q N J (kappa G t m) A C ∧
    budget t m q N J C ≤ 1/20

theorem six_of_witness (h : Witness G t m) : Six G t m := by
  obtain ⟨hm,q,N,J,A,C,u,v⟩ := h
  exact wilson_six G hm u v

theorem frequent {ι : Type*} (l : Filter ι) (β : ι → ℝ) (M : ι → ℕ)
    (given : Often l β M (Witness G)) : Often l β M (Six G) := by
  obtain ⟨L,hL,occur⟩ := given
  exact ⟨L,hL,occur.mono fun _ h => six_of_witness G h⟩

#print axioms strict_ratio
#print axioms wilson_strict
#print axioms wilson_six
#print axioms residual_six
#print axioms later
#print axioms six_of_witness
#print axioms frequent

end YMR234
end
