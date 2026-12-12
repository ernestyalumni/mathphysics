import Uniform
import RawRate

set_option autoImplicit false
set_option maxHeartbeats 2400000

noncomputable section
namespace YMR170
open YMR134 YMR168 YM Real Filter
open scoped Topology

variable (G : Gauge) {t : ℝ} {m : ℕ}

def logCube (t : ℝ) (m : ℕ) := log (wilson G t m m m m)

def jump (t : ℝ) (m : ℕ) := 16 * logCube G t m - logCube G t (2*m)

def Cubes (t : ℝ) (m : ℕ) : Prop :=
  0 ≤ t ∧ 50 * wilson G t m m m m ^ 16 ≤
    53 * wilson G t (2*m) (2*m) (2*m) (2*m)

theorem six_bridge : YMR157.Six G = YMR168.Six G := rfl

theorem jump_eq (t : ℝ) (m : ℕ) :
    jump G t m = 16 * cubEx (logarithm G t) m - cubEx (logarithm G t) (2*m) := by
  unfold jump logCube cubEx excess sites logarithm logBox
  push_cast
  ring

theorem jump_compare (hb : 0 ≤ t) (hp : 0 < m) :
    kappa G t m ≤ jump G t m ∧
    jump G t m ≤ 16 * cubEx (logarithm G t) m ∧
    cubEx (logarithm G t) m ≤ jump G t m := by
  have h := wilson_bridge G hb hp
  obtain ⟨lo,hi⟩ := wilson_cube G hb hp
  rw [jump_eq]
  refine ⟨by linarith only [h],by linarith only [lo],?_⟩
  linarith only [h,hi]

theorem ratio_order (hb : 0 ≤ t) (hp : 0 < m) :
    wilson G t m (2*m) (2*m) (2*m) ^ 2 ≤ wilson G t m m m m ^ 16 := by
  have p := wilson_positive G t
  have ha := p m (2*m) (2*m) (2*m) hp (by omega) (by omega) (by omega)
  have hb' := p m m m m hp hp hp hp
  have h := (jump_compare G hb hp).1
  unfold jump logCube kappa at h
  apply (Real.log_le_log_iff (by positivity) (by positivity)).mp
  rw [Real.log_pow, Real.log_pow]
  push_cast
  linarith only [h]

/-- The finite two-cube ratio implies Six at the same width. -/
theorem six_of_cubes (hp : 0 < m) (test : Cubes G t m) : YMR168.Six G t m := by
  exact ⟨test.1,(mul_le_mul_of_nonneg_left (ratio_order G test.1 hp)
    (by norm_num : (0:ℝ) ≤ 50)).trans test.2⟩

theorem cubes_of_jump (hb : 0 ≤ t) (hp : 0 < m) (small : jump G t m ≤ 1/20) :
    Cubes G t m := by
  have p := wilson_positive G t
  have ha := p m m m m hp hp hp hp
  have hd := p (2*m) (2*m) (2*m) (2*m) (by omega) (by omega) (by omega) (by omega)
  have bound : exp (1/20) ≤ (53:ℝ)/50 := by
    have h := Real.add_one_le_exp (-(1/20:ℝ))
    rw [Real.exp_neg] at h
    have z := (le_inv_comm₀ (by norm_num : (0:ℝ) < -(1/20:ℝ)+1) (exp_pos _)).mp h
    exact z.trans (by norm_num)
  have h : log (wilson G t m m m m ^ 16) ≤
      1/20 + log (wilson G t (2*m) (2*m) (2*m) (2*m)) := by
    rw [Real.log_pow]
    push_cast
    unfold jump logCube at small
    linarith
  rw [Real.log_le_iff_le_exp (by positivity), Real.exp_add, Real.exp_log hd] at h
  have z := h.trans (mul_le_mul_of_nonneg_right bound hd.le)
  exact ⟨hb, by linarith only [z]⟩

theorem jump_of_six (hm : 512 ≤ m) (seed : YMR168.Six G t m) :
    jump G t (1200*m) ≤ 1/20 := by
  have h := (tests_of_six G hm seed).1.2
  have z := (jump_compare G seed.1 (show 0 < 1200*m by omega)).2.1
  linarith only [h,z]

theorem cubes_of_six (hm : 512 ≤ m) (seed : YMR168.Six G t m) :
    Cubes G t (1200*m) :=
  cubes_of_jump G seed.1 (by omega) (jump_of_six G hm seed)

#print axioms six_bridge
#print axioms jump_eq
#print axioms jump_compare
#print axioms ratio_order
#print axioms six_of_cubes
#print axioms cubes_of_jump
#print axioms jump_of_six
#print axioms cubes_of_six

end YMR170
end
