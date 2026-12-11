import NativeMargin
import MixedBox

/-! A pressure sandwich for unrestricted native period N between 2m and 4m.
Both cube drops are proved by the R56 mixed path at their own scales. -/
set_option autoImplicit false
noncomputable section
namespace YMA07
open Filter
open scoped Topology

def PositiveBox (x : Box) : Prop := ∀ i, 0 < x i
def PressureAntitone (g : Box → ℝ) : Prop :=
  ∀ x y, PositiveBox x → x ≤ y → pressure g y ≤ pressure g x
def strip (m N : ℕ) : Box := fun i => if i = 0 then m else N

@[simp] theorem volume_strip (m N : ℕ) : volume (strip m N) = (m:ℝ)*(N:ℝ)^3 := by
  simp [volume,strip,Fin.prod_univ_succ]

private theorem strip_cost_eq (g : Box → ℝ) {m N : ℕ} (hm : 0 < m) (hN : 0 < N) :
    2*g (strip m N)-g (strip (2*m) N) =
      2*(m:ℝ)*(N:ℝ)^3*(pressure g (strip m N) - pressure g (strip (2*m) N)) := by
  have mp : (m:ℝ) ≠ 0 := by exact_mod_cast hm.ne'
  have np : (N:ℝ) ≠ 0 := by exact_mod_cast hN.ne'
  simp only [pressure,volume_strip,Nat.cast_mul,Nat.cast_ofNat]
  field_simp

/-- The two drops have been multiplied by the exact volumes, to eliminate all
division by variable side lengths from the sandwich. -/
theorem strip_from_drops (g : Box → ℝ) (anti : PressureAntitone g)
    {m N j : ℕ} (hm : 0 < m) (hn : 2*m ≤ N) (hN : N < 4*m)
    (d1 : 2*(m:ℝ)^4*(pressure g (cube m) - pressure g (cube (2*m))) ≤
      (5/8)*S*(z j/44^2))
    (d2 : 2*(2*(m:ℝ))^4*(pressure g (cube (2*m)) - pressure g (cube (4*m))) ≤
      (5/8)*S*((z j)^2/44^2)) :
    2*g (strip m N)-g (strip (2*m) N) < 3*z j/8 := by
  have cm : PositiveBox (cube m) := fun _ => hm
  have sm : PositiveBox (strip (2*m) N) := by
    intro i; simp only [strip]; split <;> omega
  have left : pressure g (strip m N) ≤ pressure g (cube m) := by
    apply anti _ _ cm
    intro i; simp only [strip,cube]; split <;> omega
  have right : pressure g (cube (4*m)) ≤ pressure g (strip (2*m) N) := by
    apply anti _ _ sm
    intro i; simp only [strip,cube]; split <;> omega
  have cc : pressure g (cube (4*m)) ≤ pressure g (cube m) := by
    apply anti _ _ cm; intro i; simp only [cube]; omega
  have boundN : (N:ℝ) ≤ 4*(m:ℝ) := by exact_mod_cast hN.le
  have fac : 2*(m:ℝ)*(N:ℝ)^3 ≤ 128*(m:ℝ)^4 := by
    have nb := pow_le_pow_left₀ (by positivity : 0 ≤ (N:ℝ)) boundN 3
    calc _ ≤ 2*(m:ℝ)*(4*(m:ℝ))^3 := mul_le_mul_of_nonneg_left nb (by positivity)
         _ = _ := by ring
  rw [strip_cost_eq g hm (by omega)]
  calc
    _ ≤ 2*(m:ℝ)*(N:ℝ)^3*(pressure g (cube m)-pressure g (cube (4*m))) :=
      mul_le_mul_of_nonneg_left (sub_le_sub left right) (by positivity)
    _ ≤ 128*(m:ℝ)^4*(pressure g (cube m)-pressure g (cube (4*m))) :=
      mul_le_mul_of_nonneg_right fac (sub_nonneg.mpr cc)
    _ ≤ 64*(5/8)*S*(z j/44^2) + 4*(5/8)*S*((z j)^2/44^2) := by
      linarith only [d1,d2]
    _ ≤ (64*(5/8)*15*(21/20:ℝ)^2*(17/16)/44^2)*z j := by
      have hz := z_pos j
      have hle := z_le_one j
      have hsq : (z j)^2 ≤ z j := by nlinarith [mul_nonneg hz.le (sub_nonneg.mpr hle)]
      have ss : 0 ≤ S := by norm_num [S,coeff]
      have a := mul_le_mul_of_nonneg_left hsq ss
      have b := mul_le_mul_of_nonneg_right constant_bound.1 hz.le
      nlinarith only [a,b]
    _ < _ := by
      have a := mul_lt_mul_of_pos_right constant_bound.2 (z_pos j)
      linarith only [a]

/-- A form taking exactly the two preceding-scale allowances and the original
directional seed/contraction estimates. The native side N is unrestricted within its bracket. -/
theorem strip_from_scales (g : Box → ℝ) (anti : PressureAntitone g)
    {r N j : ℕ} (hr : 0 < r) (hn : 2*(2*r) ≤ N) (hN : N < 4*(2*r))
    {e₁ e₂ : ℝ} (H₁ : ScaleCosts g r e₁) (H₂ : ScaleCosts g (2*r) e₂)
    (sq₁ : e₁^2 = z j/44^2) (sq₂ : e₂^2 = (z j)^2/44^2) :
    2*g (strip (2*r) N) - g (strip (2*(2*r)) N) < 3*z j/8 := by
  apply strip_from_drops g anti (by omega : 0 < 2*r) hn hN
  · have h := cube_drop g hr H₁
    rw [sq₁] at h
    simpa only [Nat.cast_mul,Nat.cast_ofNat,show 2*(2*r)=4*r by ring] using h
  · have h := cube_drop g (by omega : 0 < 2*r) H₂
    rw [sq₂] at h
    simpa only [Nat.cast_mul,Nat.cast_ofNat,show 4*(2*r)=2*(2*(2*r)) by ring] using h

/-- Convert a pressure defect to a collision ratio with strict room left for a
single common sampled quadrature. -/
theorem exp_room {p : ℝ} {j : ℕ} (h : p ≤ 3*z j/8) :
    Real.exp p - 1 ≤ 3*z j/5 := by
  have h1 := Real.add_one_le_exp (-p)
  rw [Real.exp_neg] at h1
  have hp := Real.exp_pos p
  have h2 : (1-p)*Real.exp p ≤ 1 := by
    apply (le_div_iff₀ hp).mp
    simpa only [one_div,sub_eq_add_neg,add_comm] using h1
  have h3 : Real.exp p*(1-3*z j/8) ≤ 1 := by
    nlinarith [mul_nonneg hp.le (sub_nonneg.mpr h)]
  have hz := z_pos j
  have hres := mul_nonneg hz.le (sub_nonneg.mpr (z_le_one j))
  have hge : 1 ≤ (1+3*z j/5)*(1-3*z j/8) := by nlinarith
  have hpos : 0 < 1-3*z j/8 := by linarith [z_le_one j]
  linarith [le_of_mul_le_mul_right (h3.trans hge) hpos]

theorem sample_ratio_eventually {δ : Type*} {f : Filter δ} {a b : δ → ℝ}
    {A B p : ℝ} {j : ℕ} (limit₁ : Tendsto a f (𝓝 A)) (limit₂ : Tendsto b f (𝓝 B))
    (posB : 0 < B) (ratio : A^2/B = Real.exp p) (h : p ≤ 3*z j/8) :
    ∀ᶠ q in f, 0 < b q ∧ (a q)^2/(b q) - 1 < 3*z j/4 := by
  have limits := ((limit₁.pow 2).div limit₂ posB.ne').sub_const 1
  have room : A^2/B-1 < 3*z j/4 := by rw [ratio]; linarith [exp_room h,z_pos j]
  filter_upwards [(tendsto_order.mp limit₂).1 0 posB, (tendsto_order.mp limits).2 _ room] with q hp hq
  exact ⟨hp,hq⟩

#print axioms strip_from_drops
#print axioms strip_from_scales
#print axioms exp_room
#print axioms sample_ratio_eventually
end YMA07
end
