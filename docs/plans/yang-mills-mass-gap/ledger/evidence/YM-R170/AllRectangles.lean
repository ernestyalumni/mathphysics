import OnlyCubes

set_option autoImplicit false
set_option maxHeartbeats 3000000

noncomputable section
namespace YMR170
open YMR134 YMR168 YM Real Filter
open scoped Topology

variable (G : Gauge) {t : ℝ} {m n U a b c d : ℕ}

/-- Excess over a specified finite pressure. -/
def refEx (g : BoxLog) (p : ℝ) (a b c d : ℕ) :=
  sites a b c d * (pressure g a b c d - p)

lemma over_eq (g : BoxLog) (p : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    refEx g p a b c d = g a b c d - sites a b c d * p := by
  have pos : 0 < sites a b c d := by unfold sites; positivity
  unfold refEx pressure
  rw [mul_sub, mul_div_cancel₀ _ pos.ne']

theorem ref_nonneg (ht : 0 ≤ t) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (au : a ≤ U) (bu : b ≤ U) (cu : c ≤ U) (du : d ≤ U) :
    0 ≤ refEx (logarithm G t) (cube (logarithm G t) U) a b c d := by
  have h := rect_anti (wilson_symmetry G t).logBox (wilson_axes G ht) ha hb hc hd au bu cu du
  exact mul_nonneg (by unfold sites; positivity) (sub_nonneg.mpr h)

theorem ref_nonpos (ht : 0 ≤ t) (hu : 0 < U) (au : U ≤ a) (bu : U ≤ b)
    (cu : U ≤ c) (du : U ≤ d) :
    refEx (logarithm G t) (cube (logarithm G t) U) a b c d ≤ 0 := by
  have h := rect_anti (wilson_symmetry G t).logBox (wilson_axes G ht) hu hu hu hu au bu cu du
  exact mul_nonpos_of_nonneg_of_nonpos (by unfold sites; positivity) (sub_nonpos.mpr h)

/-- There is no sign or size restriction relative to the reference p. -/
theorem ref_scale (ht : 0 ≤ t) (p : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (an : a ≤ n) :
    (a:ℝ) * refEx (logarithm G t) p n b c d ≤
      (n:ℝ) * refEx (logarithm G t) p a b c d := by
  have h := axis_le (wilson_axes G ht) ha an hb hc hd
  unfold refEx sites
  rw [← mul_assoc (a:ℝ) (n * b * c * d : ℝ), ← mul_assoc (n:ℝ) (a * b * c * d : ℝ)]
  have v : (a:ℝ) * (n * b * c * d : ℝ) = n * (a * b * c * d : ℝ) := by ring
  rw [v]
  exact mul_le_mul_of_nonneg_left (sub_le_sub_right h _) (by positivity)

def Tail (t : ℝ) (m : ℕ) : Prop :=
  0 ≤ t ∧ ∀ n : ℕ, m ≤ n → ∀ a b c d : ℕ,
    2*n ≤ a → 2*n ≤ b → 2*n ≤ c → 2*n ≤ d →
    0 ≤ ((2*n:ℕ):ℝ)^4 * (pressure (logarithm G t) a b c d - bulk (logarithm G t)) ∧
    ((2*n:ℕ):ℝ)^4 * (pressure (logarithm G t) a b c d - bulk (logarithm G t)) ≤
      (1/400:ℝ) ^ ((n:ℝ)/m)

lemma sites_cube (m : ℕ) : sites m m m m = (m:ℝ)^4 := by
  unfold sites
  ring

theorem rate (hm : 512 ≤ m) (seed : YMR168.Six G t m) (hn : m ≤ n) :
    1699/100 * kappa G t n ≤ (1/400:ℝ) ^ ((n:ℝ)/(600*m:ℕ)) := by
  have mp : 0 < m := by omega
  have pos := (YMR165.wilson_diagonal G seed.1 mp le_rfl).1
  have p := six_cost G mp seed
  have h := wilson_growth_wide G seed.1 hm hn (p.trans (by norm_num))
  have e : (n:ℝ)/m = ((600:ℕ):ℝ) * ((n:ℝ)/(600*m:ℕ)) := by
    push_cast
    field_simp
  have h1 : 1699/100 * kappa G t m ≤ 99/100 := by linarith only [p]
  refine le_trans h ?_
  refine le_trans (Real.rpow_le_rpow (by positivity) h1 (by positivity : (0:ℝ) ≤ n/m)) ?_
  rw [e, Real.rpow_mul (by norm_num : (0:ℝ) ≤ 99/100), Real.rpow_natCast]
  exact Real.rpow_le_rpow (by positivity) power600 (by positivity)

theorem tail_of_six (hm : 512 ≤ m) (seed : YMR168.Six G t m) :
    Tail G t (600*m) := by
  refine ⟨seed.1, ?_⟩
  intro n hn a b c d ha hb hc hd
  have hp : 0 < 2*n := by omega
  have sy : Symmetry (logarithm G t) := (wilson_symmetry G t).logBox
  have ax := wilson_axes G seed.1
  have top := rect_anti sy ax hp hp hp hp ha hb hc hd
  have low := bulk_le sy ax (hp.trans_le ha) (hp.trans_le hb) (hp.trans_le hc) (hp.trans_le hd)
  refine ⟨mul_nonneg (by positivity) (sub_nonneg.mpr low),?_⟩
  refine le_trans (mul_le_mul_of_nonneg_left (sub_le_sub_right top _) (by positivity)) ?_
  rw [← sites_cube, ← excess_eq _ hp hp hp hp]
  have h := (wilson_cube G seed.1 (show 0 < n by omega)).2
  have h1 := rate G hm seed (show m ≤ n by omega)
  have h2 := (YMR165.wilson_diagonal G seed.1 (show 0 < n by omega) le_rfl).1
  unfold cubEx at h
  linarith only [h,h1,h2]

theorem six_of_tail (hm : 512 ≤ m) (tail : Tail G t m) : YMR168.Six G t (2*m) := by
  have hp : 0 < 2*m := by omega
  have h := (tail.2 m le_rfl (2*m) (2*m) (2*m) (2*m) le_rfl le_rfl le_rfl le_rfl).2
  have mp : 0 < m := by omega
  rw [div_self (by positivity : (m:ℝ) ≠ 0), Real.rpow_one,
    ← sites_cube, ← excess_eq _ hp hp hp hp] at h
  exact six_of_cube G (by omega) ⟨tail.1,h.trans (by norm_num)⟩

theorem later_jump (hm : 512 ≤ m) (seed : YMR168.Six G t m) (hu : 1200*m ≤ U) :
    jump G t U ≤ 1/20 := by
  let v := U/2
  have mv : 600*m ≤ v := by unfold v; omega
  have vp : 0 < v := by omega
  have vv : 2*v ≤ U := by unfold v; omega
  have vu : U ≤ 2*v + 1 := by unfold v; omega
  have sy : Symmetry (logarithm G t) := (wilson_symmetry G t).logBox
  have ax := wilson_axes G seed.1
  have hp : 0 < 2*v := by omega
  have up : 0 < U := by omega
  have small := rate G hm seed (show m ≤ v by omega)
  have hx : (1:ℝ) ≤ (v:ℝ)/(600*m:ℕ) := by
    have mp : 0 < m := by omega
    rw [le_div_iff₀ (by positivity), one_mul]
    exact_mod_cast mv
  have h1 := Real.rpow_le_rpow_of_exponent_ge
    (by norm_num : (0:ℝ) < 1/400) (by norm_num) hx
  rw [Real.rpow_one] at h1
  have h2 := (wilson_cube G seed.1 vp).2
  have hv : cubEx (logarithm G t) (2*v) ≤ 1/440 := by linarith only [h2,small,h1]
  have cmp := cube_anti sy ax hp vv
  have low := bulk_le sy ax hp hp hp hp
  have bnd : (U:ℝ) ≤ (101/100:ℝ) * ((2*v:ℕ):ℝ) := by
    have ma : 100 * U ≤ 101 * (2*v) := by omega
    have rb : (100:ℝ) * U ≤ 101 * ((2*v:ℕ):ℝ) := by exact_mod_cast ma
    linarith only [rb]
  have v4 := pow_le_pow_left₀ (by positivity) bnd 4
  rw [mul_pow] at v4
  have c1 := mul_le_mul_of_nonneg_left (sub_le_sub_right cmp (bulk (logarithm G t)))
    (by positivity : (0:ℝ) ≤ (U:ℝ)^4)
  have c2 := mul_le_mul_of_nonneg_right v4 (sub_nonneg.mpr low)
  have c3 := (jump_compare G seed.1 up).2.1
  unfold cubEx at hv c3
  rw [excess_eq _ hp hp hp hp, sites_cube] at hv
  rw [excess_eq _ up up up up, sites_cube] at c3
  unfold cube at c1
  linarith only [c1,c2,c3,hv]

#print axioms over_eq
#print axioms ref_nonneg
#print axioms ref_nonpos
#print axioms ref_scale
#print axioms rate
#print axioms tail_of_six
#print axioms six_of_tail
#print axioms later_jump

end YMR170
end
