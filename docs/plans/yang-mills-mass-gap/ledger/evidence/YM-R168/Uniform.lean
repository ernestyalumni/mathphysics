import NativePressure

set_option autoImplicit false
set_option maxHeartbeats 4000000

noncomputable section
namespace YMR168
open YMR134 YM Real Filter
open scoped Topology

variable (G : Gauge)

/-! The Six definition and its cost estimate are the pointwise argument
of YM-R157 RawRate, repeated to avoid importing the action calculus. -/

def Six (t : ℝ) (m : ℕ) : Prop :=
  0 ≤ t ∧ 50 * wilson G t m (2*m) (2*m) (2*m) ^ 2 ≤
    53 * wilson G t (2*m) (2*m) (2*m) (2*m)

def CubeTest (t : ℝ) (m : ℕ) : Prop :=
  0 ≤ t ∧ cubEx (logarithm G t) m ≤ 1/320

def StripTest (t : ℝ) (m : ℕ) : Prop :=
  0 ≤ t ∧ stripEx (logarithm G t) m ≤ 1/40

theorem six_cost {z : ℝ} {m : ℕ} (p : 0 < m) (h : Six G z m) :
    kappa G z m ≤ 99/1699 := by
  have pos := wilson_positive G z
  have aux {A B : ℝ} (a : 0 < A) (b : 0 < B) (r : 50*A^2 ≤ 53*B) :
      2 * log A - log B ≤ 99/1699 := by
    have ex : (53:ℝ)/50 ≤ exp (99/1699) := by
      apply le_trans _ (Real.sum_le_exp_of_nonneg (x := 99/1699) (by norm_num) 5)
      norm_num [Finset.sum_range_succ, Nat.factorial]
    have hr : A^2/B ≤ 53/50 := (div_le_iff₀ b).mpr (by linarith)
    have v := (Real.log_le_iff_le_exp (by positivity : 0 < A^2/B)).mpr (hr.trans ex)
    rw [Real.log_div (by positivity) b.ne', Real.log_pow] at v
    simpa using v
  have h2 : 0 < 2*m := by omega
  exact aux (pos _ _ _ _ p h2 h2 h2) (pos _ _ _ _ h2 h2 h2 h2) h.2

variable {t : ℝ} {m : ℕ}

theorem six_of_small (hb : 0 ≤ t) (hm : 512 ≤ m)
    (small : kappa G t m ≤ 1/20) : Six G t m := by
  have h := wilson_ratio_wide G hb hm le_rfl (by norm_num : (0:ℝ) < 1/20)
    (by norm_num) small
  have hp : 0 < m := by omega
  rw [div_self (by positivity : (m:ℝ) ≠ 0), Real.rpow_one] at h
  have den := wilson_positive G t (2*m) (2*m) (2*m) (2*m)
    (by omega) (by omega) (by omega) (by omega)
  have r := (div_le_iff₀ den).mp (sub_le_iff_le_add.mp h)
  exact ⟨hb, by linarith only [r,den]⟩

theorem six_of_cube (hm : 512 ≤ m) (test : CubeTest G t m) : Six G t m := by
  have hp : 0 < m := by omega
  apply six_of_small G test.1 hm
  linarith only [wilson_bridge G test.1 hp,(wilson_cube G test.1 hp).1,test.2]

theorem six_of_strip (hm : 512 ≤ m) (test : StripTest G t m) : Six G t m := by
  have hp : 0 < m := by omega
  apply six_of_small G test.1 hm
  linarith only [(wilson_strip G test.1 hp).1,test.2]

lemma power600 : (99/100:ℝ)^(600:ℕ) ≤ 1/400 := by
  rw [show (600:ℕ) = 100 * 6 by decide, pow_mul]
  exact (pow_le_pow_left₀ (by positivity) (show (99/100:ℝ)^100 ≤ 367/1000 by norm_num)
    6).trans (by norm_num)

theorem tests_of_six (hm : 512 ≤ m) (seed : Six G t m) :
    CubeTest G t (1200*m) ∧ StripTest G t (600*m) := by
  have p : 0 < m := by omega
  have nn := (YMR165.wilson_diagonal G seed.1 p le_rfl).1
  have h := wilson_growth_wide G seed.1 hm (show m ≤ 600*m by omega)
    ((six_cost G p seed).trans (by norm_num))
  have e : ((600*m : ℕ) : ℝ)/m = ((600:ℕ) : ℝ) := by push_cast; field_simp
  rw [e, Real.rpow_natCast] at h
  have cap : 1699/100 * kappa G t m ≤ 99/100 := by linarith [six_cost G p seed]
  have low := h.trans ((pow_le_pow_left₀ (by positivity) cap _).trans power600)
  have pt : 0 < 600*m := by omega
  refine ⟨⟨seed.1,?_⟩,⟨seed.1,?_⟩⟩
  · rw [show 1200*m = 2*(600*m) by omega]
    linarith only [low,(wilson_cube G seed.1 pt).2]
  · linarith only [low,(wilson_strip G seed.1 pt).2]

variable {ι : Type*} (l : Filter ι) (β : ι → ℝ) (M : ι → ℕ)

/-- Choose the multiplier before the frequency test. -/
def Often (test : ℝ → ℕ → Prop) :=
  ∃ L : ℕ, 0 < L ∧ ∃ᶠ i in l, test (β i) (L*M i)

theorem cube_iff (large : Tendsto M l atTop) :
    Often l β M (Six G) ↔ Often l β M (CubeTest G) := by
  constructor
  · rintro ⟨L,hl,h⟩
    refine ⟨1200*L,by positivity,(h.and_eventually (large.eventually
      (eventually_ge_atTop 512))).mono ?_⟩
    rintro i ⟨seed,hM⟩
    rw [Nat.mul_assoc]
    exact (tests_of_six G (hM.trans (Nat.le_mul_of_pos_left _ hl)) seed).1
  · rintro ⟨L,hl,h⟩
    refine ⟨L,hl,(h.and_eventually (large.eventually (eventually_ge_atTop 512))).mono ?_⟩
    rintro i ⟨test,hM⟩
    exact six_of_cube G (hM.trans (Nat.le_mul_of_pos_left _ hl)) test

theorem strip_iff (large : Tendsto M l atTop) :
    Often l β M (Six G) ↔ Often l β M (StripTest G) := by
  constructor
  · rintro ⟨L,hl,h⟩
    refine ⟨600*L,by positivity,(h.and_eventually (large.eventually
      (eventually_ge_atTop 512))).mono ?_⟩
    rintro i ⟨seed,hM⟩
    rw [Nat.mul_assoc]
    exact (tests_of_six G (hM.trans (Nat.le_mul_of_pos_left _ hl)) seed).2
  · rintro ⟨L,hl,h⟩
    refine ⟨L,hl,(h.and_eventually (large.eventually (eventually_ge_atTop 512))).mono ?_⟩
    rintro i ⟨test,hM⟩
    exact six_of_strip G (hM.trans (Nat.le_mul_of_pos_left _ hl)) test


/-- At the relaxed cube threshold only two neighboring scales are needed. -/
def WideCube (t : ℝ) (m : ℕ) : Prop :=
  0 ≤ t ∧ cubEx (logarithm G t) m ≤ 1/256

def WideStrip (t : ℝ) (m : ℕ) : Prop :=
  0 ≤ t ∧ stripEx (logarithm G t) m ≤ 1/34

theorem either_scale (hm : 0 < m) (test : WideCube G t m) :
    kappa G t m ≤ 1/17 ∨ kappa G t (2*m) ≤ 1/17 := by
  have h1 := wilson_bridge G test.1 hm
  have h2 := wilson_bridge G test.1 (show 0 < 2*m by omega)
  have h3 := (wilson_cube G test.1 (show 0 < 2*m by omega)).1
  by_contra! bad
  linarith only [h1, h2, h3, bad.1, bad.2, test.2]

theorem enlarge {n : ℕ} (hb : 0 ≤ t) (hm : 512 ≤ m) (hn : 100*m ≤ n)
    (good : kappa G t m ≤ 1/17) : Six G t n := by
  have mp : 0 < m := by omega
  have h := wilson_ratio_wide G hb hm (show m ≤ n by omega)
    (show (0:ℝ) < 1/17 by norm_num) le_rfl good
  rw [show (1699/100 * (1/17) : ℝ) = 1699/1700 by norm_num] at h
  have ep : ((100:ℕ):ℝ) ≤ (n:ℝ)/m :=
    (le_div_iff₀ (by positivity)).mpr (by exact_mod_cast hn)
  have hp := Real.rpow_le_rpow_of_exponent_ge (show (0:ℝ) < 1699/1700 by norm_num)
    (by norm_num) ep
  rw [Real.rpow_natCast] at hp
  have small : (425/6796:ℝ) * (1699/1700)^((n:ℝ)/m) ≤ 3/50 :=
    (mul_le_mul_of_nonneg_left hp (by norm_num : (0:ℝ) ≤ 425/6796)).trans (by norm_num)
  have den := wilson_positive G t (2*n) (2*n) (2*n) (2*n)
    (by omega) (by omega) (by omega) (by omega)
  have r := (div_le_iff₀ den).mp (sub_le_iff_le_add.mp (h.trans small))
  exact ⟨hb, by linarith only [r,den]⟩

theorem wide_cube_six (hm : 512 ≤ m) (test : WideCube G t m) :
    Six G t (200*m) := by
  rcases either_scale G (by omega) test with h|h
  · exact enlarge G test.1 hm (by omega) h
  · exact enlarge G test.1 (by omega : 512 ≤ 2*m) (by omega) h

theorem wide_strip_six (hm : 512 ≤ m) (test : WideStrip G t m) :
    Six G t (200*m) := by
  have h := (wilson_strip G test.1 (by omega : 0 < m)).1
  apply enlarge G test.1 hm (by omega)
  linarith only [h, test.2]

theorem wide_cube_iff (large : Tendsto M l atTop) :
    Often l β M (Six G) ↔ Often l β M (WideCube G) := by
  constructor
  · intro h
    obtain ⟨L,hL,h⟩ := (cube_iff G l β M large).mp h
    exact ⟨L,hL,h.mono (fun _ q => ⟨q.1,q.2.trans (by norm_num)⟩)⟩
  · rintro ⟨L,hl,h⟩
    refine ⟨200*L,by positivity,(h.and_eventually (large.eventually
      (eventually_ge_atTop 512))).mono ?_⟩
    rintro i ⟨test,hM⟩
    rw [Nat.mul_assoc]
    exact wide_cube_six G (hM.trans (Nat.le_mul_of_pos_left _ hl)) test

theorem wide_strip_iff (large : Tendsto M l atTop) :
    Often l β M (Six G) ↔ Often l β M (WideStrip G) := by
  constructor
  · intro h
    obtain ⟨L,hL,h⟩ := (strip_iff G l β M large).mp h
    exact ⟨L,hL,h.mono (fun _ q => ⟨q.1,q.2.trans (by norm_num)⟩)⟩
  · rintro ⟨L,hl,h⟩
    refine ⟨200*L,by positivity,(h.and_eventually (large.eventually
      (eventually_ge_atTop 512))).mono ?_⟩
    rintro i ⟨test,hM⟩
    rw [Nat.mul_assoc]
    exact wide_strip_six G (hM.trans (Nat.le_mul_of_pos_left _ hl)) test

#print axioms either_scale
#print axioms enlarge
#print axioms wide_cube_six
#print axioms wide_strip_six
#print axioms wide_cube_iff
#print axioms wide_strip_iff
#print axioms six_cost
#print axioms six_of_small
#print axioms six_of_cube
#print axioms six_of_strip
#print axioms power600
#print axioms tests_of_six
#print axioms cube_iff
#print axioms strip_iff

end YMR168
end
