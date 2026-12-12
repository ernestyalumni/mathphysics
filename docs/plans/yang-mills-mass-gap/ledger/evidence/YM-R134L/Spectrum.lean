import Calibration

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR134
open Real Finset Set Filter
open scoped Topology

/-! A finite normalized transfer spectrum is one leading level together
with a finite list of nonzero remainders x in (0,1]. At time m the x
already include the m-th power. Empty lists are allowed. -/

variable {ι : Type*}

structure Good (I : Finset ι) (x : ι → ℝ) : Prop where
  pos : ∀ i ∈ I, 0 < x i
  unit : ∀ i ∈ I, x i ≤ 1

def mass (I : Finset ι) (x : ι → ℝ) := ∑ i ∈ I, x i

def quad (I : Finset ι) (x : ι → ℝ) := ∑ i ∈ I, x i ^ 2

def atoms (x : ι → ℝ) (v : ℝ) := fun i => x i ^ v

def level (I : Finset ι) (x : ι → ℝ) : ℝ := loss (mass I x) (quad I x)

def profile (I : Finset ι) (x : ι → ℝ) (v : ℝ) : ℝ := level I (atoms x v)

def stretch (I : Finset ι) (x : ι → ℝ) (h : ℝ) : ℝ :=
  (1 + h) * log (1 + quad I x) - log (1 + quad I (atoms x (1+h)))

variable {B : Budget} {I : Finset ι} {x : ι → ℝ} {v h : ℝ}

lemma Good.mass_nonneg (H : Good I x) : 0 ≤ mass I x :=
  sum_nonneg fun i hi => (H.pos i hi).le

lemma Good.mass_pos (H : Good I x) (ne : I.Nonempty) : 0 < mass I x :=
  sum_pos H.pos ne

lemma quad_nonneg (I : Finset ι) (x : ι → ℝ) : 0 ≤ quad I x :=
  sum_nonneg fun i _ => sq_nonneg (x i)

lemma Good.le_mass (H : Good I x) {i : ι} (hi : i ∈ I) : x i ≤ mass I x :=
  single_le_sum (fun j hj => (H.pos j hj).le) hi

lemma Good.quad_mass (H : Good I x) : quad I x ≤ mass I x :=
  sum_le_sum fun i hi => sq_le (H.pos i hi).le (H.unit i hi)

lemma Good.quad_sq (H : Good I x) : quad I x ≤ (mass I x)^2 := by
  rw [sq]
  unfold mass quad
  rw [Finset.sum_mul]
  exact sum_le_sum fun i hi => by
    rw [sq]
    exact mul_le_mul_of_nonneg_left (H.le_mass hi) (H.pos i hi).le

lemma Good.level_nn (H : Good I x) : 0 ≤ level I x :=
  loss_nonneg (quad_nonneg _ _) H.quad_mass

lemma Good.level_pos (H : Good I x) (ne : I.Nonempty) : 0 < level I x :=
  loss_pos (H.mass_pos ne) (quad_nonneg _ _) H.quad_mass

lemma Good.small_mass (H : Good I x) (small : level I x < B.cut) :
    mass I x < B.radius :=
  calibration H.mass_nonneg (quad_nonneg _ _) H.quad_mass H.quad_sq small

lemma Good.atom_le (H : Good I x) (hv : 1 ≤ v) {i : ι} (hi : i ∈ I) :
    atoms x v i ≤ x i :=
  Real.rpow_le_self_of_le_one (H.pos i hi).le (H.unit i hi) hv

lemma Good.power (H : Good I x) (hv : 1 ≤ v) : Good I (atoms x v) :=
  ⟨fun i hi => Real.rpow_pos_of_pos (H.pos i hi) _,
   fun i hi => (H.atom_le hv hi).trans (H.unit i hi)⟩

lemma Good.mass_le (H : Good I x) (hv : 1 ≤ v) : mass I (atoms x v) ≤ mass I x :=
  sum_le_sum fun _ hi => H.atom_le hv hi

lemma Good.quad_le (H : Good I x) (hv : 1 ≤ v) : quad I (atoms x v) ≤ quad I x :=
  sum_le_sum fun i hi => pow_le_pow_left₀ ((H.power hv).pos i hi).le (H.atom_le hv hi) 2

@[simp] theorem profile_one (I : Finset ι) (x : ι → ℝ) :
    profile I x 1 = level I x := by
  have e : atoms x 1 = x := by funext i; simp [atoms]
  rw [profile,e]

theorem Good.stretch_nn (H : Good I x) (hp : 0 ≤ h) : 0 ≤ stretch I x h := by
  have hq := quad_nonneg I x
  have hq' := quad_nonneg I (atoms x (1+h))
  have hg := Real.log_nonneg (show 1 ≤ 1 + quad I x from le_add_of_nonneg_right hq)
  have u := Real.log_le_log (by positivity : 0 < 1 + quad I (atoms x (1+h)))
     (add_le_add_right (H.quad_le (by linarith)) 1)
  unfold stretch
  linarith [mul_nonneg hp hg]

lemma log_increment {t u : ℝ} (h0 : 0 ≤ u) (hle : u ≤ t) :
    log (1+t) - log (1+u) ≤ t-u := by
  have ht : 0 ≤ t := h0.trans hle
  have le := Real.log_le_sub_one_of_pos (by positivity : 0 < (1+t)/(1+u))
  rw [Real.log_div (by positivity) (by positivity),
      show (1+t)/(1+u)-1 = (t-u)/(1+u) by field_simp; ring] at le
  exact le.trans (div_le_self (by linarith) (by linarith))

lemma sq_power_drop {a : ℝ} (ha : 0 < a) (h : ℝ) :
    a ^ 2 - (a ^ (1+h))^2 ≤ 2*h*a*(a*(-log a)) := by
  have eq : (a ^ (1+h))^2 = a^2 * exp (log a * h * 2) := by
    rw [Real.rpow_add ha,Real.rpow_one,Real.rpow_def_of_pos ha,mul_pow,
        mul_two (log a * h),Real.exp_add,sq (exp _)]
  rw [eq]
  linarith only [mul_le_mul_of_nonneg_left (Real.add_one_le_exp (log a * h * 2))
    (sq_nonneg a)]

lemma Good.quad_drop (H : Good I x) (hp : 0 ≤ h) (small : mass I x ≤ B.radius) :
    quad I x - quad I (atoms x (1+h)) ≤ 2*h*mass I x*(mass I x*(-log (mass I x))) := by
  calc
    _ ≤ ∑ i ∈ I, 2*h*x i*(mass I x*(-log (mass I x))) := by
      rw [quad,quad,← Finset.sum_sub_distrib]
      refine sum_le_sum fun i hi => (sq_power_drop (H.pos i hi) h).trans ?_
      apply mul_le_mul_of_nonneg_left (xlog_increasing (H.pos i hi).le (H.le_mass hi) small)
      exact mul_nonneg (by positivity) (H.pos i hi).le
    _ = _ := by rw [← Finset.sum_mul,← Finset.mul_sum,mass]

/-- Transverse entropy at time 2m, from the cost at time m. -/
theorem Good.stretch_le (H : Good I x) (hp : 0 ≤ h) (small : level I x < B.cut) :
    stretch I x h ≤ h*B.eta * level I x := by
  have sm := (H.small_mass small).le
  have qn := quad_nonneg I x
  have q1 := Real.log_le_sub_one_of_pos (by positivity : 0 < 1 + quad I x)
  have hc := mul_le_mul_of_nonneg_left
    (entropy_cap H.mass_nonneg sm qn H.quad_mass H.quad_sq) hp
  have inc := log_increment (quad_nonneg I (atoms x (1+h))) (H.quad_le (by linarith))
  unfold stretch level
  linarith only [hc, inc, mul_le_mul_of_nonneg_left q1 hp, H.quad_drop hp sm]

#print axioms Good.stretch_nn
#print axioms Good.stretch_le

end YMR134
end
