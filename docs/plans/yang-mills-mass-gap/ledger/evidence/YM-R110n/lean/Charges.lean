import Criterion
/-!
# YM-R110n, Propositions 1 and 4: the recursion for the states of one charge

Real analysis about sequences of eigenvalues with charges.  No lattice theory is formalized here.

There are four charges 0, 1, 2, 3, the pairs of signs of two commuting symmetries, and `sg k a` is the sign of the k-th
product of the symmetries on the charge a.  `Charged lam ch tau`: `lam y` are the eigenvalues on the circle of length `y`
and `ch y` their charges; the first eigenvalue has charge 0.  The trace of x steps on the circle y with the k-th symmetry
inserted is, read in the other direction, the trace of y steps of a nonnegative operator with the eigenvalues `tau k x`.
`part` is the trace over the states of one charge, in units of the first eigenvalue and without it.

* `neutral` (Proposition 1): the bound for the states of charge 0.
* `charged` (Proposition 4): the bound for a charge that is not 0.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

/-- `sg k a`: the sign of the k-th symmetry (1, C₃, C₄, C₃C₄) on the charge a = (+,+), (-,+), (+,-), (-,-). -/
def sg : Fin 4 → Fin 4 → ℝ := ![![1,1,1,1], ![1,-1,1,-1], ![1,1,-1,-1], ![1,-1,-1,1]]

theorem sg_zero (k : Fin 4) : sg k 0 = 1 := by fin_cases k <;> simp [sg]

section Part
variable {lam : ℕ → ℝ} {ch : ℕ → Fin 4} {t : ℕ}

def part (lam : ℕ → ℝ) (ch : ℕ → Fin 4) (a : Fin 4) (t : ℕ) : ℝ :=
  ∑' j, if ch (j+1) = a then (lam (j+1) / lam 0) ^ t else 0

/-- The trace of the t-th power with the k-th symmetry inserted. -/
def twist (lam : ℕ → ℝ) (ch : ℕ → Fin 4) (k : Fin 4) (t : ℕ) : ℝ := ∑' j, sg k (ch j) * lam j ^ t

theorem term_nonneg (h : Spectrum lam) (a : Fin 4) (t j : ℕ) :
    0 ≤ if ch (j+1) = a then (lam (j+1) / lam 0) ^ t else 0 := by
  split
  · exact pow_nonneg (ratio_nonneg h j) t
  · exact le_rfl

theorem summable_part (h : Spectrum lam) (ht : 1 ≤ t) (a : Fin 4) :
    Summable fun j => if ch (j+1) = a then (lam (j+1) / lam 0) ^ t else 0 := by
  refine Summable.of_nonneg_of_le (fun j => term_nonneg h a t j) (fun j => ?_) (summable_exc h ht)
  split
  · exact le_rfl
  · exact pow_nonneg (ratio_nonneg h j) t

theorem part_nonneg (h : Spectrum lam) (a : Fin 4) (t : ℕ) : 0 ≤ part lam ch a t :=
  tsum_nonneg fun j => term_nonneg h a t j

theorem ratio_le_part (h : Spectrum lam) (ht : 1 ≤ t) {a : Fin 4} {j : ℕ} (ha : ch (j+1) = a) :
    (lam (j+1) / lam 0) ^ t ≤ part lam ch a t := by
  have h1 := (summable_part (ch := ch) h ht a).le_tsum j fun i _ => term_nonneg h a t i
  rw [if_pos ha] at h1
  exact h1

theorem part_double (h : Spectrum lam) (ht : 1 ≤ t) (a : Fin 4) : part lam ch a (2*t) ≤ part lam ch a t ^ 2 := by
  have h1 : ∀ j, (if ch (j+1) = a then (lam (j+1) / lam 0) ^ (2*t) else 0) ≤
      (if ch (j+1) = a then (lam (j+1) / lam 0) ^ t else 0) * part lam ch a t := by
    intro j
    by_cases hj : ch (j+1) = a
    · simp only [if_pos hj]
      rw [two_mul, pow_add]
      exact mul_le_mul_of_nonneg_left (ratio_le_part h ht hj) (pow_nonneg (ratio_nonneg h j) t)
    · simp only [if_neg hj, zero_mul, le_refl]
  have h2 := (summable_part h (show 1 ≤ 2*t by omega) a).tsum_le_tsum h1 ((summable_part h ht a).mul_right _)
  rw [tsum_mul_right] at h2
  rw [sq]; exact h2

theorem sum_part (h : Spectrum lam) (ht : 1 ≤ t) : ∑ a, part lam ch a t = exc lam t := by
  unfold part exc
  rw [← Summable.tsum_finsetSum fun a _ => summable_part h ht a]
  refine tsum_congr fun j => ?_
  rw [Finset.sum_ite_eq]; simp

theorem twist_eq (h : Spectrum lam) (h0 : ch 0 = 0) (ht : 1 ≤ t) (k : Fin 4) :
    twist lam ch k t = lam 0 ^ t * (1 + ∑ a, sg k a * part lam ch a t) := by
  have htop : lam 0 ^ t ≠ 0 := pow_ne_zero _ h.top_pos.ne'
  have e : ∀ j, sg k (ch (j+1)) * lam (j+1) ^ t =
      lam 0 ^ t * ∑ a, sg k a * (if ch (j+1) = a then (lam (j+1) / lam 0) ^ t else 0) := by
    intro j
    have h1 : ∑ a, sg k a * (if ch (j+1) = a then (lam (j+1) / lam 0) ^ t else 0) =
        sg k (ch (j+1)) * (lam (j+1) / lam 0) ^ t := by
      simp only [mul_ite, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, if_true]
    rw [h1, div_pow]
    field_simp
  have hs : ∀ a, Summable fun j => sg k a * (if ch (j+1) = a then (lam (j+1) / lam 0) ^ t else 0) :=
    fun a => (summable_part h ht a).mul_left _
  have h1 : Summable fun j => sg k (ch (j+1)) * lam (j+1) ^ t := by
    simp only [e]; exact (summable_sum fun a _ => hs a).mul_left _
  have h2 : Summable fun j => sg k (ch j) * lam j ^ t := (summable_nat_add_iff 1).mp h1
  unfold twist
  rw [h2.tsum_eq_zero_add, h0, sg_zero, one_mul]
  simp_rw [e]
  rw [tsum_mul_left, Summable.tsum_finsetSum fun a _ => hs a]
  simp_rw [tsum_mul_left]
  unfold part; ring

theorem tr_pos (h : Spectrum lam) (ht : 1 ≤ t) : 0 < tr lam t := by
  rw [tr_eq h ht]
  exact mul_pos (pow_pos h.top_pos t) (by linarith [exc_nonneg h t])

theorem tr_double (h : Spectrum lam) (ht : 1 ≤ t) : tr lam (2*t) = tr lam t ^ 2 * exp (-cost lam t) := by
  have h1 := tr_pos h ht
  have h2 := tr_pos h (show 1 ≤ 2*t by omega)
  unfold cost
  rw [neg_sub, exp_sub, exp_log h2, show 2 * log (tr lam t) = log (tr lam t) + log (tr lam t) by ring, exp_add, exp_log h1]
  field_simp

theorem tr_double_le (h : Spectrum lam) (ht : 1 ≤ t) : tr lam (2*t) ≤ tr lam t ^ 2 := by
  rw [tr_double h ht]
  exact mul_le_of_le_one_right (sq_nonneg _) (by rw [Real.exp_le_one_iff]; linarith [cost_nonneg h ht])

theorem tr_double_ge (h : Spectrum lam) (ht : 1 ≤ t) {η : ℝ} (hη : exc lam t ≤ η) :
    tr lam t ^ 2 * (1 - 2*η) ≤ tr lam (2*t) := by
  rw [tr_double h ht]
  have h1 : cost lam t ≤ 2 * η := by
    rw [cost_eq h ht]
    have h2 := log_le_sub_one_of_pos (show 0 < 1 + exc lam t by linarith [exc_nonneg h t])
    have h3 : 0 ≤ log (1 + exc lam (2*t)) := log_nonneg (by linarith [exc_nonneg h (2*t)])
    linarith
  have h4 := Real.add_one_le_exp (-cost lam t)
  exact mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg _)
end Part

structure Charged (lam : ℕ → ℕ → ℝ) (ch : ℕ → ℕ → Fin 4) (tau : Fin 4 → ℕ → ℕ → ℝ) : Prop where
  strip : Strip lam
  vac : ∀ y, 1 ≤ y → ch y 0 = 0
  spec : ∀ k x, 1 ≤ x → Spectrum (tau k x)
  read : ∀ k x y, 1 ≤ x → 1 ≤ y → twist (lam y) (ch y) k x = tr (tau k x) y

variable {lam : ℕ → ℕ → ℝ} {ch : ℕ → ℕ → Fin 4} {tau : Fin 4 → ℕ → ℕ → ℝ} {n M : ℕ}

/-- The first eigenvalue on the circles 2M and 4M. -/
theorem vac_step (h : Strip lam) (hM : 1 ≤ M) :
    lam (2*M) 0 ^ (2*M) ≤
      exp ((cost (lam (2*M)) (2*M) + exc (lam (2*(2*M))) (2*M)) / 2) * lam (2*(2*M)) 0 ^ M := by
  have h2 : 1 ≤ 2*M := by omega
  have h4 : 1 ≤ 2*(2*M) := by omega
  have s2 := h.spec _ h2
  have s4 := h.spec _ h4
  have e1 : cost (lam (2*M)) (2*M) =
      2 * log (tr (lam (2*M)) (2*M)) - log (tr (lam (2*(2*M))) (2*M)) := by
    unfold cost; rw [h.symm (2*M) (2*(2*M)) h2 h4]
  rw [log_tr s2 h2, log_tr s4 h2] at e1
  have h5 := log_le_sub_one_of_pos (show 0 < 1 + exc (lam (2*(2*M))) (2*M) by linarith [exc_nonneg s4 (2*M)])
  have h6 : 0 ≤ log (1 + exc (lam (2*M)) (2*M)) := log_nonneg (by linarith [exc_nonneg s2 (2*M)])
  push_cast at e1
  have key : (2*M : ℝ) * log (lam (2*M) 0) ≤
      (cost (lam (2*M)) (2*M) + exc (lam (2*(2*M))) (2*M)) / 2 + M * log (lam (2*(2*M)) 0) := by linarith
  have e2 : lam (2*M) 0 ^ (2*M) = exp ((2*M : ℝ) * log (lam (2*M) 0)) := by
    rw [← Real.exp_log s2.top_pos, ← Real.exp_nat_mul, Real.log_exp]; push_cast; rfl
  have e3 : lam (2*(2*M)) 0 ^ M = exp ((M : ℝ) * log (lam (2*(2*M)) 0)) := by
    rw [← Real.exp_log s4.top_pos, ← Real.exp_nat_mul, Real.log_exp]
  rw [e2, e3, ← Real.exp_add]
  exact Real.exp_le_exp.2 key

/-- Inequality (1) of the note. -/
theorem neutral_step (h : Charged lam ch tau) (hM : 1 ≤ M) :
    1 + part (lam (2*(2*M))) (ch (2*(2*M))) 0 M ≤
      (1 + 2 * part (lam (2*M)) (ch (2*M)) 0 M + exc (lam (2*M)) M ^ 2) *
        exp ((cost (lam (2*M)) (2*M) + exc (lam (2*(2*M))) (2*M)) / 2) := by
  have h2 : 1 ≤ 2*M := by omega
  have h4 : 1 ≤ 2*(2*M) := by omega
  have s2 := h.strip.spec _ h2
  have s4 := h.strip.spec _ h4
  have hv := vac_step h.strip hM
  set E := exp ((cost (lam (2*M)) (2*M) + exc (lam (2*(2*M))) (2*M)) / 2) with hE
  set S := fun b => part (lam (2*M)) (ch (2*M)) b M with hS
  set S' := fun b => part (lam (2*(2*M))) (ch (2*(2*M))) b M with hS'
  have hSn : ∀ b, 0 ≤ S b := fun b => part_nonneg s2 b M
  have hsum : S 0 + S 1 + S 2 + S 3 = exc (lam (2*M)) M := by
    have := sum_part (ch := ch (2*M)) s2 hM
    rw [Fin.sum_univ_four] at this; exact this
  have T4 : ∀ k, lam (2*(2*M)) 0 ^ M * (1 + ∑ a, sg k a * S' a) = tr (tau k M) (2*(2*M)) := fun k => by
    rw [← h.read k M _ hM h4, twist_eq s4 (h.vac _ h4) hM]
  have T2 : ∀ k, lam (2*M) 0 ^ M * (1 + ∑ a, sg k a * S a) = tr (tau k M) (2*M) := fun k => by
    rw [← h.read k M _ hM h2, twist_eq s2 (h.vac _ h2) hM]
  have hT : ∀ k, lam (2*(2*M)) 0 ^ M * (1 + ∑ a, sg k a * S' a) ≤
      (lam (2*M) 0 ^ M * (1 + ∑ a, sg k a * S a)) ^ 2 := fun k => by
    rw [T4 k, T2 k]; exact tr_double_le (h.spec k M hM) h2
  have h0 := hT 0
  have h1 := hT 1
  have h2' := hT 2
  have h3 := hT 3
  simp only [Fin.sum_univ_four, sg, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val] at h0 h1 h2' h3
  have hp4 : 0 < lam (2*(2*M)) 0 ^ M := pow_pos s4.top_pos M
  have hp2 : 0 ≤ lam (2*M) 0 ^ (2*M) := (pow_pos s2.top_pos _).le
  have e2 : (lam (2*M) 0 ^ M) ^ 2 = lam (2*M) 0 ^ (2*M) := by rw [← pow_mul, mul_comm]
  have hsq : S 0 ^ 2 + S 1 ^ 2 + S 2 ^ 2 + S 3 ^ 2 ≤ exc (lam (2*M)) M ^ 2 := by
    rw [← hsum]
    nlinarith [mul_nonneg (hSn 0) (hSn 1), mul_nonneg (hSn 0) (hSn 2), mul_nonneg (hSn 0) (hSn 3),
      mul_nonneg (hSn 1) (hSn 2), mul_nonneg (hSn 1) (hSn 3), mul_nonneg (hSn 2) (hSn 3)]
  have hA : lam (2*(2*M)) 0 ^ M * (1 + S' 0) ≤
      lam (2*M) 0 ^ (2*M) * (1 + 2 * S 0 + (S 0 ^ 2 + S 1 ^ 2 + S 2 ^ 2 + S 3 ^ 2)) := by
    rw [← e2]; nlinarith [h0, h1, h2', h3]
  have hB : 0 ≤ 1 + 2 * S 0 + exc (lam (2*M)) M ^ 2 := by nlinarith [hSn 0, sq_nonneg (exc (lam (2*M)) M)]
  have hC : lam (2*(2*M)) 0 ^ M * (1 + S' 0) ≤
      lam (2*(2*M)) 0 ^ M * ((1 + 2 * S 0 + exc (lam (2*M)) M ^ 2) * E) := by
    calc _ ≤ lam (2*M) 0 ^ (2*M) * (1 + 2 * S 0 + (S 0 ^ 2 + S 1 ^ 2 + S 2 ^ 2 + S 3 ^ 2)) := hA
      _ ≤ lam (2*M) 0 ^ (2*M) * (1 + 2 * S 0 + exc (lam (2*M)) M ^ 2) :=
          mul_le_mul_of_nonneg_left (by linarith) hp2
      _ ≤ (E * lam (2*(2*M)) 0 ^ M) * (1 + 2 * S 0 + exc (lam (2*M)) M ^ 2) := mul_le_mul_of_nonneg_right hv hB
      _ = _ := by ring
  exact le_of_mul_le_mul_left hC hp4

/-- Inequality (5) of the note. -/
theorem charged_step (h : Charged lam ch tau) (hM : 1 ≤ M) {a : Fin 4} (ha : a ≠ 0) {η : ℝ} (hη0 : 0 ≤ η)
    (hη : ∀ k, exc (tau k M) (2*M) ≤ η) :
    part (lam (2*(2*M))) (ch (2*(2*M))) a M ≤
      (2 * part (lam (2*M)) (ch (2*M)) a M + 1/2 * exc (lam (2*M)) M ^ 2 + η * (1 + exc (lam (2*M)) M) ^ 2) *
        exp ((cost (lam (2*M)) (2*M) + exc (lam (2*(2*M))) (2*M)) / 2) := by
  have h2 : 1 ≤ 2*M := by omega
  have h4 : 1 ≤ 2*(2*M) := by omega
  have s2 := h.strip.spec _ h2
  have s4 := h.strip.spec _ h4
  have hv := vac_step h.strip hM
  set E := exp ((cost (lam (2*M)) (2*M) + exc (lam (2*(2*M))) (2*M)) / 2) with hE
  set S := fun b => part (lam (2*M)) (ch (2*M)) b M with hS
  set S' := fun b => part (lam (2*(2*M))) (ch (2*(2*M))) b M with hS'
  set s := exc (lam (2*M)) M with hs
  have hSn : ∀ b, 0 ≤ S b := fun b => part_nonneg s2 b M
  have hsum : S 0 + S 1 + S 2 + S 3 = s := by
    have := sum_part (ch := ch (2*M)) s2 hM
    rw [Fin.sum_univ_four] at this; exact this
  have T4 : ∀ k, lam (2*(2*M)) 0 ^ M * (1 + ∑ a, sg k a * S' a) = tr (tau k M) (2*(2*M)) := fun k => by
    rw [← h.read k M _ hM h4, twist_eq s4 (h.vac _ h4) hM]
  have T2 : ∀ k, lam (2*M) 0 ^ M * (1 + ∑ a, sg k a * S a) = tr (tau k M) (2*M) := fun k => by
    rw [← h.read k M _ hM h2, twist_eq s2 (h.vac _ h2) hM]
  have hT : ∀ k, lam (2*(2*M)) 0 ^ M * (1 + ∑ a, sg k a * S' a) ≤
      (lam (2*M) 0 ^ M * (1 + ∑ a, sg k a * S a)) ^ 2 := fun k => by
    rw [T4 k, T2 k]; exact tr_double_le (h.spec k M hM) h2
  have hL : ∀ k, (lam (2*M) 0 ^ M * (1 + ∑ a, sg k a * S a)) ^ 2 * (1 - 2*η) ≤
      lam (2*(2*M)) 0 ^ M * (1 + ∑ a, sg k a * S' a) := fun k => by
    rw [T4 k, T2 k]; exact tr_double_ge (h.spec k M hM) h2 (hη k)
  have hpos : ∀ k, 0 < lam (2*M) 0 ^ M * (1 + ∑ a, sg k a * S a) := fun k => by
    rw [T2 k]; exact tr_pos (h.spec k M hM) h2
  have hp2' : 0 < lam (2*M) 0 ^ M := pow_pos s2.top_pos M
  have hx : ∀ k, 0 < 1 + ∑ a, sg k a * S a := fun k => (pos_iff_pos_of_mul_pos (hpos k)).1 hp2'
  have hp4 : 0 < lam (2*(2*M)) 0 ^ M := pow_pos s4.top_pos M
  have hp2 : 0 ≤ lam (2*M) 0 ^ (2*M) := (pow_pos s2.top_pos _).le
  have e2 : (lam (2*M) 0 ^ M) ^ 2 = lam (2*M) 0 ^ (2*M) := by rw [← pow_mul, mul_comm]
  -- the three single charges
  have hA : lam (2*(2*M)) 0 ^ M * S' a ≤ lam (2*M) 0 ^ (2*M) * (2 * S a + 1/2 * s ^ 2 + η * (1 + s) ^ 2) := by
    have u0 := hT 0
    have u1 := hT 1
    have u2 := hT 2
    have u3 := hT 3
    have l1 := hL 1
    have l2 := hL 2
    have l3 := hL 3
    have x1 := hx 1
    have x2 := hx 2
    have x3 := hx 3
    simp only [Fin.sum_univ_four, sg, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val] at u0 u1 u2 u3 l1 l2 l3 x1 x2 x3
    rw [mul_pow, e2] at u0 u1 u2 u3 l1 l2 l3
    have n0 := hSn 0
    have n1 := hSn 1
    have n2 := hSn 2
    have n3 := hSn 3
    -- each square with a minus sign is at most (1+s)²
    have q1 : (1 + (1 * S 0 + -1 * S 1 + 1 * S 2 + -1 * S 3)) ^ 2 ≤ (1 + s) ^ 2 :=
      pow_le_pow_left₀ x1.le (by linarith) 2
    have q2 : (1 + (1 * S 0 + 1 * S 1 + -1 * S 2 + -1 * S 3)) ^ 2 ≤ (1 + s) ^ 2 :=
      pow_le_pow_left₀ x2.le (by linarith) 2
    have q3 : (1 + (1 * S 0 + -1 * S 1 + -1 * S 2 + 1 * S 3)) ^ 2 ≤ (1 + s) ^ 2 :=
      pow_le_pow_left₀ x3.le (by linarith) 2
    have w1 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left q1 hη0) hp2
    have w2 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left q2 hη0) hp2
    have w3 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left q3 hη0) hp2
    fin_cases a
    · exact absurd rfl ha
    · have hq : S 0 * S 1 + S 2 * S 3 ≤ 1/4 * s ^ 2 := by
        rw [← hsum]; nlinarith [sq_nonneg (S 0 - S 1 + (S 2 - S 3)), sq_nonneg (S 0 - S 1 - (S 2 - S 3)),
          mul_nonneg n0 n2, mul_nonneg n0 n3, mul_nonneg n1 n2, mul_nonneg n1 n3]
      have w := mul_le_mul_of_nonneg_left hq hp2
      change lam (2*(2*M)) 0 ^ M * S' 1 ≤ lam (2*M) 0 ^ (2*M) * (2 * S 1 + 1/2 * s ^ 2 + η * (1 + s) ^ 2)
      nlinarith [u0, u2, l1, l3, w1, w3, w]
    · have hq : S 0 * S 2 + S 1 * S 3 ≤ 1/4 * s ^ 2 := by
        rw [← hsum]; nlinarith [sq_nonneg (S 0 - S 2 + (S 1 - S 3)), sq_nonneg (S 0 - S 2 - (S 1 - S 3)),
          mul_nonneg n0 n1, mul_nonneg n0 n3, mul_nonneg n2 n1, mul_nonneg n2 n3]
      have w := mul_le_mul_of_nonneg_left hq hp2
      change lam (2*(2*M)) 0 ^ M * S' 2 ≤ lam (2*M) 0 ^ (2*M) * (2 * S 2 + 1/2 * s ^ 2 + η * (1 + s) ^ 2)
      nlinarith [u0, u1, l2, l3, w2, w3, w]
    · have hq : S 0 * S 3 + S 1 * S 2 ≤ 1/4 * s ^ 2 := by
        rw [← hsum]; nlinarith [sq_nonneg (S 0 - S 3 + (S 1 - S 2)), sq_nonneg (S 0 - S 3 - (S 1 - S 2)),
          mul_nonneg n0 n1, mul_nonneg n0 n2, mul_nonneg n3 n1, mul_nonneg n3 n2]
      have w := mul_le_mul_of_nonneg_left hq hp2
      change lam (2*(2*M)) 0 ^ M * S' 3 ≤ lam (2*M) 0 ^ (2*M) * (2 * S 3 + 1/2 * s ^ 2 + η * (1 + s) ^ 2)
      nlinarith [u0, u3, l1, l2, w1, w2, w]
  have hsn : 0 ≤ s := by linarith [hSn 0, hSn 1, hSn 2, hSn 3]
  have hB : 0 ≤ 2 * S a + 1/2 * s ^ 2 + η * (1 + s) ^ 2 := by
    have := mul_nonneg hη0 (sq_nonneg (1 + s)); nlinarith [hSn a, sq_nonneg s]
  have hC : lam (2*(2*M)) 0 ^ M * S' a ≤
      lam (2*(2*M)) 0 ^ M * ((2 * S a + 1/2 * s ^ 2 + η * (1 + s) ^ 2) * E) := by
    calc _ ≤ lam (2*M) 0 ^ (2*M) * (2 * S a + 1/2 * s ^ 2 + η * (1 + s) ^ 2) := hA
      _ ≤ (E * lam (2*(2*M)) 0 ^ M) * (2 * S a + 1/2 * s ^ 2 + η * (1 + s) ^ 2) := mul_le_mul_of_nonneg_right hv hB
      _ = _ := by ring
  exact le_of_mul_le_mul_left hC hp4

/-! ### The numbers -/

/-- The three bounds in the proof of Proposition 1.  `Q = (12/5) kappa`, `M = 2^i n`. -/
theorem three (h : Strip lam) (hn : 1 ≤ n) (hk : kap lam n ≤ 1/19) (i : ℕ) :
    exc (lam (2*(2^i*n))) (2^i*n) ≤ 9/40 * (12/5 * kap lam n) ^ (2^i) ∧
    cost (lam (2*(2^i*n))) (2*(2^i*n)) ≤ 101/1000 * (12/5 * kap lam n) ^ (2^(i+1)) ∧
    exc (lam (2*(2*(2^i*n)))) (2*(2^i*n)) ≤ 9/40 * (12/5 * kap lam n) ^ (2^(i+1)) := by
  have hk0 := kap_nonneg h hn
  have hq0 : 0 ≤ 12/5 * kap lam n := by linarith
  have hq1 : 12/5 * kap lam n ≤ 1 := by linarith
  have hM : 1 ≤ 2^i * n := Nat.mul_pos (Nat.two_pow_pos i) hn
  have b0 := kap_iterate h hn hk i
  have b1 := kap_iterate h hn hk (i+1)
  have c0 : (12/5 * kap lam n) ^ (2^i) ≤ 12/5 * kap lam n := pow_le_of_le_one hq0 hq1 (Nat.two_pow_pos i).ne'
  have c1 : (12/5 * kap lam n) ^ (2^(i+1)) ≤ 12/5 * kap lam n := pow_le_of_le_one hq0 hq1 (Nat.two_pow_pos _).ne'
  have e1 : 2^(i+1) * n = 2 * (2^i * n) := by ring
  have e2 : (12/5 * kap lam n) ^ (2^(i+1)) = ((12/5 * kap lam n) ^ (2^i)) ^ 2 := by rw [← pow_mul, pow_succ]
  rw [e1] at b1
  have k0 := kap_nonneg h hM
  have s2 := h.spec (2*(2^i*n)) (by omega)
  have s4 := h.spec (2*(2*(2^i*n))) (by omega)
  refine ⟨?_, ?_, ?_⟩
  · have := exc_le s2 hM (by change kap lam (2^i*n) ≤ _; linarith)
    change _ ≤ 27/50 * kap lam (2^i*n) at this
    linarith
  · have h1 := cost_double s2 hM (by change kap lam (2^i*n) ≤ _; linarith)
    change _ ≤ 29/50 * kap lam (2^i*n) ^ 2 at h1
    have h2 := pow_le_pow_left₀ k0 b0 2
    rw [e2]
    nlinarith [sq_nonneg ((12/5 * kap lam n) ^ (2^i))]
  · have h1 := exc_le s4 (show 1 ≤ 2*(2^i*n) by omega) (by change kap lam (2*(2^i*n)) ≤ _; linarith)
    change _ ≤ 27/50 * kap lam (2*(2^i*n)) at h1
    linarith

theorem exp_small {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) : exp x ≤ 1 + x + x ^ 2 := by
  have h := Real.abs_exp_sub_one_sub_id_le (x := x) (by rw [abs_of_nonneg h0]; exact h1)
  have := (abs_le.1 h).2
  linarith

/-- **Proposition 1.**  The states of charge 0. -/
theorem neutral_trace (h : Charged lam ch tau) (hn : 1 ≤ n) (hk : kap lam n ≤ 1/19) {ρ : ℝ} (hρ : ρ ≤ 1/10)
    (h1 : 2 * (12/5 * kap lam n) ^ 2 ≤ ρ) (h2 : 10 * part (lam (2*n)) (ch (2*n)) 0 n ≤ ρ) (i : ℕ) :
    part (lam (2*(2^i*n))) (ch (2*(2^i*n))) 0 (2^i*n) ≤ 1/10 * ρ ^ (2^i) := by
  have hk0 := kap_nonneg h.strip hn
  have hρ0 : 0 ≤ ρ := le_trans (by positivity) h1
  induction i with
  | zero => simp only [pow_zero, one_mul, pow_one]; linarith
  | succ i ih =>
    have hM : 1 ≤ 2^i * n := Nat.mul_pos (Nat.two_pow_pos i) hn
    obtain ⟨a1, a2, a3⟩ := three h.strip hn hk i
    have e1 : 2^(i+1) * n = 2 * (2^i * n) := by ring
    have e2 : ρ ^ (2^(i+1)) = (ρ ^ (2^i)) ^ 2 := by rw [← pow_mul, pow_succ]
    have e3 : (12/5 * kap lam n) ^ (2^(i+1)) = ((12/5 * kap lam n) ^ (2^i)) ^ 2 := by rw [← pow_mul, pow_succ]
    have e4 : (12/5 * kap lam n) ^ (2^(i+1)) = ((12/5 * kap lam n) ^ 2) ^ (2^i) := by
      rw [← pow_mul, pow_succ, mul_comm (2^i) 2]
    -- q ≤ r/2
    have hr1 : ρ ^ (2^i) ≤ ρ := pow_le_of_le_one hρ0 (by linarith) (Nat.two_pow_pos i).ne'
    have hr0 : 0 ≤ ρ ^ (2^i) := pow_nonneg hρ0 _
    have hq0 : 0 ≤ (12/5 * kap lam n) ^ (2^(i+1)) := pow_nonneg (by linarith) _
    have hqr : (12/5 * kap lam n) ^ (2^(i+1)) ≤ 1/2 * ρ ^ (2^i) := by
      rw [e4]
      have g1 : ((12/5 * kap lam n) ^ 2) ^ (2^i) ≤ (1/2 * ρ) ^ (2^i) :=
        pow_le_pow_left₀ (sq_nonneg _) (by linarith) _
      have g2 : (1/2 * ρ) ^ (2^i) = (1/2 : ℝ) ^ (2^i) * ρ ^ (2^i) := mul_pow _ _ _
      have g3 : (1/2 : ℝ) ^ (2^i) ≤ 1/2 := pow_le_of_le_one (by norm_num) (by norm_num) (Nat.two_pow_pos i).ne'
      have g4 := mul_le_mul_of_nonneg_right g3 hr0
      linarith
    rw [e1, e2]
    set r := ρ ^ (2^i)
    set q := (12/5 * kap lam n) ^ (2^(i+1))
    have s2 := h.strip.spec (2*(2^i*n)) (by omega)
    have s4 := h.strip.spec (2*(2*(2^i*n))) (by omega)
    have hst := neutral_step h hM
    set R := part (lam (2*(2^i*n))) (ch (2*(2^i*n))) 0 (2^i*n)
    set s := exc (lam (2*(2^i*n))) (2^i*n)
    have hR0 : 0 ≤ R := part_nonneg s2 0 _
    have hs0 : 0 ≤ s := exc_nonneg s2 _
    have hsq : s ^ 2 ≤ 51/1000 * q := by
      have := pow_le_pow_left₀ hs0 a1 2
      rw [mul_pow, ← e3] at this
      linarith
    set ε := (cost (lam (2*(2^i*n))) (2*(2^i*n)) + exc (lam (2*(2*(2^i*n)))) (2*(2^i*n))) / 2
    have hε0 : 0 ≤ ε := by
      have := cost_nonneg s2 (show 1 ≤ 2*(2^i*n) by omega)
      have := exc_nonneg s4 (2*(2^i*n))
      simp only [ε]; linarith
    have hε : ε ≤ 163/2000 * r := by simp only [ε]; linarith
    have hexp : exp ε ≤ 1 + 822/10000 * r := by
      have := exp_small hε0 (by linarith)
      nlinarith
    have hx : 1 + 2 * R + s ^ 2 ≤ 1 + 451/2000 * r := by linarith
    have hprod : (1 + 2 * R + s ^ 2) * exp ε ≤ (1 + 451/2000 * r) * (1 + 822/10000 * r) :=
      mul_le_mul hx hexp (Real.exp_pos _).le (by linarith)
    have hfin : part (lam (2*(2*(2^i*n)))) (ch (2*(2*(2^i*n)))) 0 (2^i*n) ≤ 31/100 * r := by nlinarith
    have hd := part_double (ch := ch (2*(2*(2^i*n)))) s4 hM 0
    have hp := pow_le_pow_left₀ (part_nonneg (ch := ch (2*(2*(2^i*n)))) s4 0 (2^i*n)) hfin 2
    nlinarith [sq_nonneg r]

/-- Proposition 1, conclusion: every eigenvalue of charge 0 except the first one, on every circle `2^(i+1) n`. -/
theorem neutral (h : Charged lam ch tau) (hn : 1 ≤ n) (hk : kap lam n ≤ 1/19) {ρ : ℝ} (hρ : ρ ≤ 1/10)
    (h1 : 2 * (12/5 * kap lam n) ^ 2 ≤ ρ) (h2 : 10 * part (lam (2*n)) (ch (2*n)) 0 n ≤ ρ) (i j : ℕ)
    (hj : ch (2*(2^i*n)) (j+1) = 0) : (lam (2*(2^i*n)) (j+1) / lam (2*(2^i*n)) 0) ^ n ≤ ρ := by
  have hM : 1 ≤ 2^i * n := Nat.mul_pos (Nat.two_pow_pos i) hn
  have hρ0 : 0 ≤ ρ := le_trans (by positivity) h1
  have s2 := h.strip.spec (2*(2^i*n)) (by omega)
  have g1 := ratio_le_part (ch := ch (2*(2^i*n))) s2 hM hj
  have g2 := neutral_trace h hn hk hρ h1 h2 i
  have g3 : 0 ≤ ρ ^ (2^i) := pow_nonneg hρ0 _
  have g4 : ((lam (2*(2^i*n)) (j+1) / lam (2*(2^i*n)) 0) ^ n) ^ (2^i) ≤ ρ ^ (2^i) := by
    rw [← pow_mul, mul_comm n (2^i)]; linarith
  exact (pow_le_pow_iff_left₀ (pow_nonneg (ratio_nonneg s2 j) n) hρ0 (Nat.two_pow_pos i).ne').1 g4

/-! ### Proposition 4: a charge that is not 0 -/

theorem twist_zero (lam : ℕ → ℝ) (ch : ℕ → Fin 4) (t : ℕ) : twist lam ch 0 t = tr lam t := by
  unfold twist tr
  refine tsum_congr fun j => ?_
  have h1 : ∀ c : Fin 4, sg 0 c = 1 := by intro c; fin_cases c <;> simp [sg]
  rw [h1, one_mul]

/-- `|sigma_k| ≤ s` -/
theorem sigma_bound {lam : ℕ → ℝ} {ch : ℕ → Fin 4} {t : ℕ} (h : Spectrum lam) (ht : 1 ≤ t) (k : Fin 4) :
    |∑ a, sg k a * part lam ch a t| ≤ exc lam t := by
  rw [← sum_part (ch := ch) h ht]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun a _ => ?_)
  have h1 : |sg k a| = 1 := by fin_cases k <;> fin_cases a <;> simp [sg]
  rw [abs_mul, abs_of_nonneg (part_nonneg h a t), h1, one_mul]

/-- An insertion changes the cost on the square (M, M) by little. -/
theorem cost_twist (h : Charged lam ch tau) (hM : 1 ≤ M) (k : Fin 4) {s : ℝ} (hs : exc (lam (2*M)) M ≤ s)
    (hs1 : s < 1) : cost (tau k M) M ≤ cost (lam M) M + s + s / (1 - s) := by
  have h2 : 1 ≤ 2*M := by omega
  have s1 := h.strip.spec M hM
  have s2 := h.strip.spec _ h2
  have hs0 : 0 ≤ exc (lam (2*M)) M := exc_nonneg s2 M
  obtain ⟨σ1, d1⟩ : ∃ σ1, σ1 = ∑ a, sg k a * part (lam M) (ch M) a M := ⟨_, rfl⟩
  obtain ⟨σ2, d2⟩ : ∃ σ2, σ2 = ∑ a, sg k a * part (lam (2*M)) (ch (2*M)) a M := ⟨_, rfl⟩
  have e1 : tr (tau k M) M = lam M 0 ^ M * (1 + σ1) := by
    rw [← h.read k M M hM hM, twist_eq s1 (h.vac _ hM) hM, d1]
  have e2 : tr (tau k M) (2*M) = lam (2*M) 0 ^ M * (1 + σ2) := by
    rw [← h.read k M _ hM h2, twist_eq s2 (h.vac _ h2) hM, d2]
  have b1 : σ1 ≤ exc (lam M) M := by rw [d1]; exact (abs_le.1 (sigma_bound (ch := ch M) s1 hM k)).2
  have b2 : -exc (lam (2*M)) M ≤ σ2 := by rw [d2]; exact (abs_le.1 (sigma_bound (ch := ch (2*M)) s2 hM k)).1
  have p1 : 0 < 1 + σ1 := by
    have h3 := tr_pos (h.spec k M hM) hM
    rw [e1] at h3
    exact (pos_iff_pos_of_mul_pos h3).1 (pow_pos s1.top_pos M)
  have p2 : 0 < 1 + σ2 := by linarith
  have l1 : log (tr (tau k M) M) = M * log (lam M 0) + log (1 + σ1) := by
    rw [e1, log_mul (pow_ne_zero _ s1.top_pos.ne') p1.ne', log_pow]
  have l2 : log (tr (tau k M) (2*M)) = M * log (lam (2*M) 0) + log (1 + σ2) := by
    rw [e2, log_mul (pow_ne_zero _ s2.top_pos.ne') p2.ne', log_pow]
  have m1 := log_tr s1 hM
  have m2 := log_tr s2 hM
  have m3 := h.strip.symm (2*M) M h2 hM
  have g1 : log (1 + σ1) ≤ log (1 + exc (lam M) M) := log_le_log p1 (by linarith)
  have g2 : log (1 + exc (lam (2*M)) M) ≤ s := by
    have := log_le_sub_one_of_pos (show 0 < 1 + exc (lam (2*M)) M by linarith)
    linarith
  have g3 : -(s / (1 - s)) ≤ log (1 + σ2) := by
    have a0 : 0 < 1 - s := by linarith
    have a1 := Real.one_sub_inv_le_log_of_pos a0
    have a2 : 1 - (1 - s)⁻¹ = -(s / (1 - s)) := by field_simp; ring
    have a3 : log (1 - s) ≤ log (1 + σ2) := log_le_log a0 (by linarith)
    linarith
  unfold cost
  rw [m3, l1, l2, m1, m2]
  linarith

/-- The number eta in the proof of Proposition 4 for `M = 2^(i+1) n`. -/
theorem square (h : Charged lam ch tau) (hn : 1 ≤ n) (hk : kap lam n ≤ 1/19) (i : ℕ) (k : Fin 4) :
    exc (tau k (2^(i+1)*n)) (2*(2^(i+1)*n)) ≤ 1/10 * (12/5 * kap lam n) ^ (2^(i+2)) := by
  have hk0 := kap_nonneg h.strip hn
  have hQ0 : 0 ≤ 12/5 * kap lam n := by linarith
  have hM : 1 ≤ 2^(i+1) * n := Nat.mul_pos (Nat.two_pow_pos _) hn
  have e1 : 2 * (2^i * n) = 2^(i+1) * n := by ring
  obtain ⟨-, a2, -⟩ := three h.strip hn hk i
  obtain ⟨b1, -, -⟩ := three h.strip hn hk (i+1)
  rw [e1] at a2
  have e2 : (12/5 * kap lam n) ^ (2^(i+2)) = ((12/5 * kap lam n) ^ (2^(i+1))) ^ 2 := by
    rw [← pow_mul, pow_succ 2 (i+1)]
  have hq1 : (12/5 * kap lam n) ^ (2^(i+1)) ≤ 2/125 := by
    have g0 : 2 ≤ 2^(i+1) := by rw [pow_succ]; have := Nat.two_pow_pos i; omega
    have g1 : (12/5 * kap lam n) ^ (2^(i+1)) ≤ (12/5 * kap lam n) ^ 2 := pow_le_pow_of_le_one hQ0 (by linarith) g0
    have g2 : (12/5 * kap lam n) ^ 2 ≤ (12/95) ^ 2 := pow_le_pow_left₀ hQ0 (by linarith) 2
    norm_num at g2 ⊢; linarith
  have hq0 : 0 ≤ (12/5 * kap lam n) ^ (2^(i+1)) := pow_nonneg hQ0 _
  rw [e2]
  set q := (12/5 * kap lam n) ^ (2^(i+1))
  have hc := cost_twist h hM k b1 (by linarith)
  have hd : 9/40 * q / (1 - 9/40 * q) ≤ 251/250 * (9/40 * q) := by
    rw [div_le_iff₀ (by linarith)]; nlinarith
  have hc2 : cost (tau k (2^(i+1)*n)) (2^(i+1)*n) ≤ 552/1000 * q := by linarith
  have sk := h.spec k (2^(i+1)*n) hM
  have g1 := exc_le sk hM (hc2.trans (by linarith))
  have g2 : exc (tau k (2^(i+1)*n)) (2^(i+1)*n) ≤ 3/10 * q := by linarith
  have g3 := pow_le_pow_left₀ (exc_nonneg sk (2^(i+1)*n)) g2 2
  have g4 := exc_double sk hM
  nlinarith [sq_nonneg q]

/-- **Proposition 4.**  The states of a charge `a ≠ 0`.  `P` is the number `Q_*` of the note. -/
theorem charged_trace (h : Charged lam ch tau) (hn : 1 ≤ n) (hk : kap lam n ≤ 1/19) {a : Fin 4} (ha : a ≠ 0)
    {P r : ℝ} (h1 : 12/5 * kap lam n ≤ P) (h2 : ∀ k, cost (tau k n) n ≤ P/2) (h3 : 4 * P ^ 2 ≤ r)
    (h4 : 5 * part (lam (2*n)) (ch (2*n)) a n ≤ r) (hr : r ≤ 1/10) (i : ℕ) :
    part (lam (2*(2^i*n))) (ch (2*(2^i*n))) a (2^i*n) ≤ 1/5 * r ^ (2^i) := by
  have hk0 := kap_nonneg h.strip hn
  have hP0 : 0 ≤ P := by linarith
  have hr0 : 0 ≤ r := le_trans (by positivity) h3
  have hP1 : P ≤ 4/25 := by nlinarith
  have hη : ∀ i k, exc (tau k (2^i*n)) (2*(2^i*n)) ≤ 1/10 * P ^ (2^(i+1)) := by
    intro i k
    cases i with
    | zero =>
      have sk := h.spec k n hn
      have g1 := exc_le sk hn ((h2 k).trans (by linarith))
      have g2 := exc_double sk hn
      have g4 : exc (tau k n) n ≤ 27/100 * P := by linarith [h2 k]
      have g5 := pow_le_pow_left₀ (exc_nonneg sk n) g4 2
      simp only [pow_zero, one_mul, zero_add, pow_one]
      nlinarith [sq_nonneg P]
    | succ i =>
      refine (square h hn hk i k).trans ?_
      have g1 : (12/5 * kap lam n) ^ (2^(i+2)) ≤ P ^ (2^(i+2)) := pow_le_pow_left₀ (by linarith) h1 _
      linarith
  induction i with
  | zero => simp only [pow_zero, one_mul, pow_one]; linarith
  | succ i ih =>
    have hM : 1 ≤ 2^i * n := Nat.mul_pos (Nat.two_pow_pos i) hn
    obtain ⟨a1, a2, a3⟩ := three h.strip hn hk i
    have e1 : 2^(i+1) * n = 2 * (2^i * n) := by ring
    have e2 : r ^ (2^(i+1)) = (r ^ (2^i)) ^ 2 := by rw [← pow_mul, pow_succ]
    have e3 : (12/5 * kap lam n) ^ (2^(i+1)) = ((12/5 * kap lam n) ^ (2^i)) ^ 2 := by rw [← pow_mul, pow_succ]
    have e4 : P ^ (2^(i+1)) = (P ^ 2) ^ (2^i) := by rw [← pow_mul, pow_succ, mul_comm (2^i) 2]
    have hρ1 : r ^ (2^i) ≤ r := pow_le_of_le_one hr0 (by linarith) (Nat.two_pow_pos i).ne'
    have hρ0 : 0 ≤ r ^ (2^i) := pow_nonneg hr0 _
    have hq0 : 0 ≤ P ^ (2^(i+1)) := pow_nonneg hP0 _
    have hQq : (12/5 * kap lam n) ^ (2^(i+1)) ≤ P ^ (2^(i+1)) := pow_le_pow_left₀ (by linarith) h1 _
    have hqr : P ^ (2^(i+1)) ≤ 1/4 * r ^ (2^i) := by
      rw [e4]
      have g1 : (P ^ 2) ^ (2^i) ≤ (1/4 * r) ^ (2^i) := pow_le_pow_left₀ (sq_nonneg _) (by linarith) _
      have g2 : (1/4 * r) ^ (2^i) = (1/4 : ℝ) ^ (2^i) * r ^ (2^i) := mul_pow _ _ _
      have g3 : (1/4 : ℝ) ^ (2^i) ≤ 1/4 := pow_le_of_le_one (by norm_num) (by norm_num) (Nat.two_pow_pos i).ne'
      have g4 := mul_le_mul_of_nonneg_right g3 hρ0
      linarith
    have c0 : (12/5 * kap lam n) ^ (2^i) ≤ 12/95 :=
      (pow_le_of_le_one (by linarith) (by linarith) (Nat.two_pow_pos i).ne').trans (by linarith)
    have hst := charged_step h hM ha (η := 1/10 * P ^ (2^(i+1))) (by linarith) (hη i)
    rw [e1, e2]
    set ρ := r ^ (2^i)
    set q := P ^ (2^(i+1))
    have s2 := h.strip.spec (2*(2^i*n)) (by omega)
    have s4 := h.strip.spec (2*(2*(2^i*n))) (by omega)
    set R := part (lam (2*(2^i*n))) (ch (2*(2^i*n))) a (2^i*n)
    set s := exc (lam (2*(2^i*n))) (2^i*n)
    have hR0 : 0 ≤ R := part_nonneg s2 a _
    have hs0 : 0 ≤ s := exc_nonneg s2 _
    have hs1 : s ≤ 29/1000 := by linarith
    have hsq : s ^ 2 ≤ 51/1000 * q := by
      have := pow_le_pow_left₀ hs0 a1 2
      rw [mul_pow, ← e3] at this
      linarith
    have hs2 : (1 + s) ^ 2 ≤ 106/100 := by nlinarith
    set ε := (cost (lam (2*(2^i*n))) (2*(2^i*n)) + exc (lam (2*(2*(2^i*n)))) (2*(2^i*n))) / 2
    have hε0 : 0 ≤ ε := by
      have := cost_nonneg s2 (show 1 ≤ 2*(2^i*n) by omega)
      have := exc_nonneg s4 (2*(2^i*n))
      simp only [ε]; linarith
    have hε : ε ≤ 41/1000 * ρ := by simp only [ε]; linarith
    have hexp : exp ε ≤ 1 + 42/1000 * ρ := by
      have := exp_small hε0 (by linarith)
      nlinarith
    have hx : 2 * R + 1/2 * s ^ 2 + 1/10 * q * (1 + s) ^ 2 ≤ 433/1000 * ρ := by
      have := mul_le_mul_of_nonneg_left hs2 (show 0 ≤ 1/10 * q by linarith)
      linarith
    have hprod : (2 * R + 1/2 * s ^ 2 + 1/10 * q * (1 + s) ^ 2) * exp ε ≤ (433/1000 * ρ) * (1 + 42/1000 * ρ) :=
      mul_le_mul hx hexp (Real.exp_pos _).le (by linarith)
    have hfin : part (lam (2*(2*(2^i*n)))) (ch (2*(2*(2^i*n)))) a (2^i*n) ≤ 435/1000 * ρ := by nlinarith
    have hd := part_double (ch := ch (2*(2*(2^i*n)))) s4 hM a
    have hp := pow_le_pow_left₀ (part_nonneg (ch := ch (2*(2*(2^i*n)))) s4 a (2^i*n)) hfin 2
    nlinarith [sq_nonneg ρ]

/-- Proposition 4, conclusion: every eigenvalue of the charge `a`, on every circle `2^(i+1) n`. -/
theorem charged (h : Charged lam ch tau) (hn : 1 ≤ n) (hk : kap lam n ≤ 1/19) {a : Fin 4} (ha : a ≠ 0)
    {P r : ℝ} (h1 : 12/5 * kap lam n ≤ P) (h2 : ∀ k, cost (tau k n) n ≤ P/2) (h3 : 4 * P ^ 2 ≤ r)
    (h4 : 5 * part (lam (2*n)) (ch (2*n)) a n ≤ r) (hr : r ≤ 1/10) (i j : ℕ)
    (hj : ch (2*(2^i*n)) (j+1) = a) : (lam (2*(2^i*n)) (j+1) / lam (2*(2^i*n)) 0) ^ n ≤ r := by
  have hM : 1 ≤ 2^i * n := Nat.mul_pos (Nat.two_pow_pos i) hn
  have hr0 : 0 ≤ r := le_trans (by positivity) h3
  have s2 := h.strip.spec (2*(2^i*n)) (by omega)
  have g1 := ratio_le_part (ch := ch (2*(2^i*n))) s2 hM hj
  have g2 := charged_trace h hn hk ha h1 h2 h3 h4 hr i
  have g3 : 0 ≤ r ^ (2^i) := pow_nonneg hr0 _
  have g4 : ((lam (2*(2^i*n)) (j+1) / lam (2*(2^i*n)) 0) ^ n) ^ (2^i) ≤ r ^ (2^i) := by
    rw [← pow_mul, mul_comm n (2^i)]; linarith
  exact (pow_le_pow_iff_left₀ (pow_nonneg (ratio_nonneg s2 j) n) hr0 (Nat.two_pow_pos i).ne').1 g4

end YMR110x
#print axioms YMR110x.neutral
#print axioms YMR110x.charged
