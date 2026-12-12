import EntropyStep

set_option autoImplicit false
set_option maxHeartbeats 1600000

noncomputable section
namespace YMR234
open Finset

variable {q t z : ℝ} {A C : ℕ → ℝ} {N J m : ℕ}

/-- We count backwards from the last observed layer. A(j+1) is the input
information to a step whose output information is A(j). -/
theorem weighted (hq : 0 ≤ q)
    (h : ∀ j < J, A j ≤ q*A (j+1) + 2*(1-q)*C j) :
    A 0 ≤ q^J * A J + 2*(1-q)*(∑ j ∈ range J, q^j*C j) := by
  induction J with
  | zero => simp
  | succ k ih =>
    have base := ih fun j hj => h j (by omega)
    have step := mul_le_mul_of_nonneg_left (h k (by omega)) (pow_nonneg hq k)
    rw [sum_range_succ, pow_succ]
    linarith only [base, step]

theorem repeated (hq : 0 ≤ q)
    (h : ∀ j < N, A (J+j) ≤ q*A (J+j+1) + 2*(1-q)*z) :
    A J ≤ q^N * A (J+N) + 2*(1-q^N)*z := by
  induction N with
  | zero => simp
  | succ k ih =>
    have base := ih fun j hj => h j (by omega)
    have step := mul_le_mul_of_nonneg_left (h k (by omega)) (pow_nonneg hq k)
    rw [pow_succ, ← Nat.add_assoc]
    linarith only [base, step]

/-- The initial information term and both groups of costs. -/
def start (t : ℝ) (m : ℕ) (q : ℝ) (N J : ℕ) :=
  24*t*(2*(m:ℝ))^3*q^(N+J)

def charges (q : ℝ) (N J : ℕ) (C : ℕ → ℝ) :=
  4*(1-q)*(∑ j ∈ range J, q^j*C j) + 4*q^J*(1-q^N)*C J

def budget (t : ℝ) (m : ℕ) (q : ℝ) (N J : ℕ) (C : ℕ → ℝ) :=
  start t m q N J + charges q N J C

/-- Numerical hypotheses only. The intended z is log of the partition ratio.
K is either Step or the sufficient residual test. -/
structure Chain (K : ℝ → ℝ → ℝ → ℝ → ℝ → Prop)
    (t : ℝ) (m : ℕ) (q : ℝ) (N J : ℕ) (z : ℝ) (A C : ℕ → ℝ) : Prop where
  pos : 0 < t
  nonneg : 0 ≤ q
  contraction : q < 1
  affinity : z ≤ 2*A 0
  deletion : A (J+N) ≤ 12*t*(2*(m:ℝ))^3
  varying : ∀ j < J, K t q (C j) (A (j+1)) (A j)
  initial : ∀ j < N, K t q (C J) (A (J+j+1)) (A (J+j))

theorem of_residual (h : Chain ResidualStep t m q N J z A C) :
    Chain Step t m q N J z A C where
  pos := h.pos
  nonneg := h.nonneg
  contraction := h.contraction
  affinity := h.affinity
  deletion := h.deletion
  varying j hj := step_of_residual h.pos (h.varying j hj)
  initial j hj := step_of_residual h.pos (h.initial j hj)

theorem strip_budget (h : Chain Step t m q N J z A C) :
    z ≤ budget t m q N J C := by
  have main := weighted (A := A) (C := C) (J := J) h.nonneg
    fun j hj => information_step h.pos h.contraction.le (h.varying j hj)
  have first := repeated (A := A) (z := C J) (J := J) (N := N) h.nonneg
    fun j hj => information_step h.pos h.contraction.le (h.initial j hj)
  have a := mul_le_mul_of_nonneg_left first (pow_nonneg h.nonneg J)
  have b := mul_le_mul_of_nonneg_left h.deletion
    (mul_nonneg (pow_nonneg h.nonneg J) (pow_nonneg h.nonneg N))
  unfold budget start charges
  rw [pow_add]
  linarith only [main, a, b, h.affinity]

theorem residual_budget (h : Chain ResidualStep t m q N J z A C) :
    z ≤ budget t m q N J C :=
  strip_budget (of_residual h)

#print axioms weighted
#print axioms repeated
#print axioms of_residual
#print axioms strip_budget
#print axioms residual_budget

end YMR234
end
