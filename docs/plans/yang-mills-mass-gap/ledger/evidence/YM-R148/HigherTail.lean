import SupportLong

/-! Sufficient same-period conditions. Approximation costs use the
long-cycle probability at zero lag, exactly as in the pair test. -/
set_option autoImplicit false
set_option maxHeartbeats 2700000
noncomputable section
namespace YMR148
open Filter Matrix YM YM.GraphWilson YMR134S YMR134B YMR147
open scoped Topology BigOperators Classical ComplexOrder

variable {s n N : ℕ} {H : Gauge} {A b u v : ℝ}

theorem trace_tail_compare (K : MatrixAt s) (e : Entries K) (N : ℕ)
    (x y : Fin s → ℂ) (h : ∀ i, u*loss A (x i) ≤ v*‖y i‖^2) :
    u*(corr K x N 0 - corr K (clip A ∘ x) N 0) ≤ v*corr K y N 0 := by
  have z : 0 ≤ N := Nat.zero_le _
  rw [left_sum K e x z,left_sum K e (clip A ∘ x) z,left_sum K e y z]
  simp only [← Finset.sum_sub_distrib, Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun l _ => ?_
  rw [← sub_mul,← mul_assoc,← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h i) (joint_nn K e N 0 i l)

theorem tail_compare (hb : 0 ≤ b) (hn : 0 < n) (ha : 0 < A) (f g : Test H n)
    (h : ∀ X, u*loss A (f.f X) ≤ v*‖g.f X‖^2) :
    u * tail b ha f ≤ v * atLag b g 0 := by
  have ht : 1+0+1 ≤ 2*n := by omega
  apply le_of_tendsto_of_tendsto
    (((lag_tends f hb ht).sub (lag_tends (cap ha f) hb ht)).const_mul u)
    ((lag_tends g hb ht).const_mul v)
  exact Eventually.of_forall fun j => trace_tail_compare _ (graph_entries _ _ _ j) (2*n)
    (f.values j) (g.values j) (fun _ => h _)

def residual (f g : Test H n) : Test H n where
  f x := f.f x - g.f x
  cont := f.cont.sub g.cont

theorem approximation_loss {x y : ℂ} (ha : 0 < A) (h : ‖y‖ ≤ A) :
    1 * loss (2*A) x ≤ 4 * ‖x-y‖^2 := by
  rw [one_mul,loss_eq (by positivity)]
  refine max_le ?_ (by positivity)
  have c := norm_sub_norm_le x y
  rcases le_total ‖x‖ (2*A) with p|p
  · nlinarith [norm_nonneg x,sq_nonneg ‖x-y‖]
  · have k : ‖x‖ ≤ 2*‖x-y‖ := by linarith
    nlinarith [norm_nonneg x, sq_nonneg (2*A)]

variable {Γ : Type*} {F : Filter Γ} {β : Γ → ℝ} {N' : Γ → ℕ}
    {f : (r : Γ) → Test H (N' r)}

def Approximable (F : Filter Γ) (β : Γ → ℝ) (n : Γ → ℕ)
    (f : (r : Γ) → Test H (n r)) : Prop :=
  ∀ e : ℝ, 0 < e → ∃ A : ℝ, 0 < A ∧ ∀ᶠ r in F, ∃ g : Test H (n r),
    (∀ X, ‖g.f X‖ ≤ A) ∧ atLag (β r) (residual (f r) g) 0 ≤ e

theorem small_of_approx (hb : ∀ᶠ r in F, 0 ≤ β r) (hn : ∀ᶠ r in F, 0 < N' r)
    (ok : Approximable F β N' f) : SmallTails F β N' f := by
  intro ε he
  obtain ⟨A,ha,good⟩ := ok (ε/4) (by positivity)
  refine ⟨2*A,by positivity,?_⟩
  filter_upwards [hb,hn,good] with r b' n' w
  obtain ⟨g,bound,near⟩ := w
  have step := tail_compare (u := 1) (v := 4) b' n' (A := 2*A) (by positivity)
    (f r) (residual (f r) g) (fun X => approximation_loss ha (bound X))
  linarith only [step,near]

theorem small_of_growth {B : ℝ} (hb : ∀ᶠ r in F, 0 ≤ β r)
    (hn : ∀ᶠ r in F, 0 < N' r) (hp : 0 ≤ B)
    (g : (r : Γ) → Test H (N' r))
    (cost : ∀ᶠ r in F, atLag (β r) (g r) 0 ≤ B)
    (large : ∀ K : ℝ, 0 < K → ∃ A : ℝ, 0 < A ∧
      ∀ᶠ r in F, ∀ X, A < ‖(f r).f X‖ → K*‖(f r).f X‖^2 ≤ ‖(g r).f X‖^2) :
    SmallTails F β N' f := by
  intro ε he
  let K := (B+1)/ε
  have pk : 0 < K := by unfold K; positivity
  obtain ⟨A,ha,good⟩ := large K pk
  refine ⟨A,ha,?_⟩
  filter_upwards [hb,hn,cost,good] with r b' n' upper cut
  have cmp (X) : K*loss A ((f r).f X) ≤ 1*‖(g r).f X‖^2 := by
    rw [loss_eq ha,one_mul]
    rcases le_or_gt ‖(f r).f X‖ A with a|a
    · rw [max_eq_right (by nlinarith [norm_nonneg ((f r).f X)]),mul_zero]
      positivity
    · apply le_trans _ (cut X a)
      exact mul_le_mul_of_nonneg_left
        (max_le (sub_le_self _ (sq_nonneg _)) (sq_nonneg _)) pk.le
  have step := tail_compare b' n' ha (f r) (g r) cmp
  have eq : K*ε = B+1 := div_mul_cancel₀ _ he.ne'
  exact le_of_mul_le_mul_left (by linarith only [step,upper,eq]) pk

#print axioms trace_tail_compare
#print axioms tail_compare
#print axioms approximation_loss
#print axioms small_of_approx
#print axioms small_of_growth
end YMR148
end
