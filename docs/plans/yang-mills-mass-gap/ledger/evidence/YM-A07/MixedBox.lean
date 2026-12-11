import BoxRules

/-! Mixed boxes on an actual ordered path from a four-cube to its double.
The one-short exchange lemma is imported from the unchanged YM-R56 BoxRules. -/
set_option autoImplicit false
noncomputable section
namespace YMA07
open YMFormal Finset
open scoped BigOperators

abbrev Box := Fin 4 → ℕ
def cube (h : ℕ) : Box := fun _ => h
def volume (x : Box) : ℝ := ∏ i, (x i : ℝ)
def pressure (g : Box → ℝ) (x : Box) : ℝ := g x / volume x

/-- k transverse axes have been doubled. The cost at k doubles axis k next. -/
def path (k : ℕ) : Exps := fun i => if i.val < k then 2 else 1
def pre (i : Fin 4) : Exps := Function.update (path i.val) i 0
def coeff : ℕ → ℝ
  | 0 => 1
  | 1 => 2013/1000
  | 2 => 408/100
  | _ => 838/100

private theorem pre_short (i : Fin 4) : OneShort i (pre i) := by
  fin_cases i <;> constructor
  all_goals first | rfl | (intro k h; fin_cases k <;> simp_all [pre,path,Function.update])

private theorem pre_twos (i : Fin 4) : twos (pre i) = i.val := by
  fin_cases i <;> decide

private theorem pre_step (i : Fin 4) : dbl i (pre i) = path i.val := by
  funext k
  rw [dbl_apply]
  fin_cases i <;> fin_cases k <;> decide

private theorem path_step (i : Fin 4) : dbl i (path i.val) = path (i.val+1) := by
  funext k
  rw [dbl_apply]
  fin_cases i <;> fin_cases k <;> decide

/-- The three intermediate numerical bounds come from the exchange at a one-short box,
not from a purported contraction on the maximum of four costs on an arbitrary cube. -/
theorem mixed_short (G : Exps → ℝ) (nonneg : ∀ i e, 0 ≤ cost G i e)
    (estimate : ∀ i e, cost G i e ≤ 1/9 → cost G i (dbl i e) ≤ 29/50 * cost G i e^2)
    {κ : ℝ} (small : κ ≤ 1/45) (seed : ∀ i, cost G i (shortE i) ≤ κ) :
    ∀ i, cost G i (pre i) ≤ coeff i.val * κ := by
  have hκ : 0 ≤ κ := (nonneg 0 _).trans (seed 0)
  have b0 : ∀ i e, OneShort i e → twos e = 0 → cost G i e ≤ κ := by
    intro i e he ht
    rw [oneShort_twos_zero he ht]
    exact seed i
  have b1 : ∀ i e, OneShort i e → twos e = 1 → cost G i e ≤ 2013/1000*κ := fun i e he ht =>
    (oneShort_step G nonneg estimate (by linarith) b0 i e he ht).trans (by nlinarith)
  have b2 : ∀ i e, OneShort i e → twos e = 2 → cost G i e ≤ 408/100*κ := fun i e he ht =>
    (oneShort_step G nonneg estimate (by linarith) b1 i e he ht).trans (by nlinarith)
  have b3 : ∀ i e, OneShort i e → twos e = 3 → cost G i e ≤ 838/100*κ := fun i e he ht =>
    (oneShort_step G nonneg estimate (by linarith) b2 i e he ht).trans (by nlinarith)
  intro i
  have h := pre_short i
  have t := pre_twos i
  fin_cases i
  · simpa [coeff] using b0 _ _ h t
  · exact b1 _ _ h t
  · exact b2 _ _ h t
  · exact b3 _ _ h t

/-- Each decrement in the pressure telescoping path, prior to division by volume. -/
theorem mixed_cost (G : Exps → ℝ) (nonneg : ∀ i e, 0 ≤ cost G i e)
    (estimate : ∀ i e, cost G i e ≤ 1/9 → cost G i (dbl i e) ≤ 29/50 * cost G i e^2)
    (terminal : ∀ i e, cost G i e ≤ 3/16 → cost G i (dbl i e) ≤ 5/8 * cost G i e^2)
    {κ : ℝ} (small : κ ≤ 1/45) (seed : ∀ i, cost G i (shortE i) ≤ κ) (i : Fin 4) :
    2*G (path i.val) - G (path (i.val+1)) ≤ (5/8)*(coeff i.val)^2*κ^2 := by
  have m := mixed_short G nonneg estimate small seed i
  have hκ : 0 ≤ κ := (nonneg 0 _).trans (seed 0)
  have sz : coeff i.val*κ ≤ 3/16 := by fin_cases i <;> norm_num [coeff] <;> linarith
  have h := terminal i (pre i) (m.trans sz)
  rw [pre_step] at h
  have h2 := pow_le_pow_left₀ (nonneg i (pre i)) m 2
  have eq : cost G i (path i.val) = 2*G (path i.val) - G (path (i.val+1)) := by rw [cost, path_step]
  rw [eq] at h
  nlinarith

def S : ℝ := (coeff 0)^2 + (coeff 1)^2/2 + (coeff 2)^2/4 + (coeff 3)^2/8

theorem constant_bound : S ≤ 15*(21/20:ℝ)^2 ∧
     64*(5/8:ℝ)*15*(21/20:ℝ)^2*(17/16:ℝ)/44^2 < 3/8 := by
  norm_num [S,coeff]

/-- Exact rational audit of the sum, the conservative coefficient, and its slack. -/
theorem exact_constants : S = 31931469/2000000 ∧
    64*(5/8:ℝ)*15*(21/20:ℝ)^2*(17/16:ℝ)/44^2 = 22491/61952 ∧
    (3/8:ℝ) - 22491/61952 = 741/61952 := by
  norm_num [S,coeff]

theorem path_telescopes (G : Exps → ℝ) {κ : ℝ}
    (steps : ∀ i : Fin 4, 2*G (path i.val) - G (path (i.val+1)) ≤ (5/8)*(coeff i.val)^2*κ^2) :
    2*G (path 0) - G (path 4)/8 ≤ (5/8)*S*κ^2 := by
  have h0 := steps 0
  have h1 := steps 1
  have h2 := steps 2
  have h3 := steps 3
  norm_num [S,coeff] at h0 h1 h2 h3 ⊢
  linarith

@[simp] theorem volume_cube (h : ℕ) : volume (cube h) = (h:ℝ)^4 := by
  simp [volume,cube]

private theorem start_path (g : Box → ℝ) (r : ℕ) : atScale g r (path 0) = g (cube (2*r)) := by
  unfold atScale
  apply congrArg g
  funext i
  simp [path,cube,Nat.mul_comm]

private theorem end_path (g : Box → ℝ) (r : ℕ) : atScale g r (path 4) = g (cube (4*r)) := by
  unfold atScale
  apply congrArg g
  funext i
  simp [path,cube,i.isLt,Nat.mul_comm]

/-- The scalar gauge input at the fixed coupling comprises the cost contraction,
terminal contraction and four initial short-side costs, at the scale r. -/
structure ScaleCosts (g : Box → ℝ) (r : ℕ) (κ : ℝ) : Prop where
  nonneg : ∀ i e, 0 ≤ cost (atScale g r) i e
  estimate : ∀ i e, cost (atScale g r) i e ≤ 1/9 →
    cost (atScale g r) i (dbl i e) ≤ 29/50 * cost (atScale g r) i e ^ 2
  terminal : ∀ i e, cost (atScale g r) i e ≤ 3/16 →
    cost (atScale g r) i (dbl i e) ≤ 5/8 * cost (atScale g r) i e ^ 2
  small : κ ≤ 1/45
  seed : ∀ i, cost (atScale g r) i (shortE i) ≤ κ

theorem cube_drop (g : Box → ℝ) {r : ℕ} (hr : 0 < r) {κ : ℝ} (H : ScaleCosts g r κ) :
    2*(2*(r:ℝ))^4*(pressure g (cube (2*r)) - pressure g (cube (4*r))) ≤ (5/8)*S*κ^2 := by
  have h := path_telescopes (atScale g r) (mixed_cost _ H.nonneg H.estimate H.terminal H.small H.seed)
  rw [start_path,end_path] at h
  have hp : (r:ℝ) ≠ 0 := by exact_mod_cast hr.ne'
  rw [show 2*(2*(r:ℝ))^4*(pressure g (cube (2*r)) - pressure g (cube (4*r))) =
      2*g (cube (2*r)) - g (cube (4*r))/8 by
    simp only [pressure,volume_cube,Nat.cast_mul,Nat.cast_ofNat]
    field_simp
    ring]
  exact h

#print axioms mixed_short
#print axioms mixed_cost
#print axioms exact_constants
#print axioms constant_bound
#print axioms cube_drop
end YMA07
end
