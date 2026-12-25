import DetChain
/-!
# YM-R110xw: a stack of plaquettes inserts the center flip

* `stack β a b`: the function `exp (-2 β Σ a0 (U_p))` of copy 0; the sum runs over the plaquettes `p` in the plane of the
  directions 0, 1 at the point `(a, b)` of the cell and over all points of the small torus.  To multiply the Wilson weight by this
  function is to change the sign of these plaquettes.
* `stack_twist`: if the place of the detector on the circle is such that these plaquettes lie at the place `-1` of the direction 1,
  the function inserts the kernel of the steps without a function with the center symmetry `flip` in copy 0 at the end.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 400000
set_option synthInstance.maxSize 4000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110x.Det
open MeasureTheory Filter Topology Set YMR110x.Win
open scoped BigOperators

/-! ### Two general facts -/

/-- The weight of the steps, if `z` in one step gives the factor `F`. -/
theorem wgt_one {Ω Γ : Type} [Mul Ω] (κ : Ω × Γ → Ω → ℝ) (z : Ω) (F : Ω → Γ → Ω → ℝ)
    (hF : ∀ a g b, κ (a, g) (z * b) = κ (a, g) b * F a g b) {n : ℕ} (u : Ω) (p : Inn Ω Γ n) (v : Ω) (r₀ : Fin (n+1)) :
    wgt κ u p v * F (fr u p.1 r₀) (p.2 r₀) (nx p.1 v r₀) =
      ∏ r : Fin (n+1), κ (fr u p.1 r, p.2 r) (if r = r₀ then z * nx p.1 v r else nx p.1 v r) := by
  have h1 : wgt κ u p v = κ (fr u p.1 r₀, p.2 r₀) (nx p.1 v r₀) *
      ∏ r ∈ Finset.univ.erase r₀, κ (fr u p.1 r, p.2 r) (nx p.1 v r) :=
    (Finset.mul_prod_erase Finset.univ (fun r => κ (fr u p.1 r, p.2 r) (nx p.1 v r)) (Finset.mem_univ r₀)).symm
  have h2 : ∏ r : Fin (n+1), κ (fr u p.1 r, p.2 r) (if r = r₀ then z * nx p.1 v r else nx p.1 v r) =
      κ (fr u p.1 r₀, p.2 r₀) (z * nx p.1 v r₀) * ∏ r ∈ Finset.univ.erase r₀, κ (fr u p.1 r, p.2 r) (nx p.1 v r) := by
    refine (Finset.mul_prod_erase Finset.univ (fun r => κ (fr u p.1 r, p.2 r) (if r = r₀ then z * nx p.1 v r else nx p.1 v r))
      (Finset.mem_univ r₀)).symm.trans ?_
    refine congrArg₂ (· * ·) (congrArg _ (if_pos rfl)) (Finset.prod_congr rfl fun r hr => congrArg _ ?_)
    exact if_neg (Finset.ne_of_mem_erase hr)
  rw [h1, h2, hF]
  ring

section Links
variable {K : ℕ} {M : Fin 3 → ℕ} [∀ i, NeZero (M i)] {l m : ℕ} [NeZero l] (hl : l = 1 * ((m+1)+(m+1)))

/-- The links in the direction 0 of the field of a window. -/
theorem fld_time (p : Inn (SK K M) (TK K M) m) {t : ZMod l} (ht : t.val < m+1) (k : Fin K) (s : Slice M) :
    fld hl p k (pt t s, 0) = p.2 ⟨t.val, ht⟩ k s := by
  have h : (path hl (un1 p) t).2 k s = p.2 ⟨t.val, ht⟩ k s := by rw [fld_at hl p ht]
  exact h

/-- The links in the other directions of the field of a window. -/
theorem fld_space (p : Inn (SK K M) (TK K M) m) {t : ZMod l} (ht : t.val < m+1) (k : Fin K) (s : Slice M) (j : Fin 3) :
    fld hl p k (pt t s, j.succ) = fr 1 p.1 ⟨t.val, ht⟩ k (s, j) := by
  have h : (path hl (un1 p) t).1 k (s, j) = fr 1 p.1 ⟨t.val, ht⟩ k (s, j) := by rw [fld_at hl p ht]
  exact h
end Links

/-! ### The center symmetry in one step -/

section Step
variable {y l : ℕ} [NeZero y] [NeZero l] {β : ℝ}

/-- The links that the center symmetry changes. -/
theorem sum_flip (F : Slice ![y, l, l] × Fin 3 → ℝ) :
    ∑ p : Slice ![y, l, l] × Fin 3, (if p.2 = 0 ∧ p.1 0 = -1 then F p else 0) = ∑ c : ZMod l × ZMod l, F (sl (-1) c, 0) := by
  rw [Fintype.sum_prod_type]
  have h1 : ∀ s : Slice ![y, l, l], (∑ j : Fin 3, if j = 0 ∧ s 0 = -1 then F (s, j) else 0) = if s 0 = -1 then F (s, 0) else 0 := by
    intro s
    have e1 : (if (1 : Fin 3) = 0 ∧ s 0 = -1 then F (s, 1) else 0) = 0 := if_neg fun h => absurd h.1 (by decide)
    have e2 : (if (2 : Fin 3) = 0 ∧ s 0 = -1 then F (s, 2) else 0) = 0 := if_neg fun h => absurd h.1 (by decide)
    rw [Fin.sum_univ_three, e1, e2, add_zero, add_zero]
    by_cases h : s 0 = -1
    · rw [if_pos h]; exact if_pos ⟨rfl, h⟩
    · rw [if_neg h]; exact if_neg fun h' => h h'.2
  refine (Finset.sum_congr rfl fun s _ => h1 s).trans ?_
  rw [← (slE (m := y) (l := l)).sum_comp, Fintype.sum_prod_type]
  have h2 : ∀ b : ZMod y, (∑ c : ZMod l × ZMod l, if (slE (b, c) : Slice ![y, l, l]) 0 = -1 then F (slE (b, c), 0) else 0) =
      if b = -1 then ∑ c : ZMod l × ZMod l, F (sl b c, 0) else 0 := by
    intro b
    change (∑ c : ZMod l × ZMod l, if b = -1 then F (sl b c, 0) else 0) = _
    split_ifs
    · rfl
    · simp
  refine (Finset.sum_congr rfl fun b _ => h2 b).trans ?_
  rw [Finset.sum_ite_eq' Finset.univ (-1 : ZMod y) fun b => ∑ c : ZMod l × ZMod l, F (sl b c, 0)]
  simp

theorem dis_flip1 (V X : Space ![y, l, l]) : dis V (flip X) = dis V X +
    2 * ∑ c : ZMod l × ZMod l, a0 (X (sl (-1) c, 0) * (V (sl (-1) c, 0))⁻¹) := by
  have h1 : ∀ p : Slice ![y, l, l] × Fin 3, 1 - a0 (flip X p * (V p)⁻¹) =
      (1 - a0 (X p * (V p)⁻¹)) + if p.2 = 0 ∧ p.1 0 = -1 then 2 * a0 (X p * (V p)⁻¹) else 0 := by
    intro p
    change 1 - a0 (cf ![y, l, l] p * X p * (V p)⁻¹) = _
    unfold cf
    split_ifs with h
    · rw [mul_assoc, a0_neg]; ring
    · rw [one_mul, add_zero]
  unfold dis
  rw [Finset.sum_congr rfl fun p _ => h1 p, Finset.sum_add_distrib, sum_flip fun p => 2 * a0 (X p * (V p)⁻¹), ← Finset.mul_sum]

/-- The factor of the plaquettes of a step that the center symmetry changes. -/
def fac (β : ℝ) (V : Space ![y, l, l]) (g : Tim ![y, l, l]) (W : Space ![y, l, l]) : ℝ :=
  Real.exp (-(2*β) * ∑ c : ZMod l × ZMod l, a0 (g (sl (-1) c) * W (sl (-1) c, 0) * (g (sl (-1 + 1) c))⁻¹ * (V (sl (-1) c, 0))⁻¹))

theorem stepw_flip1 (V : Space ![y, l, l]) (g : Tim ![y, l, l]) (W : Space ![y, l, l]) :
    stepw β (V, g) (flip W) = stepw β (V, g) W * fac β V g W := by
  change wt β V * wt β (flip W) * Real.exp (-β * dis V (gact g (flip W))) = wt β V * wt β W * Real.exp (-β * dis V (gact g W)) * _
  rw [wt_flip, gact_flip, dis_flip1]
  have h1 : ∀ c : ZMod l × ZMod l, gact g W (sl (-1) c, 0) = g (sl (-1) c) * W (sl (-1) c, 0) * (g (sl (-1 + 1) c))⁻¹ := fun c => by
    change g (sl (-1) c) * W (sl (-1) c, 0) * (g (sl (-1) c + e3 0))⁻¹ = _
    rw [sl_step]
  simp only [h1]
  unfold fac
  rw [mul_assoc (wt β V * wt β W), ← Real.exp_add]
  congr 2
  ring

variable {K : ℕ}

/-- The center symmetry in copy 0, as an element of the group of the slices. -/
def z0 (K y l : ℕ) : SK (K+1) ![y, l, l] := Fin.cons (α := fun _ => Space ![y, l, l]) (cf ![y, l, l]) fun _ => 1

theorem z0_zero (W : SK (K+1) ![y, l, l]) : (z0 K y l * W) 0 = flip (W 0) := rfl
theorem z0_succ (W : SK (K+1) ![y, l, l]) (k : Fin K) : (z0 K y l * W) k.succ = W k.succ := one_mul (W k.succ)
theorem z0_z0 (W : SK (K+1) ![y, l, l]) : z0 K y l * (z0 K y l * W) = W := by
  funext k
  refine Fin.cases ?_ (fun k => ?_) k
  · exact flip_flip (W 0)
  · rw [z0_succ, z0_succ]

theorem stepK_sym (V : SK (K+1) ![y, l, l]) (g : TK (K+1) ![y, l, l]) (W : SK (K+1) ![y, l, l]) :
    stepK β (z0 K y l * V, g) (z0 K y l * W) = stepK β (V, g) W := by
  unfold stepK
  rw [Fin.prod_univ_succ, Fin.prod_univ_succ]
  have h1 : stepw β ((z0 K y l * V, g).1 0, (z0 K y l * V, g).2 0) ((z0 K y l * W) 0) = stepw β ((V, g).1 0, (V, g).2 0) (W 0) :=
    stepw_flip (V 0) (g 0) (W 0)
  have h2 : ∀ k : Fin K, stepw β ((z0 K y l * V, g).1 k.succ, (z0 K y l * V, g).2 k.succ) ((z0 K y l * W) k.succ) =
      stepw β ((V, g).1 k.succ, (V, g).2 k.succ) (W k.succ) := fun k => by
    change stepw β ((z0 K y l * V) k.succ, g k.succ) ((z0 K y l * W) k.succ) = stepw β (V k.succ, g k.succ) (W k.succ)
    rw [z0_succ, z0_succ]
  rw [h1, Finset.prod_congr rfl fun k _ => h2 k]

theorem stepK_flip1 (V : SK (K+1) ![y, l, l]) (g : TK (K+1) ![y, l, l]) (W : SK (K+1) ![y, l, l]) :
    stepK β (V, g) (z0 K y l * W) = stepK β (V, g) W * fac β (V 0) (g 0) (W 0) := by
  unfold stepK
  rw [Fin.prod_univ_succ, Fin.prod_univ_succ]
  have h1 : stepw β ((V, g).1 0, (V, g).2 0) ((z0 K y l * W) 0) = stepw β (V 0, g 0) (W 0) * fac β (V 0) (g 0) (W 0) :=
    stepw_flip1 (V 0) (g 0) (W 0)
  have h2 : ∀ k : Fin K, stepw β ((V, g).1 k.succ, (V, g).2 k.succ) ((z0 K y l * W) k.succ) =
      stepw β ((V, g).1 k.succ, (V, g).2 k.succ) (W k.succ) := fun k => by rw [z0_succ]
  rw [h1, Finset.prod_congr rfl fun k _ => h2 k]
  ring
end Step

section Stack
variable {K y l m : ℕ} [NeZero y] [NeZero l] {β : ℝ}

/-- The change of the sign of the plaquettes of copy 0 in the plane of the directions 0, 1 at the point `(a, b)` of the cell, as a
function of the fields. -/
def stack (β : ℝ) (a b : ℕ) (U : FK (K+1) (sd l ![l, l, l])) : ℝ :=
  Real.exp (-(2*β) * ∑ c : ZMod l × ZMod l, a0 (plaq (U 0) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1))

theorem stack_cont (β : ℝ) (a b : ℕ) : Continuous (stack (K := K) (l := l) β a b) :=
  Real.continuous_exp.comp (continuous_const.mul (continuous_finsetSum _ fun _ _ =>
    continuous_a0.comp ((continuous_plaq _ 0 1).comp (continuous_apply 0))))

theorem stack_bd (β : ℝ) (a b : ℕ) : ∃ c, ∀ U, |stack (K := K) (l := l) β a b U| ≤ c := by
  refine ⟨Real.exp (2 * |β| * ∑ _c : ZMod l × ZMod l, (1:ℝ)), fun U => ?_⟩
  unfold stack
  rw [abs_of_pos (Real.exp_pos _), Real.exp_le_exp]
  refine (le_abs_self _).trans ?_
  rw [abs_mul, abs_neg, abs_mul, abs_two]
  refine mul_le_mul_of_nonneg_left ((Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun c _ => abs_a0_le _)) (by positivity)

theorem plaq_at {n : ℕ} (U : Field (sd n ![y, l, l])) (a : ZMod n) (b : ZMod y) (c : ZMod l × ZMod l) :
    plaq U (pt a (sl b c)) 0 1 = U (pt a (sl b c), 0) * U (pt (a+1) (sl b c), 1) * (U (pt a (sl (b+1) c), 0))⁻¹ *
      (U (pt a (sl b c), 1))⁻¹ := by
  have h1 : pt a (sl b c) + e 0 = pt (a+1) (sl b c) := pt_step a (sl b c)
  have h2 : pt a (sl b c) + e 1 = pt a (sl (b+1) c) := (pt_step' a (sl b c) 0).trans (by rw [sl_step])
  unfold plaq
  rw [h1, h2]

variable (hl : l = 1 * ((m+1)+(m+1)))

/-- The function `stack` at the place of the detector, as a function of the links of the window. -/
theorem stack_fac {a b : ℕ} (ha : 1 ≤ a) (ha' : a < m) (hb' : b < m) (u v : SK (K+1) ![y, l, l])
    (p : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m) (r₀ : Fin (m+1)) (hr : r₀.val = a) :
    wf hl (atB (-1 - ((b : ℕ) : ZMod y)) (stack β a b)) p = fac β (fr u p.1 r₀ 0) (p.2 r₀ 0) (nx p.1 v r₀ 0) := by
  have hl' : l = (m+1)+(m+1) := by rw [hl, Nat.one_mul]
  have va : ((a : ℕ) : ZMod l).val = a := ZMod.val_cast_of_lt (by omega)
  have va1 : (((a : ℕ) : ZMod l) + 1).val = a + 1 := by
    rw [← Nat.cast_one, ← Nat.cast_add]; exact ZMod.val_cast_of_lt (by omega)
  have vb : ((b : ℕ) : ZMod l).val = b := ZMod.val_cast_of_lt (by omega)
  have vb1 : (((b : ℕ) : ZMod l) + 1).val = b + 1 := by
    rw [← Nat.cast_one, ← Nat.cast_add]; exact ZMod.val_cast_of_lt (by omega)
  have B1 : (-1 - ((b : ℕ) : ZMod y)) + ((b : ℕ) : ZMod y) = -1 := by ring
  have B2 : (-1 - ((b : ℕ) : ZMod y)) + ((b + 1 : ℕ) : ZMod y) = -1 + 1 := by push_cast; ring
  have ha0 : ((a : ℕ) : ZMod l).val < m + 1 := by rw [va]; omega
  have ha1 : (((a : ℕ) : ZMod l) + 1).val < m + 1 := by rw [va1]; omega
  -- the steps
  have i0 : (⟨((a : ℕ) : ZMod l).val, ha0⟩ : Fin (m+1)) = r₀ := Fin.ext (va.trans hr.symm)
  have i2 : r₀ = (⟨a - 1, by omega⟩ : Fin m).succ := Fin.ext (hr.trans (show a = a - 1 + 1 by omega))
  have i3 : (⟨(((a : ℕ) : ZMod l) + 1).val, ha1⟩ : Fin (m+1)) = (⟨a, ha'⟩ : Fin m).succ := Fin.ext (by rw [Fin.val_succ]; exact va1)
  have i4 : r₀ = (⟨a, ha'⟩ : Fin m).castSucc := Fin.ext hr
  have t0 : ∀ s, fld hl p 0 (pt ((a : ℕ) : ZMod l) s, 0) = p.2 r₀ 0 s := fun s => by
    rw [fld_time hl p ha0 0 s, i0]
  have t1 : ∀ s, fld hl p 0 (pt ((a : ℕ) : ZMod l) s, 1) = fr u p.1 r₀ 0 (s, 0) := fun s => by
    refine (fld_space hl p ha0 0 s 0).trans ?_
    rw [i0, i2, fr_succ, fr_succ]
  have t2 : ∀ s, fld hl p 0 (pt (((a : ℕ) : ZMod l) + 1) s, 1) = nx p.1 v r₀ 0 (s, 0) := fun s => by
    refine (fld_space hl p ha1 0 s 0).trans ?_
    rw [i3, i4, fr_succ, nx_cast]
  -- the plaquettes
  have hs : ∀ c : ZMod l × ZMod l, plaq (rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p 0))
      (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1 = p.2 r₀ 0 (sl (-1) c) * nx p.1 v r₀ 0 (sl (-1) c, 0) *
        (p.2 r₀ 0 (sl (-1 + 1) c))⁻¹ * (fr u p.1 r₀ 0 (sl (-1) c, 0))⁻¹ := by
    intro c
    have q1 : rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p 0) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c), 0) =
        p.2 r₀ 0 (sl (-1) c) := by rw [rdS_at, vb, B1]; exact t0 _
    have q2 : rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p 0) (pt (((a : ℕ) : ZMod l) + 1) (sl ((b : ℕ) : ZMod l) c), 1) =
        nx p.1 v r₀ 0 (sl (-1) c, 0) := by rw [rdS_at, vb, B1]; exact t2 _
    have q3 : rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p 0) (pt ((a : ℕ) : ZMod l) (sl (((b : ℕ) : ZMod l) + 1) c), 0) =
        p.2 r₀ 0 (sl (-1 + 1) c) := by rw [rdS_at, vb1, B2]; exact t0 _
    have q4 : rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p 0) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c), 1) =
        fr u p.1 r₀ 0 (sl (-1) c, 0) := by rw [rdS_at, vb, B1]; exact t1 _
    rw [plaq_at, q1, q2, q3, q4]
  have e : wf hl (atB (-1 - ((b : ℕ) : ZMod y)) (stack β a b)) p = Real.exp (-(2*β) * ∑ c : ZMod l × ZMod l,
      a0 (plaq (rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p 0)) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1)) := rfl
  rw [e, Finset.sum_congr rfl fun c _ => congrArg a0 (hs c)]
  rfl

/-- **The stack of plaquettes inserts the center symmetry.** -/
theorem stack_twist (hβ : 0 ≤ β) {a b : ℕ} (ha : 1 ≤ a) (ha' : a < m) (hb' : b < m) (u v : SK (K+1) ![y, l, l]) :
    kerE hl β (atB (-1 - ((b : ℕ) : ZMod y)) (stack β a b)) u v =
      winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l]) (stepK β)
        (fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => 1) u (z0 K y l * v) := by
  refine winK_twist (stepK_good hβ) (z0 K y l) stepK_sym (⟨a, by omega⟩ : Fin (m+1)) (fun u p v => ?_) u v
  rw [stack_fac hl ha ha' hb' u v p ⟨a, by omega⟩ rfl]
  exact wgt_one (stepK β) (z0 K y l) (fun V g W => fac β (V 0) (g 0) (W 0)) stepK_flip1 u p v ⟨a, by omega⟩
end Stack
end YMR110x.Det
#print axioms YMR110x.Det.stack_twist
