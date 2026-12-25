import DetTension
/-!
# YM-R110yb, part 1: one detector on the circle, without a marked copy

`detector` (YM-R110xw) flips a stack of plaquettes in copy 0.  Here the function `f` is the mean over all copies of these flips, and the
flux is in all copies.  So nothing marks a copy, and `O` can be a function that is invariant under permutations of the copies.  The
difference `O - c f` may be given as a sum of two parts, each with its own integral over the box `(l, l, l, l)`.

* `stackAt β a b k`: the change of the sign of the stack in copy `k`;  `stackMean`: the mean over `k`;
* **`detector_mean`**: `(1 + 2 c) λ₁^((K+1) h) ≤ λ₀^((K+1) h) + 2 (I4(e₁) λ₀'^((K+1) l))^(1/4) + 2 (I4(e₂) λ₀'^((K+1) l))^(1/4)`;
* `detector_mean_flux`, `detector_mean_tension`: the energy of the flux, as in `DetTension.lean`, with `(K+1) h` in the place of `h`.
-/
set_option autoImplicit false
set_option maxHeartbeats 1600000
set_option synthInstance.maxHeartbeats 400000
set_option synthInstance.maxSize 4000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110x.Det
open MeasureTheory Filter Topology Set YMR110x.Win
open scoped BigOperators

/-! ### The center symmetry in copy `k` -/

section Step
variable {K y l : ℕ} [NeZero y] [NeZero l] {β : ℝ}

/-- The center symmetry in copy `k`, as an element of the group of the slices. -/
def zs (y l : ℕ) (k : Fin K) : SK K ![y, l, l] := fun j => if j = k then cf ![y, l, l] else 1

theorem zs_same (k : Fin K) (W : SK K ![y, l, l]) : (zs y l k * W) k = flip (W k) := by
  change (if k = k then cf ![y, l, l] else 1) * W k = flip (W k)
  rw [if_pos rfl]; rfl

theorem zs_ne {j k : Fin K} (h : j ≠ k) (W : SK K ![y, l, l]) : (zs y l k * W) j = W j := by
  change (if j = k then cf ![y, l, l] else 1) * W j = W j
  rw [if_neg h, one_mul]

theorem stepK_symk (k : Fin K) (V : SK K ![y, l, l]) (g : TK K ![y, l, l]) (W : SK K ![y, l, l]) :
    stepK β (zs y l k * V, g) (zs y l k * W) = stepK β (V, g) W := by
  unfold stepK
  refine Finset.prod_congr rfl fun j _ => ?_
  change stepw β ((zs y l k * V) j, g j) ((zs y l k * W) j) = stepw β (V j, g j) (W j)
  by_cases h : j = k
  · subst h; rw [zs_same, zs_same]; exact stepw_flip (V j) (g j) (W j)
  · rw [zs_ne h, zs_ne h]

theorem stepK_flipk (k : Fin K) (V : SK K ![y, l, l]) (g : TK K ![y, l, l]) (W : SK K ![y, l, l]) :
    stepK β (V, g) (zs y l k * W) = stepK β (V, g) W * fac β (V k) (g k) (W k) := by
  have h1 : ∀ j, stepw β (V j, g j) ((zs y l k * W) j) = stepw β (V j, g j) (W j) * if j = k then fac β (V j) (g j) (W j) else 1 := by
    intro j
    by_cases h : j = k
    · subst h; rw [zs_same, if_pos rfl]; exact stepw_flip1 (V j) (g j) (W j)
    · rw [zs_ne h, if_neg h, mul_one]
  change ∏ j, stepw β (V j, g j) ((zs y l k * W) j) = (∏ j, stepw β (V j, g j) (W j)) * _
  rw [Finset.prod_congr rfl fun j _ => h1 j, Finset.prod_mul_distrib,
    Finset.prod_ite_eq' Finset.univ k fun j => fac β (V j) (g j) (W j), if_pos (Finset.mem_univ k)]
end Step

/-! ### The stack in copy `k` -/

section Stack
variable {K y l m : ℕ} [NeZero y] [NeZero l] {β : ℝ}

/-- The change of the sign of the plaquettes of copy `k` in the plane of the directions 0, 1 at the point `(a, b)` of the cell, as a
function of the fields. -/
def stackAt (β : ℝ) (a b : ℕ) (k : Fin K) (U : FK K (sd l ![l, l, l])) : ℝ :=
  Real.exp (-(2*β) * ∑ c : ZMod l × ZMod l, a0 (plaq (U k) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1))

theorem stackAt_cont (β : ℝ) (a b : ℕ) (k : Fin K) : Continuous (stackAt (l := l) β a b k) :=
  Real.continuous_exp.comp (continuous_const.mul (continuous_finsetSum _ fun _ _ =>
    continuous_a0.comp ((continuous_plaq _ 0 1).comp (continuous_apply k))))

theorem stackAt_bd (β : ℝ) (a b : ℕ) (k : Fin K) : ∃ c, ∀ U, |stackAt (l := l) β a b k U| ≤ c := by
  refine ⟨Real.exp (2 * |β| * ∑ _c : ZMod l × ZMod l, (1:ℝ)), fun U => ?_⟩
  unfold stackAt
  rw [abs_of_pos (Real.exp_pos _), Real.exp_le_exp]
  refine (le_abs_self _).trans ?_
  rw [abs_mul, abs_neg, abs_mul, abs_two]
  refine mul_le_mul_of_nonneg_left ((Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun c _ => abs_a0_le _)) (by positivity)

variable (hl : l = 1 * ((m+1)+(m+1)))

theorem stackAt_fac {a b : ℕ} (ha : 1 ≤ a) (ha' : a < m) (hb' : b < m) (k : Fin K) (u v : SK K ![y, l, l])
    (p : Inn (SK K ![y, l, l]) (TK K ![y, l, l]) m) (r₀ : Fin (m+1)) (hr : r₀.val = a) :
    wf hl (atB (-1 - ((b : ℕ) : ZMod y)) (stackAt β a b k)) p = fac β (fr u p.1 r₀ k) (p.2 r₀ k) (nx p.1 v r₀ k) := by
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
  have t0 : ∀ s, fld hl p k (pt ((a : ℕ) : ZMod l) s, 0) = p.2 r₀ k s := fun s => by
    rw [fld_time hl p ha0 k s, i0]
  have t1 : ∀ s, fld hl p k (pt ((a : ℕ) : ZMod l) s, 1) = fr u p.1 r₀ k (s, 0) := fun s => by
    refine (fld_space hl p ha0 k s 0).trans ?_
    rw [i0, i2, fr_succ, fr_succ]
  have t2 : ∀ s, fld hl p k (pt (((a : ℕ) : ZMod l) + 1) s, 1) = nx p.1 v r₀ k (s, 0) := fun s => by
    refine (fld_space hl p ha1 k s 0).trans ?_
    rw [i3, i4, fr_succ, nx_cast]
  -- the plaquettes
  have hs : ∀ c : ZMod l × ZMod l, plaq (rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p k))
      (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1 = p.2 r₀ k (sl (-1) c) * nx p.1 v r₀ k (sl (-1) c, 0) *
        (p.2 r₀ k (sl (-1 + 1) c))⁻¹ * (fr u p.1 r₀ k (sl (-1) c, 0))⁻¹ := by
    intro c
    have q1 : rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p k) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c), 0) =
        p.2 r₀ k (sl (-1) c) := by rw [rdS_at, vb, B1]; exact t0 _
    have q2 : rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p k) (pt (((a : ℕ) : ZMod l) + 1) (sl ((b : ℕ) : ZMod l) c), 1) =
        nx p.1 v r₀ k (sl (-1) c, 0) := by rw [rdS_at, vb, B1]; exact t2 _
    have q3 : rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p k) (pt ((a : ℕ) : ZMod l) (sl (((b : ℕ) : ZMod l) + 1) c), 0) =
        p.2 r₀ k (sl (-1 + 1) c) := by rw [rdS_at, vb1, B2]; exact t0 _
    have q4 : rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p k) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c), 1) =
        fr u p.1 r₀ k (sl (-1) c, 0) := by rw [rdS_at, vb, B1]; exact t1 _
    rw [plaq_at, q1, q2, q3, q4]
  have e : wf hl (atB (-1 - ((b : ℕ) : ZMod y)) (stackAt β a b k)) p = Real.exp (-(2*β) * ∑ c : ZMod l × ZMod l,
      a0 (plaq (rdS l (-1 - ((b : ℕ) : ZMod y)) (fld hl p k)) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1)) := rfl
  rw [e, Finset.sum_congr rfl fun c _ => congrArg a0 (hs c)]
  rfl

/-- **The stack of plaquettes in copy `k` inserts the center symmetry of this copy.** -/
theorem stackAt_twist (hβ : 0 ≤ β) {a b : ℕ} (ha : 1 ≤ a) (ha' : a < m) (hb' : b < m) (k : Fin K) (u v : SK K ![y, l, l]) :
    kerE hl β (atB (-1 - ((b : ℕ) : ZMod y)) (stackAt β a b k)) u v =
      winK (muK K ![y, l, l]) (gaK K ![y, l, l]) (stepK β)
        (fun _ : Inn (SK K ![y, l, l]) (TK K ![y, l, l]) m => 1) u (zs y l k * v) := by
  refine winK_twist (stepK_good hβ) (zs y l k) (stepK_symk k) (⟨a, by omega⟩ : Fin (m+1)) (fun u p v => ?_) u v
  rw [stackAt_fac hl ha ha' hb' k u v p ⟨a, by omega⟩ rfl]
  exact wgt_one (stepK β) (zs y l k) (fun V g W => fac β (V k) (g k) (W k)) (stepK_flipk k) u p v ⟨a, by omega⟩

include hl in
theorem stackAt_cell {a b : ℕ} (ha : 1 ≤ a) (ha' : a < m) (hb : 1 ≤ b) (hb' : b < m) (k : Fin K) :
    InCell (m+1) (stackAt (l := l) β a b k) := by
  intro U V hUV
  have va : ((a : ℕ) : ZMod l).val = a := ZMod.val_cast_of_lt (by omega)
  have va1 : (((a : ℕ) : ZMod l) + 1).val = a + 1 := by
    rw [← Nat.cast_one, ← Nat.cast_add]; exact ZMod.val_cast_of_lt (by omega)
  have vb : ((b : ℕ) : ZMod l).val = b := ZMod.val_cast_of_lt (by omega)
  have vb1 : (((b : ℕ) : ZMod l) + 1).val = b + 1 := by
    rw [← Nat.cast_one, ← Nat.cast_add]; exact ZMod.val_cast_of_lt (by omega)
  have ne : ∀ {t : ZMod l} {r : ℕ}, t.val = r → 1 ≤ r → t ≠ 0 := fun h1 h2 h3 => by
    rw [h3, ZMod.val_zero] at h1; omega
  have A0 : ((a : ℕ) : ZMod l).val < m + 1 := by rw [va]; omega
  have A1 : (((a : ℕ) : ZMod l) + 1).val < m + 1 := by rw [va1]; omega
  have B0 : ((b : ℕ) : ZMod l).val < m + 1 := by rw [vb]; omega
  have B1 : (((b : ℕ) : ZMod l) + 1).val < m + 1 := by rw [vb1]; omega
  have hs : ∀ c : ZMod l × ZMod l, plaq (U k) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1 =
      plaq (V k) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1 := fun c => by
    rw [plaq_at, plaq_at, hUV k _ _ c 0 A0 B0 (Or.inl rfl) (Or.inr (ne vb hb)),
      hUV k _ _ c 1 A1 B0 (Or.inr (ne va1 (by omega))) (Or.inl rfl),
      hUV k _ _ c 0 A0 B1 (Or.inl rfl) (Or.inr (ne vb1 (by omega))),
      hUV k _ _ c 1 A0 B0 (Or.inr (ne va ha)) (Or.inl rfl)]
  unfold stackAt
  rw [Finset.sum_congr rfl fun c _ => congrArg a0 (hs c)]

/-- The mean over the copies. -/
def stackMean (β : ℝ) (a b : ℕ) (U : FK K (sd l ![l, l, l])) : ℝ := (K : ℝ)⁻¹ * ∑ k, stackAt β a b k U

theorem stacks_cont (β : ℝ) (a b : ℕ) (s : Finset (Fin K)) : Continuous fun U => ∑ k ∈ s, stackAt (l := l) β a b k U :=
  continuous_finsetSum _ fun k _ => stackAt_cont β a b k

theorem stacks_bd (β : ℝ) (a b : ℕ) (s : Finset (Fin K)) : ∃ c, ∀ U, |∑ k ∈ s, stackAt (l := l) β a b k U| ≤ c :=
  ⟨∑ k ∈ s, (stackAt_bd (l := l) β a b k).choose, fun U =>
    (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun k _ => (stackAt_bd β a b k).choose_spec U)⟩
end Stack

/-! ### The detector -/

section Main
variable {K y l m : ℕ} [NeZero y] [NeZero l] {β : ℝ}

theorem atB_bd {B : ZMod y} {e : FK K (sd l ![l, l, l]) → ℝ} (h : ∃ c, ∀ U, |e U| ≤ c) : ∃ c, ∀ U, |atB B e U| ≤ c :=
  h.imp fun _ h _ => h _

theorem kerE_BK (hβ : 0 ≤ β) (hl : l = 1 * ((m+1)+(m+1))) (B : ZMod y) {e : FK K (sd l ![l, l, l]) → ℝ} (hm : Measurable e)
    (hb : ∃ c, ∀ U, |e U| ≤ c) : BK (kerE (M := ![y, l, l]) hl β (atB B e)) :=
  winK_BK (stepK_good hβ) (wf_BM hl (atB_meas B hm) (atB_bd hb))

theorem kerE_lin (hβ : 0 ≤ β) (hl : l = 1 * ((m+1)+(m+1))) (B : ZMod y) {e e' : FK K (sd l ![l, l, l]) → ℝ} (hm : Measurable e)
    (hb : ∃ c, ∀ U, |e U| ≤ c) (hm' : Measurable e') (hb' : ∃ c, ∀ U, |e' U| ≤ c) (a a' : ℝ) (u v : SK K ![y, l, l]) :
    kerE (M := ![y, l, l]) hl β (atB B fun U => a * e U + a' * e' U) u v =
      a * kerE (M := ![y, l, l]) hl β (atB B e) u v + a' * kerE (M := ![y, l, l]) hl β (atB B e') u v :=
  winK_lin (μ := muK K ![y, l, l]) (γ := gaK K ![y, l, l]) (stepK_good hβ) (wf_BM hl (atB_meas B hm) (atB_bd hb))
    (wf_BM hl (atB_meas B hm') (atB_bd hb')) a a' u v

/-- The flips of the copies in `s`, in a state that is odd in every copy. -/
theorem qf_stacks (hβ : 0 ≤ β) (hl : l = 1 * ((m+1)+(m+1))) {a b : ℕ} (ha : 1 ≤ a) (ha' : a < m) (hb' : b < m)
    {φ : SK K ![y, l, l] → ℝ} (hφ : BM φ) (hodd : ∀ k v, φ (zs y l k * v) = -φ v) (s : Finset (Fin K)) :
    qf (muK K ![y, l, l]) φ (kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) fun U => ∑ k ∈ s, stackAt β a b k U)) =
      -(s.card : ℝ) * qf (muK K ![y, l, l]) φ (winK (muK K ![y, l, l]) (gaK K ![y, l, l]) (stepK β)
        fun _ : Inn (SK K ![y, l, l]) (TK K ![y, l, l]) m => 1) := by
  classical
  induction s using Finset.induction_on with
  | empty =>
    have m0 : Measurable fun _ : FK K (sd l ![l, l, l]) => (0:ℝ) := measurable_const
    have b0 : ∃ c, ∀ _ : FK K (sd l ![l, l, l]), |(0:ℝ)| ≤ c := ⟨0, fun _ => by simp⟩
    have h1 : kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) fun U : FK K (sd l ![l, l, l]) =>
        ∑ k ∈ (∅ : Finset (Fin K)), stackAt β a b k U) = fun u v =>
          0 * kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) fun _ : FK K (sd l ![l, l, l]) => (0:ℝ)) u v +
          0 * kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) fun _ : FK K (sd l ![l, l, l]) => (0:ℝ)) u v := by
      funext u v
      rw [← kerE_lin hβ hl _ m0 b0 m0 b0]
      refine congrArg (fun E => kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) E) u v) (funext fun U => ?_)
      rw [Finset.sum_empty]; ring
    rw [h1, qf_lin (kerE_BK hβ hl _ m0 b0) (kerE_BK hβ hl _ m0 b0) hφ, Finset.card_empty]
    push_cast; ring
  | insert k s hk ih =>
    have m1 := (stackAt_cont (l := l) β a b k).measurable
    have b1 := stackAt_bd (l := l) β a b k
    have m2 := (stacks_cont (l := l) β a b s).measurable
    have b2 := stacks_bd (l := l) β a b s
    have h1 : kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) fun U : FK K (sd l ![l, l, l]) =>
        ∑ k ∈ insert k s, stackAt β a b k U) = fun u v =>
          1 * kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) (stackAt β a b k)) u v +
          1 * kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) fun U => ∑ k ∈ s, stackAt β a b k U) u v := by
      funext u v
      rw [← kerE_lin hβ hl _ m1 b1 m2 b2]
      refine congrArg (fun E => kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) E) u v) (funext fun U => ?_)
      rw [Finset.sum_insert hk]; ring
    have h2 := qf_odd (μ := muK K ![y, l, l]) (φ := φ) (zs y l k) (hodd k) (stackAt_twist hl hβ ha ha' hb' k)
    rw [h1, qf_lin (kerE_BK hβ hl _ m1 b1) (kerE_BK hβ hl _ m2 b2) hφ, h2, ih, Finset.card_insert_of_notMem hk]
    push_cast; ring

theorem stackMean_meas (β : ℝ) (a b : ℕ) : Measurable (stackMean (K := K) (l := l) β a b) :=
  ((stacks_cont β a b Finset.univ).measurable).const_mul _

theorem stackMean_bd (β : ℝ) (a b : ℕ) : ∃ c, ∀ U, |stackMean (K := K) (l := l) β a b U| ≤ c := by
  obtain ⟨c, hc⟩ := stacks_bd (l := l) β a b (Finset.univ : Finset (Fin K))
  refine ⟨|(K : ℝ)⁻¹| * c, fun U => ?_⟩
  unfold stackMean
  rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hc U) (abs_nonneg _)

theorem detector_mean_aux (hβ : 0 ≤ β) (hl : l = 1 * ((m+1)+(m+1))) {n₂ y' : ℕ} [NeZero y'] (hy : y = 1 * ((m+1)+(n₂+1)))
    (hy' : y' = 1 * ((n₂+1)+(n₂+1))) {a b : ℕ} (ha : 1 ≤ a) (ha' : a < m) (hb' : b < m)
    {O e₁ e₂ : FK (K+1) (sd l ![l, l, l]) → ℝ} (hOm : Measurable O) (h0 : ∀ U, 0 ≤ O U) (h1 : ∀ U, O U ≤ 1) {c : ℝ}
    (he : ∀ U, O U - c * stackMean β a b U = e₁ U + e₂ U) (m1 : Measurable e₁) (b1 : ∃ c, ∀ U, |e₁ U| ≤ c) (i1 : InCell (m+1) e₁)
    (m2 : Measurable e₂) (b2 : ∃ c, ∀ U, |e₂ U| ≤ c) (i2 : InCell (m+1) e₂) {ι₀ ι₁ ι₂ : Type} {lam₀ : ι₀ → ℝ} {lam₁ : ι₁ → ℝ}
    {lam₂ : ι₂ → ℝ} {top₀ : ι₀} {top₁ : ι₁} {top₂ : ι₂} (H₀ : Reads (Abox l 1 β) y lam₀ top₀)
    (H₁ : Reads (Abox l (-1) β) y lam₁ top₁) (H₂ : Reads (Abox l 1 β) y' lam₂ top₂) :
    (1 + 2*c) * lam₁ top₁ ^ ((K+1)*(m+1)) ≤ lam₀ top₀ ^ ((K+1)*(m+1)) +
      2 * ((I4 β e₁ * lam₂ top₂ ^ ((K+1)*l)) ^ ((1:ℝ)/4) + (I4 β e₂ * lam₂ top₂ ^ ((K+1)*l)) ^ ((1:ℝ)/4)) := by
  have hgood := stepK_good (K := K+1) (M := ![y, l, l]) hβ
  have hOb : ∃ d, ∀ U, |O U| ≤ d := ⟨1, fun U => abs_le.2 ⟨by linarith [h0 U], h1 U⟩⟩
  have mf := stackMean_meas (K := K+1) (l := l) β a b
  have bf := stackMean_bd (K := K+1) (l := l) β a b
  obtain ⟨B, hB⟩ : ∃ B : ZMod y, B = -1 - ((b : ℕ) : ZMod y) := ⟨_, rfl⟩
  have bone : BM fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => (1:ℝ) := ⟨stronglyMeasurable_const, 1, fun _ => by simp⟩
  have k₁ := winK_BK (μ := muK (K+1) ![y, l, l]) (γ := gaK (K+1) ![y, l, l]) hgood bone
  have kO := kerE_BK hβ hl B hOm hOb
  have kf := kerE_BK hβ hl B mf bf
  -- the state
  obtain ⟨⟨φ₁, c₁, s₁, n₁, t₁⟩, -⟩ := sector hβ (Or.inr rfl) H₁
  have hφ : BM fun u : SK (K+1) ![y, l, l] => ∏ k, φ₁ (u k) := prod_BM (φ := fun _ => φ₁) fun _ => c₁
  have hφ1 : ∫ v : SK (K+1) ![y, l, l], (∏ k, φ₁ (v k)) ^ 2 ∂muK (K+1) ![y, l, l] = 1 := by
    have e0 : ∀ v : SK (K+1) ![y, l, l], (∏ k, φ₁ (v k)) ^ 2 = (∏ k, φ₁ (v k)) * ∏ k, φ₁ (v k) := fun v => sq _
    refine (integral_congr_ae (Eventually.of_forall e0)).trans ((int_prod (fun _ => φ₁) fun _ => φ₁).trans
      (Finset.prod_eq_one fun k _ => ?_))
    exact (integral_congr_ae (Eventually.of_forall fun u => (sq (φ₁ u)).symm)).trans n₁
  have hodd : ∀ (k : Fin (K+1)) (v : SK (K+1) ![y, l, l]), ∏ j, φ₁ ((zs y l k * v) j) = -∏ j, φ₁ (v j) := by
    intro k v
    have e1 : ∀ j, φ₁ ((zs y l k * v) j) = φ₁ (v j) * if j = k then -1 else 1 := by
      intro j
      by_cases h : j = k
      · subst h; rw [zs_same, s₁, if_pos rfl]; ring
      · rw [zs_ne h, if_neg h, mul_one]
    rw [Finset.prod_congr rfl fun j _ => e1 j, Finset.prod_mul_distrib, Finset.prod_ite_eq' Finset.univ k fun _ => (-1:ℝ),
      if_pos (Finset.mem_univ k)]
    ring
  -- the steps without a function
  have T1 := one_prod (K := K+1) (M := ![y, l, l]) hβ (φs := fun _ => φ₁) (fun _ => c₁) m
  have T1' : ∏ _k : Fin (K+1), ∫ u, φ₁ u * (op (spm ![y, l, l]) (ker β))^[m+1] φ₁ u ∂spm ![y, l, l] = lam₁ top₁ ^ ((K+1)*(m+1)) := by
    rw [Finset.prod_congr rfl fun _ _ => t₁ (m+1), Finset.prod_const, Finset.card_univ, Fintype.card_fin, ← pow_mul,
      Nat.mul_comm (m+1) (K+1)]
  have hk0 : ∀ u v : Space ![y, l, l], 0 ≤ ker β u v := fun u v =>
    mul_nonneg (mul_nonneg (wt_pos u).le (wt_pos v).le) (integral_nonneg fun _ => (Real.exp_pos _).le)
  have T2 := one_prod (K := K+1) (M := ![y, l, l]) hβ (φs := fun _ v => |φ₁ v|) (fun _ => abs_BM c₁) m
  have T2' : ∏ _k : Fin (K+1), ∫ u, |φ₁ u| * (op (spm ![y, l, l]) (ker β))^[m+1] (fun v => |φ₁ v|) u ∂spm ![y, l, l] ≤
      lam₀ top₀ ^ ((K+1)*(m+1)) := by
    calc ∏ _k : Fin (K+1), ∫ u, |φ₁ u| * (op (spm ![y, l, l]) (ker β))^[m+1] (fun v => |φ₁ v|) u ∂spm ![y, l, l] ≤
          ∏ _k : Fin (K+1), lam₀ top₀ ^ (m+1) := by
          refine Finset.prod_le_prod (fun k _ => integral_nonneg fun u => mul_nonneg (abs_nonneg _) ((abs_nonneg _).trans
            (iter_abs (ker_good (M := ![y, l, l]) hβ) hk0 (abs_BM c₁) (abs_BM c₁) (fun v => by rw [abs_abs]) (m+1) u)))
            fun k _ => ?_
          exact sector_abs hβ (Or.inr rfl) H₀ c₁ s₁ n₁ (m+1)
      _ = lam₀ top₀ ^ ((K+1)*(m+1)) := by
          rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin, ← pow_mul, Nat.mul_comm (m+1) (K+1)]
  have ea : (fun u : SK (K+1) ![y, l, l] => |∏ k, φ₁ (u k)|) = fun u => ∏ k, |φ₁ (u k)| := funext fun u => Finset.abs_prod _ _
  -- the mean of the stacks
  have T3 : qf (muK (K+1) ![y, l, l]) (fun u => ∏ k, φ₁ (u k)) (kerE (M := ![y, l, l]) hl β (atB B (stackMean β a b))) =
      -qf (muK (K+1) ![y, l, l]) (fun u => ∏ k, φ₁ (u k)) (winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l]) (stepK β)
        fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => 1) := by
    have ms := (stacks_cont (l := l) β a b (Finset.univ : Finset (Fin (K+1)))).measurable
    have bs := stacks_bd (l := l) β a b (Finset.univ : Finset (Fin (K+1)))
    have e1 : kerE (M := ![y, l, l]) hl β (atB B (stackMean (K := K+1) β a b)) = fun u v =>
        ((K+1 : ℕ) : ℝ)⁻¹ * kerE (M := ![y, l, l]) hl β (atB B fun U : FK (K+1) (sd l ![l, l, l]) => ∑ k, stackAt β a b k U) u v +
          0 * kerE (M := ![y, l, l]) hl β (atB B fun U : FK (K+1) (sd l ![l, l, l]) => ∑ k, stackAt β a b k U) u v := by
      funext u v
      rw [← kerE_lin hβ hl B ms bs ms bs]
      refine congrArg (fun E => kerE (M := ![y, l, l]) hl β (atB B E) u v) (funext fun U => ?_)
      unfold stackMean; ring
    have e2 := qf_stacks hβ hl ha ha' hb' hφ hodd (Finset.univ : Finset (Fin (K+1)))
    rw [← hB] at e2
    rw [e1, qf_lin (kerE_BK hβ hl B ms bs) (kerE_BK hβ hl B ms bs) hφ, e2, Finset.card_univ, Fintype.card_fin]
    have hK : ((K+1 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.2 (Nat.succ_ne_zero K)
    field_simp
    ring
  -- the function `1 - 2 O`
  have T4 : ∀ u v, |1 * winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l]) (stepK β)
      (fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => (1:ℝ)) u v +
      (-2) * kerE (M := ![y, l, l]) hl β (atB B O) u v| ≤ winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l]) (stepK β)
        (fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => (1:ℝ)) u v := by
    intro u v
    have bO := wf_BM (K := K+1) (M := ![y, l, l]) hl (atB_meas B hOm) (atB_bd hOb)
    have h2 : ∀ p, |1 * (1:ℝ) + (-2) * wf hl (atB B O) p| ≤ 1 := fun p => by
      have p0 : 0 ≤ wf hl (atB B O) p := h0 _
      have p1 : wf hl (atB B O) p ≤ 1 := h1 _
      rw [abs_le]; constructor <;> linarith
    have h3 := winK_dom hgood (μ := muK (K+1) ![y, l, l]) (γ := gaK (K+1) ![y, l, l]) (lin_BM bone bO 1 (-2)) (a := 1) h2 u v
    have h4 := winK_lin (μ := muK (K+1) ![y, l, l]) (γ := gaK (K+1) ![y, l, l]) hgood bone bO 1 (-2) u v
    exact (congrArg abs h4.symm).trans_le (h3.trans (le_of_eq (one_mul _)))
  -- the function `O - c f`
  have T5 : ∀ u v, kerE (M := ![y, l, l]) hl β (atB B fun U => O U - c * stackMean β a b U) u v =
      1 * kerE (M := ![y, l, l]) hl β (atB B O) u v + (-c) * kerE (M := ![y, l, l]) hl β (atB B (stackMean β a b)) u v := by
    intro u v
    rw [← kerE_lin hβ hl B hOm hOb mf bf]
    exact congrArg (fun E => kerE (M := ![y, l, l]) hl β (atB B E) u v) (funext fun U => by ring)
  have T5' : kerE (M := ![y, l, l]) hl β (atB B fun U => O U - c * stackMean β a b U) = fun u v =>
      1 * kerE (M := ![y, l, l]) hl β (atB B e₁) u v + 1 * kerE (M := ![y, l, l]) hl β (atB B e₂) u v := by
    funext u v
    rw [← kerE_lin hβ hl B m1 b1 m2 b2]
    exact congrArg (fun E => kerE (M := ![y, l, l]) hl β (atB B E) u v) (funext fun U => by rw [he U]; ring)
  have T6 := quad_bound hβ hl hy hy' m1 b1 i1 B H₂ hφ hφ1
  have T6' := quad_bound hβ hl hy hy' m2 b2 i2 B H₂ hφ hφ1
  have T7 := split_abs (μ := muK (K+1) ![y, l, l]) hφ k₁ kO kf c T5 T4 T3
  rw [T5', qf_lin (kerE_BK hβ hl B m1 b1) (kerE_BK hβ hl B m2 b2) hφ, one_mul, one_mul] at T7
  have T8 : (1 + 2*c) * qf (muK (K+1) ![y, l, l]) (fun u => ∏ k, φ₁ (u k)) (winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l])
      (stepK β) fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => (1:ℝ)) ≤
      qf (muK (K+1) ![y, l, l]) (fun u => ∏ k, |φ₁ (u k)|) (winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l])
        (stepK β) fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => (1:ℝ)) +
      2 * (qf (muK (K+1) ![y, l, l]) (fun u => ∏ k, φ₁ (u k)) (kerE (M := ![y, l, l]) hl β (atB B e₁)) +
        qf (muK (K+1) ![y, l, l]) (fun u => ∏ k, φ₁ (u k)) (kerE (M := ![y, l, l]) hl β (atB B e₂))) := by
    rw [← ea]; exact T7
  have T9 := T8.trans (add_le_add (T2.trans_le T2') (mul_le_mul_of_nonneg_left (add_le_add T6 T6') (by norm_num : (0:ℝ) ≤ 2)))
  exact (congrArg (fun t => (1 + 2*c) * t) (T1.trans T1').symm).trans_le T9
end Main

/-- The integral over the box (l, l, l, l) of the four reflected copies is not negative. -/
theorem I4_nn {β : ℝ} (hβ : 0 ≤ β) {K h l : ℕ} [NeZero l] (hl : l = 2 * h) (hh : 0 < h) {e : FK K (sd l ![l, l, l]) → ℝ}
    (hm : Measurable e) (hb : ∃ c, ∀ U, |e U| ≤ c) (hc : InCell h e) : 0 ≤ I4 β e := by
  obtain ⟨m, rfl⟩ : ∃ m, h = m + 1 := ⟨h - 1, by omega⟩
  have hl' : l = 1 * ((m+1)+(m+1)) := by omega
  rw [I4_eq hl' hβ hm hb hc]
  exact hs_nonneg

/-- **One detector on the circle, without a marked copy.** -/
theorem detector_mean {β : ℝ} (hβ : 0 ≤ β) {K h l y : ℕ} [NeZero l] (hl : l = 2 * h) (hy : h < y) {a b : ℕ} (ha : 1 ≤ a)
    (ha' : a + 2 ≤ h) (hb' : b + 2 ≤ h) {O e₁ e₂ : FK (K+1) (sd l ![l, l, l]) → ℝ} (hOm : Measurable O) (h0 : ∀ U, 0 ≤ O U)
    (h1 : ∀ U, O U ≤ 1) {c : ℝ} (he : ∀ U, O U - c * stackMean β a b U = e₁ U + e₂ U) (m1 : Measurable e₁)
    (b1 : ∃ c, ∀ U, |e₁ U| ≤ c) (i1 : InCell h e₁) (m2 : Measurable e₂) (b2 : ∃ c, ∀ U, |e₂ U| ≤ c) (i2 : InCell h e₂)
    {ι₀ ι₁ ι₂ : Type} {lam₀ : ι₀ → ℝ} {lam₁ : ι₁ → ℝ} {lam₂ : ι₂ → ℝ} {top₀ : ι₀} {top₁ : ι₁} {top₂ : ι₂}
    (H₀ : Reads (Abox l 1 β) y lam₀ top₀) (H₁ : Reads (Abox l (-1) β) y lam₁ top₁)
    (H₂ : Reads (Abox l 1 β) (2*y - l) lam₂ top₂) :
    (1 + 2*c) * lam₁ top₁ ^ ((K+1)*h) ≤ lam₀ top₀ ^ ((K+1)*h) +
      2 * ((I4 β e₁ * lam₂ top₂ ^ ((K+1)*l)) ^ ((1:ℝ)/4) + (I4 β e₂ * lam₂ top₂ ^ ((K+1)*l)) ^ ((1:ℝ)/4)) := by
  obtain ⟨m, rfl⟩ : ∃ m, h = m + 1 := ⟨h - 1, by omega⟩
  haveI : NeZero y := ⟨by omega⟩
  haveI : NeZero (2*y - l) := ⟨by omega⟩
  exact detector_mean_aux hβ (by omega) (n₂ := y - (m+1) - 1) (by omega) (by omega) ha (by omega) (by omega) hOm h0 h1 he
    m1 b1 i1 m2 b2 i2 H₀ H₁ H₂

/-! ### The energy of the flux -/

section Flux
open Real
variable {β : ℝ} {K h l : ℕ}

theorem relErr_eq (h0 : Strip (Abox l 1 β)) (hl : l = 2 * h) {y : ℕ} {I : ℝ} (hI : 0 ≤ I) :
    0 ≤ relErr h0 K y I ∧ (I * h0.topv (2*y - l) ^ ((K+1)*l)) ^ ((1:ℝ)/4) = relErr h0 K y I * h0.topv y ^ ((K+1)*h) := by
  have p0 := h0.topv_pos y
  have p2 := h0.topv_pos (2*y - l)
  set L0 := h0.topv y
  set L2 := h0.topv (2*y - l)
  have hA : 0 ≤ I * L2 ^ ((K+1)*l) := mul_nonneg hI (pow_nonneg p2.le _)
  have pN : 0 < L0 ^ ((K+1)*h) := pow_pos p0 _
  have hq : relErr h0 K y I = (I * L2 ^ ((K+1)*l)) ^ ((1:ℝ)/4) / L0 ^ ((K+1)*h) := by
    change (I * L2 ^ ((K+1)*l) / L0 ^ (2*((K+1)*l))) ^ ((1:ℝ)/4) = _
    rw [div_rpow hA (pow_nonneg p0.le _)]
    congr 1
    have e1 : 2*((K+1)*l) = ((K+1)*h) * 4 := by rw [hl]; ring
    have h6 := pow_rpow_inv_natCast pN.le (show (4:ℕ) ≠ 0 by norm_num)
    rw [e1, pow_mul, show ((1:ℝ)/4) = (((4:ℕ) : ℝ))⁻¹ by norm_num]
    exact h6
  exact ⟨by rw [hq]; exact div_nonneg (rpow_nonneg hA _) pN.le, ((eq_div_iff pN.ne').1 hq).symm⟩

/-- **The energy of the flux on one circle, from one detector without a marked copy.** -/
theorem detector_mean_flux (hβ : 0 ≤ β) [NeZero l] (hl : l = 2 * h) (h0 : Strip (Abox l 1 β)) (h1 : Strip (Abox l (-1) β)) {y : ℕ}
    (hy : h < y) {a b : ℕ} (ha : 1 ≤ a) (ha' : a + 2 ≤ h) (hb' : b + 2 ≤ h) {O e₁ e₂ : FK (K+1) (sd l ![l, l, l]) → ℝ}
    (hOm : Measurable O) (o0 : ∀ U, 0 ≤ O U) (o1 : ∀ U, O U ≤ 1) {c : ℝ} (hc : 0 ≤ c)
    (he : ∀ U, O U - c * stackMean β a b U = e₁ U + e₂ U) (m1 : Measurable e₁) (b1 : ∃ c, ∀ U, |e₁ U| ≤ c) (i1 : InCell h e₁)
    (m2 : Measurable e₂) (b2 : ∃ c, ∀ U, |e₂ U| ≤ c) (i2 : InCell h e₂) :
    log ((1 + 2*c) / (1 + 2 * (relErr h0 K y (I4 β e₁) + relErr h0 K y (I4 β e₂)))) ≤ ((K+1)*h : ℕ) * fluxE h0 h1 y := by
  obtain ⟨ι₀, lam₀, top₀, H₀⟩ := h0.spec y (by omega)
  obtain ⟨ι₁, lam₁, top₁, H₁⟩ := h1.spec y (by omega)
  obtain ⟨ι₂, lam₂, top₂, H₂⟩ := h0.spec (2*y - l) (by omega)
  have hd := detector_mean hβ hl hy ha ha' hb' hOm o0 o1 he m1 b1 i1 m2 b2 i2 H₀ H₁ H₂
  rw [← h0.topv_eq (by omega) H₀, ← h1.topv_eq (by omega) H₁, ← h0.topv_eq (by omega) H₂] at hd
  have p0 := h0.topv_pos y
  have p1 := h1.topv_pos y
  obtain ⟨q1, r1⟩ := relErr_eq (K := K) (y := y) h0 hl (I4_nn hβ hl (by omega) m1 b1 i1)
  obtain ⟨q2, r2⟩ := relErr_eq (K := K) (y := y) h0 hl (I4_nn hβ hl (by omega) m2 b2 i2)
  rw [r1, r2] at hd
  have h2 : (1 + 2*c) * h1.topv y ^ ((K+1)*h) ≤
      (1 + 2 * (relErr h0 K y (I4 β e₁) + relErr h0 K y (I4 β e₂))) * h0.topv y ^ ((K+1)*h) := hd.trans (le_of_eq (by ring))
  have h3 : (1 + 2*c) / (1 + 2 * (relErr h0 K y (I4 β e₁) + relErr h0 K y (I4 β e₂))) ≤ (h0.topv y / h1.topv y) ^ ((K+1)*h) := by
    rw [div_pow, div_le_div_iff₀ (by linarith) (pow_pos p1 _)]
    linarith
  have h4 := log_le_log (div_pos (by linarith) (by linarith)) h3
  rw [log_pow] at h4
  exact h4

/-- **From one detector without a marked copy to a string tension.** -/
theorem detector_mean_tension (hβ : 0 ≤ β) [NeZero l] (hl : l = 2 * h) (h0 : Strip (Abox l 1 β)) (h1 : Strip (Abox l (-1) β))
    (hk : cost (Abox l 1 β) (3*l) (6*l) ≤ 84/10000) (i j : ℕ) {a b : ℕ} (ha : 1 ≤ a) (ha' : a + 2 ≤ h) (hb' : b + 2 ≤ h)
    {O e₁ e₂ : FK (K+1) (sd l ![l, l, l]) → ℝ} (hOm : Measurable O) (o0 : ∀ U, 0 ≤ O U) (o1 : ∀ U, O U ≤ 1) {c : ℝ} (hc : 0 ≤ c)
    (he : ∀ U, O U - c * stackMean β a b U = e₁ U + e₂ U) (m1 : Measurable e₁) (b1 : ∃ c, ∀ U, |e₁ U| ≤ c) (i1 : InCell h e₁)
    (m2 : Measurable e₂) (b2 : ∃ c, ∀ U, |e₂ U| ≤ c) (i2 : InCell h e₂) :
    2^j * (log ((1 + 2*c) / (1 + 2 * (relErr h0 K (2^i * (3*l)) (I4 β e₁) + relErr h0 K (2^i * (3*l)) (I4 β e₂)))) / ((K+1)*h : ℕ) -
      2/3 * flDelta i / ((2^i * (3*l) : ℕ) : ℝ)) ≤ fluxE h0 h1 (2^j * (2^i * (3*l))) := by
  have hy : h < 2^i * (3*l) := lt_of_lt_of_le (by omega) (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos i))
  have h2 := detector_mean_flux hβ hl h0 h1 hy ha ha' hb' hOm o0 o1 hc he m1 b1 i1 m2 b2 i2
  have hh : (0:ℝ) < ((K+1)*h : ℕ) := by exact_mod_cast Nat.mul_pos (Nat.succ_pos K) (show 0 < h by omega)
  have h3 := flux_linear h0 h1 (show 1 ≤ l by omega) hk i j
  refine le_trans (mul_le_mul_of_nonneg_left (sub_le_sub_right ?_ _) (by positivity)) h3
  rw [div_le_iff₀ hh]
  exact h2.trans (le_of_eq (mul_comm _ _))
end Flux
end YMR110x.Det
#print axioms YMR110x.Det.detector_mean
#print axioms YMR110x.Det.detector_mean_flux
#print axioms YMR110x.Det.detector_mean_tension
