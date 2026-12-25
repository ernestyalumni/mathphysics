import DetCell
/-!
# YM-R110xw: from the power of one detector to the integral over the box (l, l, l, l)

`e` is a function of `K` fields on the box with the sides `l, l, l, l`, `l = 2 h`, that depends only on the links of the cell
`[0, h] × [0, h] × (small torus)` that do not lie on the sides of the cell (`InCell`).

* `rfS`: the reflection of the direction 1;  `rdS l B`: the links at the places `B, …, B + l - 1` of the direction 1.
* `I4 β e`: the integral over the box with the sides `l, l, l, l`, class `false`, of the product of the four reflected copies
  of `e`.
* `chain_bound`: the closed chain of `k = 2 i + 2` kernels `S Sᵀ` on the circle `y`, where `S` is the insertion of `e` at any place
  `B` of the circle, is at most `(I4 β e)^(k/2)` times the square root of the partition function of the box with the sides
  `2 (y - h), k l` for `K` copies.  The proof reads the same integral in the direction 1 and uses the inequality of Cauchy and
  Schwarz there; no chessboard estimate is used.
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

/-! ### The direction 1 -/

section Maps
variable {n m l l' : ℕ}

/-- The reflection `b ↦ -b` of the direction 1.  A link in this direction is read backwards. -/
def rfS (U : Field (sd n ![m, l, l])) : Field (sd n ![m, l, l]) := swF (rfT (swF U))

/-- The links at the places `B, …, B + l' - 1` of the direction 1 as a field with the period `l'` in this direction. -/
def rdS (l' : ℕ) (B : ZMod m) (U : Field (sd n ![m, l, l])) : Field (sd n ![l', l, l]) := swF (rdT l' B (swF U))

theorem rfS_one (U : Field (sd n ![m, l, l])) (a : ZMod n) (b : ZMod m) (c : ZMod l × ZMod l) :
    rfS U (pt a (sl b c), 1) = (U (pt a (sl (-b - 1) c), 1))⁻¹ := rfl

theorem rfS_ne (U : Field (sd n ![m, l, l])) (a : ZMod n) (b : ZMod m) (c : ZMod l × ZMod l) {i : Fin 4} (hi : i ≠ 1) :
    rfS U (pt a (sl b c), i) = U (pt a (sl (-b) c), i) := by
  fin_cases i
  · rfl
  · exact absurd rfl hi
  · rfl
  · rfl

theorem rdS_at (B : ZMod m) (U : Field (sd n ![m, l, l])) (a : ZMod n) (b : ZMod l') (c : ZMod l × ZMod l) (i : Fin 4) :
    rdS l' B U (pt a (sl b c), i) = U (pt a (sl (B + ((b.val : ℕ) : ZMod m)) c), i) := by
  change U (pt a (sl (B + ((b.val : ℕ) : ZMod m)) c), sw (sw i)) = _
  rw [sw_sw]

theorem rfS_meas : Measurable (rfS (n := n) (m := m) (l := l)) := swF_meas.comp (rfT_meas.comp swF_meas)
theorem rdS_meas (B : ZMod m) : Measurable (rdS (n := n) (m := m) (l := l) l' B) := swF_meas.comp ((rdT_meas B).comp swF_meas)

theorem com_read {y : ℕ} (A : ZMod n) (B : ZMod y) (U : Field (sd y ![n, l, l])) :
    rdS l' B (rdT l' A (swF U)) = rdT l' A (swF (rdT l' B U)) := fext4 fun a b c i => by fin_cases i <;> rfl

theorem com_rdS_rfT (B : ZMod m) (W : Field (sd n ![m, l, l])) : rdS l' B (rfT W) = rfT (rdS l' B W) :=
  fext4 fun a b c i => by fin_cases i <;> rfl

theorem com_rdT_rfS (A : ZMod n) (U : Field (sd n ![m, l, l])) : rdT l' A (rfS U) = rfS (rdT l' A U) :=
  fext4 fun a b c i => by fin_cases i <;> rfl

theorem com_rfT_rfS (U : Field (sd n ![m, l, l])) : rfT (rfS U) = rfS (rfT U) := fext4 fun a b c i => by fin_cases i <;> rfl
end Maps

/-! ### Functions of a cell -/

section Cell
variable {K l : ℕ} [NeZero l] {β : ℝ} {h : ℕ} {e : FK K (sd l ![l, l, l]) → ℝ}

/-- `e` depends only on the links of the cell `[0, h] × [0, h] × (small torus)` that do not lie on the sides of the cell. -/
def InCell (h : ℕ) (e : FK K (sd l ![l, l, l]) → ℝ) : Prop := ∀ U V : FK K (sd l ![l, l, l]),
  (∀ (k : Fin K) (a b : ZMod l) (c : ZMod l × ZMod l) (i : Fin 4), a.val < h → b.val < h → (i = 0 ∨ a ≠ 0) → (i = 1 ∨ b ≠ 0) →
    U k (pt a (sl b c), i) = V k (pt a (sl b c), i)) → e U = e V

theorem ag_at {M : Fin 3 → ℕ} {U V : Field (sd l M)} (hUV : Ag0 h U V) {t : ZMod l} (ht : t.val < h) (s : Slice M) {i : Fin 4}
    (hi : i = 0 ∨ t ≠ 0) : U (pt t s, i) = V (pt t s, i) := by
  revert hi
  refine Fin.cases (fun _ => (hUV t s ht).1) (fun j hj => (hUV t s ht).2 (hj.resolve_left (Fin.succ_ne_zero j)) j) i

/-- The detector at the place `B` of a circle. -/
def atB {y : ℕ} (B : ZMod y) (e : FK K (sd l ![l, l, l]) → ℝ) (U : FK K (sd l ![y, l, l])) : ℝ := e (cw (rdS l B) U)

theorem atB_meas {y : ℕ} (B : ZMod y) (hem : Measurable e) : Measurable (atB B e) := hem.comp (cw_meas (rdS_meas B))

theorem atB_dep {y : ℕ} (B : ZMod y) (he : InCell h e) : Dep0 h (atB B e) := by
  intro U V hUV
  refine he _ _ fun k a b c i ha _ h0 _ => ?_
  change rdS l B (U k) _ = rdS l B (V k) _
  rw [rdS_at, rdS_at]
  exact ag_at (hUV k) ha _ h0

/-- The product of `k` detectors and of their reflections in a row of cells in the direction 1. -/
def rowF (k n H : ℕ) (e : FK K (sd l ![l, l, l]) → ℝ) (V : FK K (sd l ![n, l, l])) : ℝ := colF k n H e (cw swF V)

theorem swap_ag {n : ℕ} {V V' : Field (sd l ![n, l, l])} (hV : Ag0 h V V') (a : ZMod n) {b : ZMod l} (c : ZMod l × ZMod l)
    {i : Fin 4} (hb : b.val < h) (hi : i = 1 ∨ b ≠ 0) : swF V (pt a (sl b c), i) = swF V' (pt a (sl b c), i) := by
  rw [swF_at, swF_at]
  refine ag_at hV hb _ (hi.imp_left fun h => ?_)
  rw [h]; rfl

theorem rowF_dep (k n H : ℕ) (he : InCell h e) : Dep0 h (rowF k n H e) := by
  intro V V' hV
  unfold rowF colF
  refine Finset.prod_congr rfl fun s _ => ?_
  have h1 : e (cw (rdT l ((H * s.val : ℕ) : ZMod n)) (cw swF V)) = e (cw (rdT l ((H * s.val : ℕ) : ZMod n)) (cw swF V')) :=
    he _ _ fun k a b c i _ hb _ h1 => swap_ag (hV k) _ c hb h1
  have h2 : e (cw rfT (cw (rdT l ((H * s.val : ℕ) : ZMod n)) (cw swF V))) =
      e (cw rfT (cw (rdT l ((H * s.val : ℕ) : ZMod n)) (cw swF V'))) := by
    refine he _ _ fun k a b c i _ hb _ h1 => ?_
    revert h1
    refine Fin.cases (fun h1 => ?_) (fun j h1 => ?_) i
    · exact congrArg (fun u : SU2 => u⁻¹) (swap_ag (hV k) (((H * s.val : ℕ) : ZMod n) + (((-a - 1 : ZMod l).val : ℕ) : ZMod n)) c hb h1)
    · exact swap_ag (hV k) (((H * s.val : ℕ) : ZMod n) + (((-a : ZMod l).val : ℕ) : ZMod n)) c hb h1
  rw [h1, h2]

/-- The detector and its reflection in the direction 1. -/
def twoF (e : FK K (sd l ![l, l, l]) → ℝ) (U : FK K (sd l ![l, l, l])) : ℝ := e U * e (cw rfS U)

theorem twoF_dep (he : InCell h e) : Dep0 h (twoF e) := by
  intro U V hUV
  have h1 : e U = e V := he _ _ fun k a b c i ha _ h0 _ => ag_at (hUV k) ha _ h0
  have h2 : e (cw rfS U) = e (cw rfS V) := by
    refine he _ _ fun k a b c i ha _ h0 _ => ?_
    change rfS (U k) _ = rfS (V k) _
    by_cases hi : i = 1
    · subst hi
      rw [rfS_one, rfS_one, ag_at (hUV k) ha _ h0]
    · rw [rfS_ne _ _ _ _ hi, rfS_ne _ _ _ _ hi, ag_at (hUV k) ha _ h0]
  unfold twoF
  rw [h1, h2]

theorem two_bd {X : Type} {f g : X → ℝ} (hf : ∃ c, ∀ x, |f x| ≤ c) (hg : ∃ c, ∀ x, |g x| ≤ c) : ∃ c, ∀ x, |f x * g x| ≤ c := by
  obtain ⟨c, hc⟩ := hf
  obtain ⟨d, hd⟩ := hg
  exact ⟨c * d, fun x => by
    rw [abs_mul]; exact mul_le_mul (hc x) (hd x) (abs_nonneg _) ((abs_nonneg _).trans (hc x))⟩

/-- The integral over the box with the sides `l, l, l, l` of the product of the four reflected copies of `e`. -/
def I4 (β : ℝ) (e : FK K (sd l ![l, l, l]) → ℝ) : ℝ :=
  FI β (sd l ![l, l, l]) fun U => e U * e (cw rfS U) * (e (cw rfT U) * e (cw rfS (cw rfT U)))

variable {m : ℕ} (hl : l = 1 * ((m+1)+(m+1)))

theorem I4_eq (hβ : 0 ≤ β) (hem : Measurable e) (heb : ∃ c, ∀ U, |e U| ≤ c) (he : InCell (m+1) e) :
    I4 β e = hs (muK K ![l, l, l]) (kerE hl β (twoF e)) :=
  col_one (M := ![l, l, l]) hl hβ (hem.mul (hem.comp (cw_meas rfS_meas))) (two_bd heb (heb.imp fun _ h _ => h _)) (twoF_dep he)

/-- **The power of one detector on the circle `y`, bounded by the box (l, l, l, l).** -/
theorem chain_bound (hβ : 0 ≤ β) {y y' n n₂ i : ℕ} [NeZero y] [NeZero y'] [NeZero n] (hn : n = (2*i+2) * ((m+1)+(m+1)))
    (hy : y = 1 * ((m+1)+(n₂+1))) (hy' : y' = 1 * ((n₂+1)+(n₂+1))) (hem : Measurable e) (heb : ∃ c, ∀ U, |e U| ≤ c)
    (he : InCell (m+1) e) (B : ZMod y) :
    loop (muK K ![y, l, l]) (sqK (muK K ![y, l, l]) (kerE hl β (atB B e))) (2*i) ^ 2 ≤
      I4 β e ^ (2*(i+1)) * Z (sd y' ![n, l, l]) false β ^ K := by
  have hBm := atB_meas B hem
  have hBb : ∃ c, ∀ U, |atB B e U| ≤ c := heb.imp fun _ h U => h _
  have hRm : Measurable (rowF (2*i+2) n ((m+1)+(m+1)) e) := (colF_meas _ _ _ hem).comp (cw_meas swF_meas)
  have hRb : ∃ c, ∀ V, |rowF (2*i+2) n ((m+1)+(m+1)) e V| ≤ c := (colF_bd _ _ _ heb).imp fun _ h V => h _
  have hTm : Measurable (twoF e) := hem.mul (hem.comp (cw_meas rfS_meas))
  have hTb : ∃ c, ∀ U, |twoF e U| ≤ c := two_bd heb (heb.imp fun _ h U => h _)
  -- the closed chain as a box, read in the direction 1
  have s1 := col_loop (M := ![y, l, l]) hl hβ hn hBm hBb (atB_dep B he)
  have s2 : FI β (sd n ![y, l, l]) (colF (2*i+2) n ((m+1)+(m+1)) (atB B e)) =
      FI β (sd y ![n, l, l]) fun U => rowF (2*i+2) n ((m+1)+(m+1)) e (cw (rdT l B) U) := by
    rw [FI_swap (colF_meas _ _ _ hBm)]
    refine FI_congr fun U => Finset.prod_congr rfl fun s _ => ?_
    have a1 : atB B e (cw (rdT l ((((m+1)+(m+1)) * s.val : ℕ) : ZMod n)) (cw swF U)) =
        e (cw (rdT l ((((m+1)+(m+1)) * s.val : ℕ) : ZMod n)) (cw swF (cw (rdT l B) U))) :=
      congrArg e (funext fun k => com_read _ B (U k))
    have a2 : atB B e (cw rfT (cw (rdT l ((((m+1)+(m+1)) * s.val : ℕ) : ZMod n)) (cw swF U))) =
        e (cw rfT (cw (rdT l ((((m+1)+(m+1)) * s.val : ℕ) : ZMod n)) (cw swF (cw (rdT l B) U)))) :=
      congrArg e (funext fun k => (com_rdS_rfT B _).trans (congrArg rfT (com_read _ B (U k))))
    rw [a1, a2]
  have s3 : FI β (sd y ![n, l, l]) (fun U => rowF (2*i+2) n ((m+1)+(m+1)) e (cw (rdT l B) U)) =
      FI β (sd y ![n, l, l]) fun U => rowF (2*i+2) n ((m+1)+(m+1)) e (cw (rdT l 0) U) := by
    refine (FI_shift (-B) (hRm.comp (cw_meas (rdT_meas B)))).trans ?_
    refine FI_congr fun U => congrArg (rowF (2*i+2) n ((m+1)+(m+1)) e) (funext fun k => ?_)
    change rdT l B (shT (-B) (U k)) = rdT l 0 (U k)
    rw [rdT_shT, add_neg_cancel]
  have s4 := col_pair (M := ![n, l, l]) hl hβ hy hRm hRb (rowF_dep _ _ _ he)
  have s5 := col_one (M := ![n, l, l]) hl hβ hRm hRb (rowF_dep _ _ _ he)
  -- the row of cells, read in the direction 0
  have s6 : FI β (sd l ![n, l, l]) (fun U => rowF (2*i+2) n ((m+1)+(m+1)) e U * rowF (2*i+2) n ((m+1)+(m+1)) e (cw rfT U)) =
      FI β (sd n ![l, l, l]) (colF (2*i+2) n ((m+1)+(m+1)) (twoF e)) := by
    refine (FI_swap (hRm.mul (hRm.comp (cw_meas rfT_meas)))).trans ?_
    refine FI_congr fun U => ?_
    have b0 : cw swF (cw swF U) = U := funext fun k => swF_swF (U k)
    change colF (2*i+2) n ((m+1)+(m+1)) e (cw swF (cw swF U)) * colF (2*i+2) n ((m+1)+(m+1)) e (cw rfS U) = _
    rw [b0]
    unfold colF
    rw [← Finset.prod_mul_distrib]
    refine Finset.prod_congr rfl fun s _ => ?_
    set A : ZMod n := ((((m+1)+(m+1)) * s.val : ℕ) : ZMod n)
    have b1 : cw (rdT l A) (cw rfS U) = cw rfS (cw (rdT l A) U) := funext fun k => com_rdT_rfS A (U k)
    have b2 : cw rfT (cw rfS (cw (rdT l A) U)) = cw rfS (cw rfT (cw (rdT l A) U)) := funext fun k => com_rfT_rfS _
    rw [b1, b2]
    unfold twoF
    ring
  have s7 := col_loop (M := ![l, l, l]) hl hβ hn hTm hTb (twoF_dep he)
  have s8 := loop_le_hs (μ := muK K ![l, l, l]) (winK_BK (μ := muK K ![l, l, l]) (γ := gaK K ![l, l, l]) (stepK_good hβ)
    (wf_BM hl hTm hTb)) i
  have s10 := one_hs (K := K) (M := ![n, l, l]) hβ hy'
  rw [← s1, s2, s3]
  refine s4.trans ?_
  rw [s10, ← s5, s6, s7]
  have hZ : 0 ≤ Z (sd y' ![n, l, l]) false β ^ K := pow_nonneg (Z_pos _ _).le _
  refine mul_le_mul_of_nonneg_right ?_ hZ
  rw [I4_eq hl hβ hem heb he]
  exact s8
end Cell
end YMR110x.Det
#print axioms YMR110x.Det.chain_bound
