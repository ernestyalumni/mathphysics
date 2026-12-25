import ClusterPage
import SliceState
import WinGap
/-!
# YM-R110x: expectations of functions of several time slices as insertions

`M = ![y, l, l]` are the sides of a time slice.  A field on the box is a chain of pairs `(V t, g t)`: the links inside the
slice `t` and the links from the slice `t` to the next one.

* `stepw β (V, g) W`: the weight of a step;  `kr_stepw`: its average over `g` is the transfer kernel `ker β`.
* `glueP`, `weight_split`: the field of a chain of pairs, and the Wilson weight as a product of weights of steps.
* `num_pairs`: the integral of the product of two functions of windows against the Wilson weight of one class.
* `insA_insertion`: a function of a window that the center symmetry does not change gives an `Insertion` for the even part of
  the kernel;  `class_sum2`: the two classes add up to twice the expression with the even part of the kernel.
* `strip`, `strip_dep`, `strip_flip`, `strip_unroll`: functions of `ClusterPage.window` as functions of a chain of pairs.
-/
set_option autoImplicit false
set_option maxHeartbeats 1600000
noncomputable section
namespace YMR110x.Win
open MeasureTheory Filter Topology Set
open scoped BigOperators

section Lattice
variable {M : Fin 3 → ℕ} [∀ i, NeZero (M i)] {β : ℝ} {n : ℕ}

/-- The weight of a step. -/
def stepw (β : ℝ) (p : Space M × Tim M) (W : Space M) : ℝ :=
  wt β p.1 * wt β W * Real.exp (-β * dis p.1 (gact p.2 W))

theorem stepw_good (hβ : 0 ≤ β) : StepKernel (stepw (M := M) β) 1 where
  meas := by
    have h1 : Continuous fun r : (Space M × Tim M) × Space M => Real.exp (-β * dis r.1.1 (gact r.1.2 r.2)) :=
      exp_dis_cont (continuous_fst.comp continuous_fst) (gact_cont (continuous_snd.comp continuous_fst) continuous_snd)
    exact ((wt_cont.stronglyMeasurable.comp_measurable (measurable_fst.comp measurable_fst)).mul
      (wt_cont.stronglyMeasurable.comp_measurable measurable_snd)).mul h1.stronglyMeasurable
  bound p W := by
    unfold stepw
    rw [abs_mul, abs_mul, abs_of_pos (wt_pos p.1), abs_of_pos (wt_pos W)]
    calc wt β p.1 * wt β W * |Real.exp (-β * dis p.1 (gact p.2 W))| ≤ 1 * 1 * 1 :=
          mul_le_mul (mul_le_mul (wt_le hβ _) (wt_le hβ _) (wt_pos W).le zero_le_one) (exp_dis_le hβ _ _) (abs_nonneg _)
            (by norm_num)
      _ = 1 := by norm_num
  nonneg p W := mul_nonneg (mul_nonneg (wt_pos _).le (wt_pos _).le) (Real.exp_pos _).le

theorem kr_stepw : kr (tmm M) (stepw (M := M) β) = ker β := by
  funext V W
  change ∫ g, wt β V * wt β W * Real.exp (-β * dis V (gact g W)) ∂tmm M = wt β V * wt β W * av β V W
  rw [integral_const_mul]; rfl

theorem stepw_flip (V : Space M) (g : Tim M) (W : Space M) : stepw β (flip V, g) (flip W) = stepw β (V, g) W := by
  change wt β (flip V) * wt β (flip W) * Real.exp (-β * dis (flip V) (gact g (flip W))) =
    wt β V * wt β W * Real.exp (-β * dis V (gact g W))
  rw [wt_flip, wt_flip, gact_flip, dis_flip]

/-- The field of a chain of pairs. -/
def glueP (ω : ZMod n → Space M × Tim M) : Field (sd n M) := glue (fun t => (ω t).1, fun t => (ω t).2)

omit [∀ i, NeZero (M i)] in
theorem glueP_cont : Continuous (glueP (n := n) (M := M)) := by
  refine glue_cont.comp (Continuous.prodMk ?_ ?_)
  · exact continuous_pi fun t => continuous_fst.comp (continuous_apply t)
  · exact continuous_pi fun t => continuous_snd.comp (continuous_apply t)

theorem glueP_mp [NeZero n] : MeasurePreserving (glueP (n := n) (M := M))
    (Measure.pi fun _ : ZMod n => (spm M).prod (tmm M)) (links (sd n M)) :=
  (glue_mp (n := n) (M := M)).comp
    (measurePreserving_arrowProdEquivProdArrow (Space M) (Tim M) (ZMod n) (fun _ => spm M) fun _ => tmm M)

/-- The Wilson weight is a product of weights of steps. -/
theorem weight_split [NeZero n] (b : Bool) (ω : ZMod n → Space M × Tim M) :
    Real.exp (-β * action b (glueP ω)) = ∏ t, stepw β (ω t) (nxt b (fun t => (ω t).1) t) := by
  have h4 : ∀ t, wt β (nxt b (fun t => (ω t).1) t) = wt β (ω (t+1)).1 := by
    intro t; unfold nxt; split_ifs
    · exact wt_flip _
    · rfl
  have h5 : ∏ t, wt β (ω (t+1)).1 = ∏ t, wt β (ω t).1 :=
    Equiv.prod_comp (Equiv.addRight (1 : ZMod n)) fun t => wt β (ω t).1
  unfold stepw
  rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib]
  simp only [h4]
  rw [h5, ← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib]
  unfold glueP
  rw [action_split, Finset.mul_sum, Real.exp_sum]
  refine Finset.prod_congr rfl fun t _ => ?_
  unfold wt
  rw [← Real.exp_add, ← Real.exp_add]
  congr 1
  ring

omit [∀ i, NeZero (M i)] in
/-- A product over a closed chain with `N+1` points, with a map `φ` in the last step if `b = true`. -/
theorem prod_fin {X Y : Type} (k : X → Y → ℝ) (p : X → Y) (φ : Y → Y) (b : Bool) (N : ℕ) (ω : Fin (N+1) → X) :
    ∏ t : Fin (N+1), k (ω t) (if b = true ∧ t = -1 then φ (p (ω (t+1))) else p (ω (t+1))) =
      (∏ s : Fin N, k (ω s.castSucc) (p (ω s.succ))) *
        k (ω (Fin.last N)) (if b = true then φ (p (ω 0)) else p (ω 0)) := by
  have hlast : Fin.last N = -1 := eq_neg_of_add_eq_zero_left (Fin.last_add_one N)
  have h1 : ∀ s : Fin N, (if b = true ∧ s.castSucc = -1 then φ (p (ω (s.castSucc+1))) else p (ω (s.castSucc+1))) =
      p (ω s.succ) := by
    intro s
    have h3 : ¬ (b = true ∧ s.castSucc = -1) := by
      rintro ⟨-, h⟩
      rw [← hlast] at h
      exact absurd h (Fin.castSucc_lt_last s).ne
    rw [if_neg h3, Fin.coeSucc_eq_succ]
  have h2 : (if b = true ∧ Fin.last N = -1 then φ (p (ω (Fin.last N + 1))) else p (ω (Fin.last N + 1))) =
      if b = true then φ (p (ω 0)) else p (ω 0) := by
    rw [Fin.last_add_one]
    by_cases hb : b = true
    · rw [if_pos ⟨hb, hlast⟩, if_pos hb]
    · rw [if_neg fun h => hb h.1, if_neg hb]
  rw [Fin.prod_univ_castSucc, h2]
  simp only [h1]

/-- The product of the weights of a closed chain with `N+1` points. -/
theorem prod_split (b : Bool) (N : ℕ) (ω : Fin (N+1) → Space M × Tim M) :
    (∏ t : ZMod (N+1), stepw β ((ω : ZMod (N+1) → Space M × Tim M) t)
        (nxt b (fun t : ZMod (N+1) => ((ω : ZMod (N+1) → Space M × Tim M) t).1) t)) =
      (∏ s : Fin N, stepw β (ω s.castSucc) (ω s.succ).1) *
        stepw β (ω (Fin.last N)) (if b = true then flip (ω 0).1 else (ω 0).1) :=
  prod_fin (stepw β) Prod.fst flip b N ω

/-- The integral of the product of two functions of windows, for one class. -/
theorem num_pairs (hβ : 0 ≤ β) (b : Bool) {A₁ A₂ : (ℕ → Space M × Tim M) → ℝ} (h₁ : BM A₁) (h₂ : BM A₂) {w₁ w₂ : ℕ}
    (d₁ : Dep w₁ A₁) (d₂ : Dep w₂ A₂) (j n₀ : ℕ) {N : ℕ} (hN : N = n₀ + w₂ + j + w₁) {Φ : Field (sd (N+1) M) → ℝ}
    (hΦm : Measurable Φ) (hΦ : ∀ ω : ZMod (N+1) → Space M × Tim M,
      Φ (glueP ω) = A₁ (extF (m := N) ω) * A₂ fun i => extF (m := N) ω (i + j + w₁)) :
    ∫ U, Φ U * Real.exp (-β * action b U) ∂links (sd (N+1) M) =
      ∫ u, insA (spm M) (tmm M) (stepw β) A₁ w₁ ((op (spm M) (ker β))^[j] (insA (spm M) (tmm M) (stepw β) A₂ w₂
        ((op (spm M) (ker β))^[n₀] fun v => ker β v (if b = true then flip u else u)))) u ∂spm M := by
  have hcont : Continuous fun U : Field (sd (N+1) M) => Real.exp (-β * action b U) :=
    Real.continuous_exp.comp (continuous_const.mul (continuous_action b))
  have hm : StronglyMeasurable fun U : Field (sd (N+1) M) => Φ U * Real.exp (-β * action b U) :=
    hΦm.stronglyMeasurable.mul hcont.stronglyMeasurable
  have hfm : Measurable fun u : Space M => if b = true then flip u else u := by
    cases b
    · exact measurable_id
    · exact flip_mp.measurable
  have hcc := closed_chain (μ := spm M) (γ := tmm M) (stepw_good (M := M) hβ) h₁ h₂ d₁ d₂ hfm j n₀ hN
  rw [kr_stepw] at hcc
  rw [← hcc, ← (glueP_mp (n := N+1) (M := M)).map_eq,
    integral_map glueP_cont.measurable.aemeasurable hm.aestronglyMeasurable]
  refine integral_congr_ae (Eventually.of_forall fun ω => ?_)
  change Φ (glueP ω) * Real.exp (-β * action b (glueP ω)) = _
  rw [hΦ ω, weight_split, prod_split]
  ring
end Lattice

/-! ### Functions of windows as insertions for the even part of the kernel -/

section Even
variable {Ω Γ : Type} [MeasurableSpace Ω] [MeasurableSpace Γ] {μ : Measure Ω} {γ : Measure Γ} [IsProbabilityMeasure μ]
  [IsProbabilityMeasure γ] {κ : Ω × Γ → Ω → ℝ} {K : Ω → Ω → ℝ} {C : ℝ} {τ : Ω → Ω}

theorem insA_insertion (hs : StepKernel κ C) (hκK : kr γ κ = K) (h : GoodKernel μ K C) (hτ : MeasurePreserving τ μ μ)
    (h2 : ∀ u, τ (τ u) = u) (hK : ∀ u v, K (τ u) (τ v) = K u v) (hκ : ∀ u g v, κ (τ u, g) (τ v) = κ (u, g) v)
    {A : (ℕ → Ω × Γ) → ℝ} (hA : BM A) {a : ℝ} (ha : ∀ V, |A V| ≤ a) (ha0 : 0 ≤ a)
    (hAτ : ∀ V, A (fun i => (τ (V i).1, (V i).2)) = A V) (w : ℕ) :
    Insertion μ (half K τ 1) τ w a (insA μ γ κ A w) where
  amp := ha0
  bm hφ := insA_BM hs hA hφ
  lin c d hφ hψ := insA_lin hs hA hφ hψ c d
  even _ he u := insA_even hτ h2 hκ hAτ he u
  dom {φ} hφ he u := by
    have h3 := insA_dom (μ := μ) (γ := γ) (w := w) hs hA ha ha0 hφ u
    rw [hκK] at h3
    rwa [(iter_even h hτ h2 hK (abs_BM hφ) (fun v => by rw [he]) w).1]
  par H c hH hc := ⟨(insA_param (μ := μ) (γ := γ) (w := w) hs hA hH hc).1, _,
    (insA_param (μ := μ) (γ := γ) (w := w) hs hA hH hc).2⟩

/-- The two classes add up to twice the expression with the even part of the kernel. -/
theorem class_sum2 (h : GoodKernel μ K C) (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u)
    (hK : ∀ u v, K (τ u) (τ v) = K u v) {w₁ w₂ : ℕ} {a₁ a₂ : ℝ} {S₁ S₂ : (Ω → ℝ) → Ω → ℝ}
    (h₁ : Insertion μ (half K τ 1) τ w₁ a₁ S₁) (h₂ : Insertion μ (half K τ 1) τ w₂ a₂ S₂) (j n₀ : ℕ) (u : Ω) :
    S₁ ((op μ K)^[j] (S₂ ((op μ K)^[n₀] fun v => K v u))) u +
      S₁ ((op μ K)^[j] (S₂ ((op μ K)^[n₀] fun v => K v (τ u)))) u =
    2 * S₁ ((op μ (half K τ 1))^[j] (S₂ ((op μ (half K τ 1))^[n₀] fun v => half K τ 1 v u))) u := by
  have hK' : ∀ u v, K (τ u) v = K u (τ v) := fun u v => by rw [← hK u (τ v), h2]
  have hh := half_good h hτ h2 hK (Or.inl rfl : (1:ℝ) = 1 ∨ (1:ℝ) = -1)
  have hX := h.iter_BM (h.col_BM u) n₀
  have hY := h.iter_BM (h.col_BM (τ u)) n₀
  have ecol : (fun v => half K τ 1 v u) = fun v => 1/2 * K v u + 1/2 * K v (τ u) := by
    funext v; unfold half; ring
  have hcolB : BM fun v => half K τ 1 v u := hh.col_BM u
  have hcole : ∀ v, (fun v => half K τ 1 v u) (τ v) = (fun v => half K τ 1 v u) v := by
    intro v
    change half K τ 1 (τ v) u = half K τ 1 v u
    unfold half
    rw [hK' v u, hK v u]; ring
  obtain ⟨A1, A1e⟩ := iter_even h hτ h2 hK hcolB hcole n₀
  have A2 : (op μ K)^[n₀] (fun v => half K τ 1 v u) = fun v => 1/2 * (op μ K)^[n₀] (fun v => K v u) v +
      1/2 * (op μ K)^[n₀] (fun v => K v (τ u)) v := by
    rw [ecol]; exact h.iter_add n₀ (1/2) (1/2) (h.col_BM u) (h.col_BM (τ u))
  have hZ : BM ((op μ K)^[n₀] fun v => half K τ 1 v u) := h.iter_BM hcolB n₀
  have hS := h₂.bm hZ
  have hSe := h₂.even hZ A1e
  obtain ⟨B1, -⟩ := iter_even h hτ h2 hK hS hSe j
  have B2 : S₂ ((op μ K)^[n₀] fun v => half K τ 1 v u) = fun v => 1/2 * S₂ ((op μ K)^[n₀] fun v => K v u) v +
      1/2 * S₂ ((op μ K)^[n₀] fun v => K v (τ u)) v := by
    rw [A2]; exact h₂.lin (1/2) (1/2) hX hY
  have B3 : (op μ K)^[j] (S₂ ((op μ K)^[n₀] fun v => half K τ 1 v u)) =
      fun v => 1/2 * (op μ K)^[j] (S₂ ((op μ K)^[n₀] fun v => K v u)) v +
        1/2 * (op μ K)^[j] (S₂ ((op μ K)^[n₀] fun v => K v (τ u))) v := by
    rw [B2]; exact h.iter_add j (1/2) (1/2) (h₂.bm hX) (h₂.bm hY)
  rw [A1, B1, B3, h₁.lin (1/2) (1/2) (h.iter_BM (h₂.bm hX) j) (h.iter_BM (h₂.bm hY) j)]
  ring
end Even
end YMR110x.Win

/-! ### Functions on the page `ClusterPage.lean` -/

namespace OnePage
open MeasureTheory Filter Topology
open YMR110x (Space Tim spm tmm ker ker0 loop op BM flip)
open YMR110x.Win

variable {y l : ℕ}

/-- The field on the strip of a chain of pairs. -/
def strip (V : ℕ → Space ![y, l, l] × Tim ![y, l, l]) : StripField y l := fun q =>
  Fin.cases (motive := fun _ => SU2) ((V q.1.1.toNat).2 q.1.2) (fun i => (V q.1.1.toNat).1 (q.1.2, i)) q.2

theorem strip_meas : Measurable (strip (y := y) (l := l)) := by
  refine measurable_pi_lambda _ fun q => ?_
  obtain ⟨⟨t, s⟩, i⟩ := q
  refine Fin.cases ?_ (fun i => ?_) i
  · exact (measurable_pi_apply s).comp (measurable_snd.comp (measurable_pi_apply t.toNat))
  · exact (measurable_pi_apply (s, i)).comp (measurable_fst.comp (measurable_pi_apply t.toNat))

/-- A function of the window of the slices `0, …, w` depends on the first `w` pairs and on the next slice. -/
theorem strip_dep {w : ℕ} {F : StripField y l → ℝ} (hF : OnlyOn F (window y l w)) : Dep w fun V => F (strip V) := by
  intro V V' h1 h2
  refine hF _ _ fun q hq => ?_
  obtain ⟨⟨τ, s⟩, i⟩ := q
  obtain ⟨h0, h3, -⟩ := hq
  change 0 ≤ τ at h0
  revert h3
  refine Fin.cases ?_ (fun i => ?_) i
  · intro h3
    change (if (0 : Fin 4) = 0 then τ + 1 else τ) ≤ (w : ℤ) at h3
    rw [if_pos rfl] at h3
    change (V τ.toNat).2 s = (V' τ.toNat).2 s
    rw [h1 τ.toNat (by omega)]
  · intro h3
    change (if i.succ = 0 then τ + 1 else τ) ≤ (w : ℤ) at h3
    rw [if_neg (Fin.succ_ne_zero i)] at h3
    change (V τ.toNat).1 (s, i) = (V' τ.toNat).1 (s, i)
    rcases Nat.lt_or_ge τ.toNat w with h4 | h4
    · rw [h1 _ h4]
    · have h5 : τ.toNat = w := by omega
      rw [h5, h2]

/-- A function of a window does not feel the center symmetry. -/
theorem strip_flip {w : ℕ} {F : StripField y l → ℝ} (hF : OnlyOn F (window y l w))
    (V : ℕ → Space ![y, l, l] × Tim ![y, l, l]) : F (strip fun i => (flip (V i).1, (V i).2)) = F (strip V) := by
  refine hF _ _ fun q hq => ?_
  obtain ⟨⟨τ, s⟩, i⟩ := q
  obtain ⟨-, -, h2⟩ := hq
  revert h2
  refine Fin.cases ?_ (fun i => ?_) i
  · intro _; rfl
  · intro h2
    change YMR110x.cf ![y, l, l] (s, i) * (V τ.toNat).1 (s, i) = (V τ.toNat).1 (s, i)
    unfold YMR110x.cf
    rw [if_neg, one_mul]
    rintro ⟨hi, hs⟩
    refine h2 ⟨?_, hs⟩
    change i.succ = 1
    rw [show i = 0 from hi]; rfl

/-- A point of a chain in the periodic numbering. -/
theorem ext_per {X : Type} {N : ℕ} (ω : ZMod (N+1) → X) {i : ℕ} (hi : i < N+1) :
    extF (m := N) ω i = ω ((i : ℕ) : ZMod (N+1)) :=
  (extF_apply (m := N) ω hi).trans (congrArg ω (Fin.ext (ZMod.val_cast_of_lt hi).symm))

/-- A function of a window, moved by `t`, on the field of a chain of pairs. -/
theorem strip_unroll {w N t : ℕ} (ht : w + t ≤ N) {F : StripField y l → ℝ} (hF : OnlyOn F (window y l w))
    (ω : ZMod (N+1) → Space ![y, l, l] × Tim ![y, l, l]) :
    F (shift t (unroll (x := N+1) (glueP (n := N+1) (M := ![y, l, l]) ω))) = F (strip fun i => extF (m := N) ω (i + t)) := by
  refine hF _ _ fun q hq => ?_
  obtain ⟨⟨τ, s⟩, i⟩ := q
  obtain ⟨h0, h3, -⟩ := hq
  change 0 ≤ τ at h0
  have hcast : ((τ + (t : ℤ) : ℤ) : ZMod (N+1)) = ((τ.toNat + t : ℕ) : ZMod (N+1)) := by
    have h4 : (τ.toNat : ℤ) = τ := Int.toNat_of_nonneg h0
    rw [← Int.cast_natCast (τ.toNat + t), Nat.cast_add, h4]
  revert h3
  refine Fin.cases ?_ (fun i => ?_) i
  · intro h3
    change (if (0 : Fin 4) = 0 then τ + 1 else τ) ≤ (w : ℤ) at h3
    rw [if_pos rfl] at h3
    change (ω ((τ + (t : ℤ) : ℤ) : ZMod (N+1))).2 s = (extF (m := N) ω (τ.toNat + t)).2 s
    rw [hcast, ext_per ω (by omega)]
  · intro h3
    change (if i.succ = 0 then τ + 1 else τ) ≤ (w : ℤ) at h3
    rw [if_neg (Fin.succ_ne_zero i)] at h3
    change (ω ((τ + (t : ℤ) : ℤ) : ZMod (N+1))).1 (s, i) = (extF (m := N) ω (τ.toNat + t)).1 (s, i)
    rw [hcast, ext_per ω (by omega)]

end OnePage
#print axioms YMR110x.Win.num_pairs
#print axioms YMR110x.Win.insA_insertion
#print axioms YMR110x.Win.class_sum2
#print axioms OnePage.strip_dep
#print axioms OnePage.strip_unroll
