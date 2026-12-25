import Parity
import GapCluster
/-!
# YM-R110x: a function of several points of a closed chain, and the excited members

General measure theory, no lattice.  `K` is a good kernel with values `≥ 0` and a symmetry `τ`, and `K0 = half K τ 1` its even
part.

* `int_first`: an integral over a product space of a function of the first `w` coordinates times a product of functions of one
  coordinate.
* `chain_first`: an integral over chains `V 0, …, V n` with a function of the first `w + 1` points.
* `class_sum'`: the columns `K · u` and `K · (τ u)` together are twice the column of `K0`, also after iteration.
* `window_near`: let `Φ` be a function of `w + 1` points with `|Φ E| ≤ a ∏ K (E i) (E (i+1))`.  The integral of `Φ` over closed
  chains with `m + 2` steps is `λ ^ (m+2) * g` up to `a * λ ^ (m+2) * exc (m + 2 - w)`, where `λ` is the largest eigenvalue of
  `K0`, `exc` the sum over the other ones, and `|g| ≤ a` does not depend on `m`.  No gap and no positivity of the largest
  eigenvector are needed.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped BigOperators InnerProductSpace ENNReal

/-! ### Products -/

section First
variable {X : Type} [MeasurableSpace X] {ν : Measure X} [IsProbabilityMeasure ν]

theorem int_first (w : ℕ) (n : ℕ) (h : w ≤ n) : ∀ (φ : Fin n → X → ℝ) (F : (Fin w → X) → ℝ),
    ∫ g : Fin n → X, F (fun i => g (Fin.castLE h i)) * ∏ t, φ t (g t) ∂(Measure.pi fun _ => ν) =
      (∫ g : Fin w → X, F g * ∏ i, φ (Fin.castLE h i) (g i) ∂(Measure.pi fun _ => ν)) *
        ∏ t : Fin n, (if (t : ℕ) < w then 1 else ∫ a, φ t a ∂ν) := by
  induction n, h using Nat.le_induction with
  | base =>
    intro φ F
    have e : ∏ t : Fin w, (if (t : ℕ) < w then (1:ℝ) else ∫ a, φ t a ∂ν) = 1 := Finset.prod_eq_one fun t _ => if_pos t.2
    rw [e, mul_one]
    rfl
  | succ n h ih =>
    intro φ F
    have hmp := measurePreserving_piFinSuccAbove (fun _ : Fin (n+1) => ν) (Fin.last n)
    let A (g : Fin n → X) : ℝ := F (fun i => g (Fin.castLE h i)) * ∏ t : Fin n, φ t.castSucc (g t)
    have e1 : ∀ g : Fin (n+1) → X, F (fun i => g (Fin.castLE (Nat.le_succ_of_le h) i)) * ∏ t, φ t (g t) =
        (fun p : X × (Fin n → X) => φ (Fin.last n) p.1 * A p.2)
          (MeasurableEquiv.piFinSuccAbove (fun _ : Fin (n+1) => X) (Fin.last n) g) := by
      intro g
      rw [Fin.prod_univ_castSucc]
      change _ = φ (Fin.last n) (g (Fin.last n)) * (F (fun i => g ((Fin.last n).succAbove (Fin.castLE h i))) *
        ∏ t : Fin n, φ t.castSucc (g ((Fin.last n).succAbove t)))
      simp only [Fin.succAbove_last]
      have e : ∀ i : Fin w, (Fin.castLE h i).castSucc = Fin.castLE (Nat.le_succ_of_le h) i := fun i => rfl
      simp only [e]
      ring
    have e2 : ∫ g, A g ∂(Measure.pi fun _ : Fin n => ν) = _ := ih (fun t => φ t.castSucc) F
    rw [integral_congr_ae (Eventually.of_forall e1),
      hmp.integral_comp' (fun p : X × (Fin n → X) => φ (Fin.last n) p.1 * A p.2)]
    have e3 := integral_prod_mul (μ := ν) (ν := Measure.pi fun _ : Fin n => ν) (φ (Fin.last n)) A
    refine e3.trans ?_
    rw [e2, Fin.prod_univ_castSucc]
    have e4 : ¬ ((Fin.last n : Fin (n+1)) : ℕ) < w := by rw [Fin.val_last]; omega
    rw [if_neg e4]
    simp only [Fin.val_castSucc]
    have e : ∀ i : Fin w, (Fin.castLE h i).castSucc = Fin.castLE (Nat.le_succ_of_le h) i := fun i => rfl
    simp only [e]
    ring
end First

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {K : Ω → Ω → ℝ} {C : ℝ}

/-! ### Chains -/

theorem op_param (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) {Ψ : Ω → Ω → ℝ} {c : ℝ}
    (hΨ : StronglyMeasurable (Function.uncurry Ψ)) (hc : ∀ u v, |Ψ u v| ≤ c) :
    StronglyMeasurable (Function.uncurry fun u => op μ K (Ψ u)) ∧ ∀ u v, |op μ K (Ψ u) v| ≤ C * c := by
  constructor
  · have h1 : StronglyMeasurable (Function.uncurry fun (p : Ω × Ω) (z : Ω) => K p.2 z * Ψ p.1 z) := by
      refine StronglyMeasurable.mul ?_ ?_
      · exact hK.comp_measurable ((measurable_snd.comp measurable_fst).prodMk measurable_snd)
      · exact hΨ.comp_measurable ((measurable_fst.comp measurable_fst).prodMk measurable_snd)
    have h2 := h1.integral_prod_right (ν := μ)
    convert h2 using 1
    funext p; rfl
  · intro u v
    refine abs_integral_le fun z => ?_
    rw [abs_mul]
    exact mul_le_mul (hC v z) (hc u z) (abs_nonneg _) ((abs_nonneg _).trans (hC v z))

theorem chain_first (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) (w n : ℕ) (h : w ≤ n) :
    ∀ (Φ : (Fin (w+1) → Ω) → ℝ) (cΦ : ℝ), StronglyMeasurable Φ → (∀ E, |Φ E| ≤ cΦ) →
    ∀ (Ψ : Ω → Ω → ℝ) (cΨ : ℝ), StronglyMeasurable (Function.uncurry Ψ) → (∀ u v, |Ψ u v| ≤ cΨ) →
    ∫ V : Fin (n+1) → Ω, Φ (fun i => V (Fin.castLE (Nat.succ_le_succ h) i)) *
        (∏ t : Fin n, if (t : ℕ) < w then 1 else K (V t.castSucc) (V t.succ)) * Ψ (V 0) (V (Fin.last n))
          ∂(Measure.pi fun _ => μ) =
      ∫ E : Fin (w+1) → Ω, Φ E * ((op μ K)^[n - w] (Ψ (E 0))) (E (Fin.last w)) ∂(Measure.pi fun _ => μ) := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  have hC0 : 0 ≤ C := (abs_nonneg _).trans (hC (Classical.arbitrary Ω) (Classical.arbitrary Ω))
  induction n, h using Nat.le_induction with
  | base =>
    intro Φ cΦ _ _ Ψ cΨ _ _
    refine integral_congr_ae (Eventually.of_forall fun V => ?_)
    have e : (∏ t : Fin w, if (t : ℕ) < w then (1:ℝ) else K (V t.castSucc) (V t.succ)) = 1 :=
      Finset.prod_eq_one fun t _ => if_pos t.2
    change Φ V * (∏ t : Fin w, if (t : ℕ) < w then (1:ℝ) else K (V t.castSucc) (V t.succ)) * Ψ (V 0) (V (Fin.last w)) =
      Φ V * ((op μ K)^[w - w] (Ψ (V 0))) (V (Fin.last w))
    rw [e, mul_one, Nat.sub_self, Function.iterate_zero]; rfl
  | succ n h ih =>
    intro Φ cΦ hΦm hΦb Ψ cΨ hΨm hΨb
    have hcΦ : 0 ≤ cΦ := (abs_nonneg _).trans (hΦb fun _ => Classical.arbitrary Ω)
    have hcΨ : 0 ≤ cΨ := (abs_nonneg _).trans (hΨb (Classical.arbitrary Ω) (Classical.arbitrary Ω))
    let A (V : Fin (n+1) → Ω) : ℝ := Φ (fun i => V (Fin.castLE (Nat.succ_le_succ h) i)) *
      (∏ t : Fin n, if (t : ℕ) < w then 1 else K (V t.castSucc) (V t.succ))
    let B (p : Ω × (Fin (n+1) → Ω)) : ℝ := A p.2 * (K (p.2 (Fin.last n)) p.1 * Ψ (p.2 0) p.1)
    have hAm : StronglyMeasurable A := by
      refine StronglyMeasurable.mul ?_ (Finset.stronglyMeasurable_fun_prod _ fun t _ => ?_)
      · exact hΦm.comp_measurable (measurable_pi_lambda _ fun i => measurable_pi_apply _)
      · by_cases ht : (t : ℕ) < w
        · simp only [if_pos ht]; exact stronglyMeasurable_const
        · simp only [if_neg ht]
          have h1 : Measurable fun V : Fin (n+1) → Ω => (V t.castSucc, V t.succ) := by fun_prop
          exact hK.comp_measurable h1
    have hAb : ∀ V, |A V| ≤ cΦ * (max 1 C)^n := by
      intro V
      change |Φ _ * ∏ t : Fin n, _| ≤ _
      rw [abs_mul, Finset.abs_prod]
      refine mul_le_mul (hΦb _) ?_ (Finset.prod_nonneg fun _ _ => abs_nonneg _) hcΦ
      calc ∏ t : Fin n, |if (t : ℕ) < w then (1:ℝ) else K (V t.castSucc) (V t.succ)| ≤ ∏ _t : Fin n, max 1 C := by
            refine Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun t _ => ?_
            split_ifs
            · simp
            · exact (hC _ _).trans (le_max_right _ _)
        _ = (max 1 C)^n := by simp
    have hBm : StronglyMeasurable B := by
      refine (hAm.comp_measurable measurable_snd).mul (StronglyMeasurable.mul ?_ ?_)
      · have h1 : Measurable fun p : Ω × (Fin (n+1) → Ω) => (p.2 (Fin.last n), p.1) := by fun_prop
        exact hK.comp_measurable h1
      · have h1 : Measurable fun p : Ω × (Fin (n+1) → Ω) => (p.2 0, p.1) := by fun_prop
        exact hΨm.comp_measurable h1
    have hBb : ∀ p, |B p| ≤ cΦ * (max 1 C)^n * (C * cΨ) := by
      intro p
      have e : |B p| = |A p.2| * (|K (p.2 (Fin.last n)) p.1| * |Ψ (p.2 0) p.1|) := by
        rw [← abs_mul (K _ _), ← abs_mul (A _)]
      rw [e]
      exact mul_le_mul (hAb _) (mul_le_mul (hC _ _) (hΨb _ _) (abs_nonneg _) hC0) (by positivity)
        ((abs_nonneg _).trans (hAb p.2))
    have hmp := measurePreserving_piFinSuccAbove (fun _ : Fin (n+2) => μ) (Fin.last (n+1))
    have e1 : ∀ V : Fin (n+2) → Ω, Φ (fun i => V (Fin.castLE (Nat.succ_le_succ (Nat.le_succ_of_le h)) i)) *
        (∏ t : Fin (n+1), if (t : ℕ) < w then 1 else K (V t.castSucc) (V t.succ)) * Ψ (V 0) (V (Fin.last (n+1))) =
        B (MeasurableEquiv.piFinSuccAbove (fun _ : Fin (n+2) => Ω) (Fin.last (n+1)) V) := by
      intro V
      rw [Fin.prod_univ_castSucc]
      change _ = (Φ (fun i => V ((Fin.last (n+1)).succAbove (Fin.castLE (Nat.succ_le_succ h) i))) *
        (∏ t : Fin n, if (t : ℕ) < w then 1 else K (V ((Fin.last (n+1)).succAbove t.castSucc)) (V ((Fin.last (n+1)).succAbove t.succ)))) *
          (K (V ((Fin.last (n+1)).succAbove (Fin.last n))) (V (Fin.last (n+1))) *
            Ψ (V ((Fin.last (n+1)).succAbove 0)) (V (Fin.last (n+1))))
      simp only [Fin.succAbove_last]
      have e4 : ¬ ((Fin.last n : Fin (n+1)) : ℕ) < w := by rw [Fin.val_last]; omega
      rw [if_neg e4]
      have e5 : ∀ i : Fin (w+1), (Fin.castLE (Nat.succ_le_succ h) i).castSucc =
        Fin.castLE (Nat.succ_le_succ (Nat.le_succ_of_le h)) i := fun i => rfl
      simp only [e5, Fin.val_castSucc, Fin.succ_last, Fin.castSucc_zero, Fin.succ_castSucc]
      ring
    simp only [e1]
    rw [hmp.integral_comp' B]
    have hBi : Integrable B (μ.prod (Measure.pi fun _ : Fin (n+1) => μ)) := prob_integrable hBm hBb
    refine (integral_prod_symm B hBi).trans ?_
    have e6 : ∀ V : Fin (n+1) → Ω, ∫ a, B (a, V) ∂μ = A V * op μ K (Ψ (V 0)) (V (Fin.last n)) := by
      intro V
      change ∫ a, A V * (K (V (Fin.last n)) a * Ψ (V 0) a) ∂μ = _
      rw [integral_const_mul]; rfl
    rw [integral_congr_ae (Eventually.of_forall e6)]
    obtain ⟨o1, o2⟩ := op_param (μ := μ) hK hC hΨm hΨb
    refine (ih Φ cΦ hΦm hΦb (fun u => op μ K (Ψ u)) (C * cΨ) o1 o2).trans ?_
    refine integral_congr_ae (Eventually.of_forall fun E => ?_)
    change Φ E * ((op μ K)^[n - w] (op μ K (Ψ (E 0)))) (E (Fin.last w)) =
      Φ E * ((op μ K)^[n + 1 - w] (Ψ (E 0))) (E (Fin.last w))
    rw [Nat.succ_sub h, Function.iterate_succ_apply]

/-! ### The two classes -/

section Sym
variable {τ : Ω → Ω} (h : GoodKernel μ K C) (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u)
  (hK : ∀ u v, K (τ u) (τ v) = K u v)
include h hτ h2 hK

theorem class_sum' (p : ℕ) (u v : Ω) :
    ((op μ K)^[p] (fun w => K w u)) v + ((op μ K)^[p] (fun w => K w (τ u))) v =
      2 * ((op μ (half K τ 1))^[p] (fun w => half K τ 1 w u)) v := by
  have hK' : ∀ u v, K (τ u) v = K u (τ v) := fun u v => by rw [← hK u (τ v), h2]
  have ecol : (fun w' => half K τ 1 w' u) = fun w' => 1/2 * K w' u + 1/2 * K w' (τ u) := by
    funext w'; unfold half; ring
  have hcolB : BM fun w' => half K τ 1 w' u := by
    rw [ecol]
    refine ⟨((h.col_BM u).1.const_mul _).add ((h.col_BM (τ u)).1.const_mul _), C, fun w => ?_⟩
    have a1 := abs_le.1 (h.bound w u)
    have a2 := abs_le.1 (h.bound w (τ u))
    rw [abs_le]; constructor <;> linarith [a1.1, a1.2, a2.1, a2.2]
  have hcole : ∀ w, (fun w' => half K τ 1 w' u) (τ w) = (fun w' => half K τ 1 w' u) w := by
    intro w
    change half K τ 1 (τ w) u = half K τ 1 w u
    unfold half
    rw [hK' w u, hK w u]; ring
  obtain ⟨A1, -⟩ := iter_even h hτ h2 hK hcolB hcole p
  have A2 : (op μ K)^[p] (fun w' => half K τ 1 w' u) = fun a => 1/2 * (op μ K)^[p] (fun w' => K w' u) a +
      1/2 * (op μ K)^[p] (fun w' => K w' (τ u)) a := by
    rw [ecol]; exact h.iter_add p (1/2) (1/2) (h.col_BM u) (h.col_BM (τ u))
  rw [A1, A2]
  ring
end Sym

/-! ### The spectral estimate -/

section Hilbert
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The norm of a symmetric operator with a basis of eigenvectors. -/
theorem norm_top {ι : Type} (b : HilbertBasis ι ℝ E) (T : E →L[ℝ] E) (lam : ι → ℝ) (hb : ∀ j, T (b j) = lam j • b j)
    (hs : (T : E →ₗ[ℝ] E).IsSymmetric) (hpos : ∀ j, 0 ≤ lam j) (top : ι) (hle : ∀ j, lam j ≤ lam top) (v : E) :
    ‖T v‖ ≤ lam top * ‖v‖ := by
  have hc : ∀ j, ⟪T v, b j⟫_ℝ = lam j * ⟪v, b j⟫_ℝ := by
    intro j
    have h1 : ⟪T v, b j⟫_ℝ = ⟪v, T (b j)⟫_ℝ := hs v (b j)
    rw [h1, hb, real_inner_smul_right]
  have h1 := b.hasSum_inner_mul_inner (T v) (T v)
  have h2 := (b.hasSum_inner_mul_inner v v).mul_left ((lam top)^2)
  have h3 : ∀ j, ⟪T v, b j⟫_ℝ * ⟪b j, T v⟫_ℝ ≤ (lam top)^2 * (⟪v, b j⟫_ℝ * ⟪b j, v⟫_ℝ) := by
    intro j
    rw [real_inner_comm (T v) (b j), hc, real_inner_comm v (b j)]
    have h4 : lam j ^ 2 ≤ (lam top)^2 := pow_le_pow_left₀ (hpos j) (hle j) 2
    have h5 : 0 ≤ ⟪v, b j⟫_ℝ ^ 2 := sq_nonneg _
    nlinarith [mul_le_mul_of_nonneg_right h4 h5]
  have h6 := hasSum_le h3 h1 h2
  rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq] at h6
  have h7 : 0 ≤ lam top * ‖v‖ := mul_nonneg (hpos top) (norm_nonneg _)
  have h8 : ‖T v‖^2 ≤ (lam top * ‖v‖)^2 := by rw [mul_pow]; exact h6
  exact (abs_le_of_sq_le_sq' h8 h7).2
end Hilbert

/-- **A function of several points of a closed chain.** -/
theorem window_near [MeasurableSpace.CountablyGenerated Ω] (h : GoodKernel μ K C) (hKpos : ∀ u v, 0 ≤ K u v) {τ : Ω → Ω}
    (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u) (hK : ∀ u v, K (τ u) (τ v) = K u v)
    (hne : loop μ (half K τ 1) 0 ≠ 0) :
    ∃ (ι : Type) (lam : ι → ℝ) (top : ι), Spectrum lam top ∧
      (∀ n : ℕ, HasSum (fun j => lam j ^ (n+2)) (loop μ (half K τ 1) n)) ∧
      ∀ (w : ℕ) (Φ : (Fin (w+1) → Ω) → ℝ) (a : ℝ), 0 ≤ a → StronglyMeasurable Φ →
        (∀ E, |Φ E| ≤ a * ∏ i : Fin w, K (E i.castSucc) (E i.succ)) →
        ∃ g : ℝ, |g| ≤ a ∧ ∀ m, w ≤ m →
          |∫ E : Fin (w+1) → Ω, Φ E * ((op μ (half K τ 1))^[m + 1 - w] (fun v => half K τ 1 v (E 0))) (E (Fin.last w))
              ∂(Measure.pi fun _ => μ) - lam top ^ (m+2) * g| ≤ a * lam top ^ (m+2) * exc lam top (m + 2 - w) := by
  have hC := h.C_nonneg
  have H : GoodKernel μ (half K τ 1) C := half_good h hτ h2 hK (Or.inl rfl)
  obtain ⟨ι, b, lam, hb, hpos, hsum2, htr⟩ := H.eigen
  haveI : Fact ((2:ℝ≥0∞) ≠ ∞) := ⟨by norm_num⟩
  haveI : SecondCountableTopology (Lp ℝ 2 μ) := Lp.SecondCountableTopology
  haveI : Countable ι := countable_basis b
  have hj0 : ∃ j0, lam j0 ≠ 0 := by
    by_contra hcon
    push Not at hcon
    refine hne ((htr 0).unique ?_)
    have e0 : (fun j => lam j ^ (0+2)) = fun _ => (0:ℝ) := funext fun j => by rw [hcon j]; norm_num
    rw [e0]; exact hasSum_zero
  obtain ⟨j0, hj0⟩ := hj0
  obtain ⟨top, hsp⟩ := top_exists' hpos hsum2 hj0
  refine ⟨ι, lam, top, hsp, htr, fun w Φ a ha hΦm hΦb => ?_⟩
  have hl : 0 < lam top := hsp.top_pos
  set s : ι → Ω → ℝ := fun j u => ⟪H.sec u, b j⟫_ℝ with hs
  have sm : ∀ j, StronglyMeasurable (s j) := fun j => H.sec_inner_meas (b j)
  have sb : ∀ j u, |s j u| ≤ C := fun j u => by
    have h1 := H.sec_inner_bound (b j) u
    rwa [b.orthonormal.1 j, mul_one] at h1
  have hK' : ∀ u v, K (τ u) v = K u (τ v) := fun u v => by rw [← hK u (τ v), h2]
  have se : ∀ j u, s j (τ u) = s j u := by
    intro j u
    change ⟪H.sec (τ u), b j⟫_ℝ = ⟪H.sec u, b j⟫_ℝ
    rw [H.sec_inner, H.sec_inner]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change half K τ 1 (τ u) v * b j v = half K τ 1 u v * b j v
    have e : half K τ 1 (τ u) v = half K τ 1 u v := by unfold half; rw [hK' u v, hK u v]; ring
    rw [e]
  -- the expansion of the iterated kernel
  have hexp : ∀ (p : ℕ) (u v : Ω), HasSum (fun j => lam j ^ p * (s j v * s j u))
      (((op μ (half K τ 1))^[p+1] (fun w => half K τ 1 w u)) v) := by
    intro p u v
    have e1 : ((op μ (half K τ 1))^[p+1] (fun w => half K τ 1 w u)) v = ⟪H.sec v, (H.opL^p) (H.sec u)⟫_ℝ := by
      rw [Function.iterate_succ_apply', H.op_eval (H.iter_BM (H.col_BM u) p).memLp, H.iter_class (H.col_BM u) p, H.sec_class]
    rw [e1]
    have h3 := b.hasSum_inner_mul_inner (H.sec v) ((H.opL^p) (H.sec u))
    have e2 : (fun j => ⟪H.sec v, b j⟫_ℝ * ⟪b j, (H.opL^p) (H.sec u)⟫_ℝ) = fun j => lam j ^ p * (s j v * s j u) := by
      funext j
      rw [pow_symm_eigen H.opL H.opL_symm (hb j) p, real_inner_comm (H.sec u) (b j)]
      change s j v * (lam j ^ p * s j u) = _
      ring
    rw [e2] at h3
    exact h3
  -- the weight of the window
  set P : (Fin (w+1) → Ω) → ℝ := fun E => ∏ i : Fin w, K (E i.castSucc) (E i.succ) with hP
  have hP0 : ∀ E, 0 ≤ P E := fun E => Finset.prod_nonneg fun _ _ => hKpos _ _
  have hPm : StronglyMeasurable P := Finset.stronglyMeasurable_fun_prod _ fun t _ => by
    have h1 : Measurable fun E : Fin (w+1) → Ω => (E t.castSucc, E t.succ) := by fun_prop
    exact h.meas.comp_measurable h1
  have hPb : ∀ E, |P E| ≤ C^w := by
    intro E
    change |∏ i : Fin w, K (E i.castSucc) (E i.succ)| ≤ _
    rw [Finset.abs_prod]
    calc ∏ i : Fin w, |K (E i.castSucc) (E i.succ)| ≤ ∏ _i : Fin w, C :=
          Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun _ _ => h.bound _ _
      _ = C^w := by simp
  have hIj : ∀ j, ∫ E, P E * (|s j (E 0)| * |s j (E (Fin.last w))|) ∂(Measure.pi fun _ : Fin (w+1) => μ) ≤
      lam top ^ w * lam j ^ 2 := by
    intro j
    have hφ : BM fun u => |s j u| := ⟨(sm j).norm, C, fun u => by rw [abs_abs]; exact sb j u⟩
    have h3 := chain (μ := μ) (K := K) h.meas h.bound w (fun u v => |s j u| * |s j v|)
      ((hφ.1.comp_measurable measurable_fst).mul (hφ.1.comp_measurable measurable_snd))
      ⟨C * C, fun u v => by
        rw [abs_mul, abs_abs, abs_abs]; exact mul_le_mul (sb j u) (sb j v) (abs_nonneg _) hC⟩
    have h4 : ∀ u, ((op μ K)^[w] (fun v => |s j u| * |s j v|)) u = |s j u| * ((op μ (half K τ 1))^[w] fun v => |s j v|) u := by
      intro u
      rw [iter_smul, (iter_even h hτ h2 hK hφ (fun u => by rw [se]) w).1]
    have h5 : ∫ u, ((op μ K)^[w] (fun v => |s j u| * |s j v|)) u ∂μ =
        ⟪toL μ (fun u => |s j u|), (H.opL^w) (toL μ fun u => |s j u|)⟫_ℝ := by
      rw [integral_congr_ae (Eventually.of_forall h4), ← H.iter_class hφ w, inner_L2]
      refine integral_congr_ae ?_
      filter_upwards [toL_ae (μ := μ) hφ.memLp, toL_ae (μ := μ) (H.iter_BM hφ w).memLp] with u h6 h7
      rw [h6, h7]
    have h8 : ‖toL μ (fun u => |s j u|)‖^2 = lam j ^ 2 := by
      have h9 : ‖H.opL (b j)‖^2 = lam j ^ 2 := by
        rw [hb, norm_smul, b.orthonormal.1 j, mul_one, Real.norm_eq_abs, sq_abs]
      rw [← h9, H.opL_normsq, ← real_inner_self_eq_norm_sq, inner_L2]
      refine integral_congr_ae ?_
      filter_upwards [toL_ae (μ := μ) hφ.memLp] with u h6
      rw [h6, ← sq, sq_abs]
    refine (le_of_eq h3).trans ?_
    rw [h5]
    have h10 := pow_norm_le H.opL hl.le (norm_top b H.opL lam hb H.opL_symm hpos top hsp.le_top) w (toL μ fun u => |s j u|)
    calc ⟪toL μ (fun u => |s j u|), (H.opL^w) (toL μ fun u => |s j u|)⟫_ℝ
        ≤ ‖toL μ (fun u => |s j u|)‖ * ‖(H.opL^w) (toL μ fun u => |s j u|)‖ := real_inner_le_norm _ _
      _ ≤ ‖toL μ (fun u => |s j u|)‖ * (lam top ^ w * ‖toL μ (fun u => |s j u|)‖) :=
          mul_le_mul_of_nonneg_left h10 (norm_nonneg _)
      _ = lam top ^ w * ‖toL μ (fun u => |s j u|)‖^2 := by ring
      _ = lam top ^ w * lam j ^ 2 := by rw [h8]
  -- one member
  have hterm : ∀ (p : ℕ) (j : ι), Integrable (fun E : Fin (w+1) → Ω =>
        Φ E * (lam j ^ p * (s j (E (Fin.last w)) * s j (E 0)))) (Measure.pi fun _ => μ) ∧
      ∫ E, ‖Φ E * (lam j ^ p * (s j (E (Fin.last w)) * s j (E 0)))‖ ∂(Measure.pi fun _ : Fin (w+1) => μ) ≤
        a * lam top ^ w * lam j ^ (p+2) := by
    intro p j
    have hm1 : StronglyMeasurable fun E : Fin (w+1) → Ω => s j (E (Fin.last w)) * s j (E 0) :=
      ((sm j).comp_measurable (measurable_pi_apply _)).mul ((sm j).comp_measurable (measurable_pi_apply _))
    have hb1 : ∀ E : Fin (w+1) → Ω, |s j (E (Fin.last w)) * s j (E 0)| ≤ C * C := fun E => by
      rw [abs_mul]; exact mul_le_mul (sb j _) (sb j _) (abs_nonneg _) hC
    have hΦb' : ∀ E, |Φ E| ≤ a * C^w := fun E =>
      (hΦb E).trans (mul_le_mul_of_nonneg_left ((le_abs_self _).trans (hPb E)) ha)
    have hint : Integrable (fun E : Fin (w+1) → Ω => Φ E * (lam j ^ p * (s j (E (Fin.last w)) * s j (E 0))))
        (Measure.pi fun _ => μ) :=
      prob_integrable (hΦm.mul (hm1.const_mul _)) (c := a * C^w * (lam j ^ p * (C * C))) fun E => by
        rw [abs_mul, abs_mul, abs_of_nonneg (pow_nonneg (hpos j) p)]
        exact mul_le_mul (hΦb' E) (mul_le_mul_of_nonneg_left (hb1 E) (pow_nonneg (hpos j) p))
          (mul_nonneg (pow_nonneg (hpos j) p) (abs_nonneg _)) (mul_nonneg ha (pow_nonneg hC w))
    refine ⟨hint, ?_⟩
    have hint2 : Integrable (fun E : Fin (w+1) → Ω => (a * lam j ^ p) * (P E * (|s j (E 0)| * |s j (E (Fin.last w))|)))
        (Measure.pi fun _ => μ) := by
      refine Integrable.const_mul (prob_integrable (hPm.mul (((sm j).comp_measurable (measurable_pi_apply 0)).norm.mul
        ((sm j).comp_measurable (measurable_pi_apply (Fin.last w))).norm)) (c := C^w * (C * C)) fun E => ?_) _
      change |P E * (|s j (E 0)| * |s j (E (Fin.last w))|)| ≤ _
      rw [abs_mul, abs_mul, abs_abs, abs_abs]
      exact mul_le_mul (hPb E) (mul_le_mul (sb j _) (sb j _) (abs_nonneg _) hC) (by positivity) (pow_nonneg hC w)
    calc ∫ E, ‖Φ E * (lam j ^ p * (s j (E (Fin.last w)) * s j (E 0)))‖ ∂(Measure.pi fun _ : Fin (w+1) => μ)
        ≤ ∫ E, (a * lam j ^ p) * (P E * (|s j (E 0)| * |s j (E (Fin.last w))|)) ∂(Measure.pi fun _ : Fin (w+1) => μ) := by
          refine integral_mono hint.norm hint2 fun E => ?_
          change ‖Φ E * (lam j ^ p * (s j (E (Fin.last w)) * s j (E 0)))‖ ≤ _
          rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_mul, abs_of_nonneg (pow_nonneg (hpos j) p)]
          have h3 : 0 ≤ lam j ^ p * (|s j (E (Fin.last w))| * |s j (E 0)|) :=
            mul_nonneg (pow_nonneg (hpos j) p) (by positivity)
          calc |Φ E| * (lam j ^ p * (|s j (E (Fin.last w))| * |s j (E 0)|))
              ≤ a * P E * (lam j ^ p * (|s j (E (Fin.last w))| * |s j (E 0)|)) := mul_le_mul_of_nonneg_right (hΦb E) h3
            _ = _ := by ring
      _ = a * lam j ^ p * ∫ E, P E * (|s j (E 0)| * |s j (E (Fin.last w))|) ∂(Measure.pi fun _ : Fin (w+1) => μ) :=
          integral_const_mul _ _
      _ ≤ a * lam j ^ p * (lam top ^ w * lam j ^ 2) :=
          mul_le_mul_of_nonneg_left (hIj j) (mul_nonneg ha (pow_nonneg (hpos j) p))
      _ = a * lam top ^ w * lam j ^ (p+2) := by ring
  -- the leading number
  set B : ℝ := ∫ E, Φ E * (s top (E (Fin.last w)) * s top (E 0)) ∂(Measure.pi fun _ : Fin (w+1) => μ) with hB
  have hBle : |B| ≤ a * lam top ^ (w+2) := by
    have h3 := (hterm 0 top).2
    simp only [pow_zero, one_mul, zero_add] at h3
    refine (abs_integral_le_integral_abs).trans ?_
    refine h3.trans (le_of_eq ?_)
    rw [pow_add]; ring
  have hlw : 0 < lam top ^ (w+2) := pow_pos hl _
  refine ⟨B / lam top ^ (w+2), by rw [abs_div, abs_of_pos hlw, div_le_iff₀ hlw]; exact hBle, fun m hm => ?_⟩
  obtain ⟨p, rfl⟩ := Nat.exists_eq_add_of_le hm
  have ep : w + p + 1 - w = p + 1 := by omega
  have ep2 : w + p + 2 - w = p + 2 := by omega
  rw [ep, ep2]
  -- the sum over the members
  have hsumint := hasSum_integral_of_summable_integral_norm (μ := Measure.pi fun _ : Fin (w+1) => μ)
    (F := fun j (E : Fin (w+1) → Ω) => Φ E * (lam j ^ p * (s j (E (Fin.last w)) * s j (E 0))))
    (fun j => (hterm p j).1)
    (Summable.of_nonneg_of_le (fun j => integral_nonneg fun _ => norm_nonneg _) (fun j => (hterm p j).2)
      ((htr p).summable.mul_left _))
  have hN : ∫ E : Fin (w+1) → Ω, Φ E * ((op μ (half K τ 1))^[p + 1] (fun v => half K τ 1 v (E 0))) (E (Fin.last w))
      ∂(Measure.pi fun _ => μ) = ∫ E, ∑' j, Φ E * (lam j ^ p * (s j (E (Fin.last w)) * s j (E 0)))
        ∂(Measure.pi fun _ : Fin (w+1) => μ) :=
    integral_congr_ae (Eventually.of_forall fun E => ((hexp p (E 0) (E (Fin.last w))).mul_left (Φ E)).tsum_eq.symm)
  rw [hN]
  set J : ι → ℝ := fun j => ∫ E, Φ E * (lam j ^ p * (s j (E (Fin.last w)) * s j (E 0))) ∂(Measure.pi fun _ : Fin (w+1) => μ)
    with hJ
  have hJtop : J top = lam top ^ (w + p + 2) * (B / lam top ^ (w+2)) := by
    have e : J top = lam top ^ p * B := by
      rw [hB, ← integral_const_mul]
      exact integral_congr_ae (Eventually.of_forall fun E => by
        change Φ E * (lam top ^ p * (s top (E (Fin.last w)) * s top (E 0))) =
          lam top ^ p * (Φ E * (s top (E (Fin.last w)) * s top (E 0))); ring)
    rw [e, show w + p + 2 = p + (w + 2) by ring, pow_add]
    field_simp
  classical
  have h11 := hsumint.sub (hasSum_ite_eq top (J top))
  rw [← hJtop]
  have h12 : HasSum (fun j => (if j = top then 0 else (lam j / lam top) ^ (p+2)) * (a * lam top ^ (w + p + 2)))
      (exc lam top (p+2) * (a * lam top ^ (w + p + 2))) := by
    have h13 := (summable_exc hsp (show 2 ≤ p + 2 by omega)).hasSum.mul_right (a * lam top ^ (w + p + 2))
    exact h13
  have h14 := tsum_of_norm_bounded h12 (f := fun j => J j - if j = top then J top else 0) (fun j => ?_)
  · rw [h11.tsum_eq, Real.norm_eq_abs] at h14
    refine h14.trans (le_of_eq ?_)
    ring
  · by_cases hj : j = top
    · subst hj; simp
    · rw [if_neg hj, if_neg hj, sub_zero]
      have h15 : ‖J j‖ ≤ a * lam top ^ w * lam j ^ (p+2) := (norm_integral_le_integral_norm _).trans (hterm p j).2
      refine h15.trans (le_of_eq ?_)
      rw [div_pow, show w + p + 2 = (p + 2) + w by ring, pow_add (lam top) (p+2) w]
      have h16 : lam top ^ (p+2) ≠ 0 := pow_ne_zero _ hl.ne'
      field_simp

end YMR110x
#print axioms YMR110x.int_first
#print axioms YMR110x.chain_first
#print axioms YMR110x.class_sum'
#print axioms YMR110x.window_near
