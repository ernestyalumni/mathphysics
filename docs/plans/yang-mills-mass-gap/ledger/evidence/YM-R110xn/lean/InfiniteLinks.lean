import SliceState
import InfiniteChain
/-!
# YM-R110x: the integral over the links between the slices, for a function of several slices

* `kap3 β V h W`: the weight of one step of the time with the links `h` between the slices `V` and `W`;  `weight_split`: the weight
  of a field is the product of these weights over the steps.
* `Phi β f`: a function of the slices `0, …, w` and of the links between them, averaged over the links with the weight.
* `nx`: the slice with which the slice `t` is compared (`Slices.nxt` on `Fin (m+2)`).
* `inner_window`: the integral over all links between the slices.
* `num_window`: the integral of such a function with the weight of the class `b` is an integral over closed chains of the
  transfer kernel in which `w + 1` points carry the function `Phi`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped BigOperators

section Lattice
variable {M : Fin 3 → ℕ} [∀ i, NeZero (M i)] {β : ℝ}

/-- The weight of one step, with the links between the slices. -/
def kap3 (β : ℝ) (V : Space M) (h : Tim M) (W : Space M) : ℝ := wt β V * wt β W * Real.exp (-β * dis V (gact h W))

theorem kap3_nonneg (V : Space M) (h : Tim M) (W : Space M) : 0 ≤ kap3 β V h W :=
  mul_nonneg (mul_nonneg (wt_pos V).le (wt_pos W).le) (Real.exp_pos _).le

theorem kap3_le (hβ : 0 ≤ β) (V : Space M) (h : Tim M) (W : Space M) : kap3 β V h W ≤ 1 := by
  have h1 := (le_abs_self _).trans (exp_dis_le hβ V (gact h W))
  have h2 := wt_le hβ V
  have h3 := wt_le hβ W
  have h4 : wt β V * wt β W ≤ 1 := mul_le_one₀ h2 (wt_pos W).le h3
  exact mul_le_one₀ h4 (Real.exp_pos _).le h1

theorem kap3_int (V W : Space M) : ∫ h, kap3 β V h W ∂tmm M = ker β V W := by
  unfold kap3 ker av
  exact integral_const_mul _ _

theorem kap3_cont {X : Type*} [TopologicalSpace X] {V W : X → Space M} {h : X → Tim M} (hV : Continuous V) (hh : Continuous h)
    (hW : Continuous W) : Continuous fun x => kap3 β (V x) (h x) (W x) :=
  ((wt_cont.comp hV).mul (wt_cont.comp hW)).mul (exp_dis_cont hV (gact_cont hh hW))

theorem ker_nonneg (V W : Space M) : 0 ≤ ker β V W := by
  rw [← kap3_int]; exact integral_nonneg fun h => kap3_nonneg V h W

theorem weight_split {n : ℕ} [NeZero n] (b : Bool) (V : ZMod n → Space M) (g : ZMod n → Tim M) :
    Real.exp (-β * action b (glue (V, g))) = ∏ t, kap3 β (V t) (g t) (nxt b V t) := by
  have h4 : ∀ t, wt β (nxt b V t) = wt β (V (t+1)) := by
    intro t; unfold nxt; split_ifs
    · exact wt_flip _
    · rfl
  have h5 : ∏ t, wt β (V (t+1)) = ∏ t, wt β (V t) := Equiv.prod_comp (Equiv.addRight (1 : ZMod n)) fun t => wt β (V t)
  unfold kap3
  rw [Finset.prod_mul_distrib, action_split, Finset.prod_mul_distrib]
  simp only [h4]
  rw [h5, ← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib, Finset.mul_sum, Real.exp_sum]
  refine Finset.prod_congr rfl fun t _ => ?_
  unfold wt
  rw [← Real.exp_add, ← Real.exp_add]
  congr 1
  ring

/-- The weight of a window: the function averaged over the links between the slices. -/
def Phi {w : ℕ} (β : ℝ) (f : (Fin (w+1) → Space M) × (Fin w → Tim M) → ℝ) (E : Fin (w+1) → Space M) : ℝ :=
  ∫ g : Fin w → Tim M, f (E, g) * ∏ i : Fin w, kap3 β (E i.castSucc) (g i) (E i.succ) ∂(Measure.pi fun _ => tmm M)

theorem Phi_meas {w : ℕ} {f : (Fin (w+1) → Space M) × (Fin w → Tim M) → ℝ} (hf : Measurable f) :
    StronglyMeasurable (Phi β f) := by
  have h1 : StronglyMeasurable (Function.uncurry fun (E : Fin (w+1) → Space M) (g : Fin w → Tim M) =>
      f (E, g) * ∏ i : Fin w, kap3 β (E i.castSucc) (g i) (E i.succ)) := by
    refine hf.stronglyMeasurable.mul (Continuous.stronglyMeasurable ?_)
    exact continuous_finsetProd _ fun i _ => kap3_cont ((continuous_apply _).comp continuous_fst)
      ((continuous_apply _).comp continuous_snd) ((continuous_apply _).comp continuous_fst)
  exact h1.integral_prod_right

theorem Phi_le {w : ℕ} {f : (Fin (w+1) → Space M) × (Fin w → Tim M) → ℝ} {a : ℝ}
    (ha : ∀ p, |f p| ≤ a) (E : Fin (w+1) → Space M) :
    |Phi β f E| ≤ a * ∏ i : Fin w, ker β (E i.castSucc) (E i.succ) := by
  have h0 : ∀ g : Fin w → Tim M, 0 ≤ ∏ i : Fin w, kap3 β (E i.castSucc) (g i) (E i.succ) := fun g =>
    Finset.prod_nonneg fun i _ => kap3_nonneg _ _ _
  have hc : Continuous fun g : Fin w → Tim M => ∏ i : Fin w, kap3 β (E i.castSucc) (g i) (E i.succ) :=
    continuous_finsetProd _ fun i _ => kap3_cont continuous_const (continuous_apply _) continuous_const
  have hi : Integrable (fun g : Fin w → Tim M => a * ∏ i : Fin w, kap3 β (E i.castSucc) (g i) (E i.succ))
      (Measure.pi fun _ => tmm M) :=
    (hc.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)).const_mul a
  have h1 : ‖∫ g : Fin w → Tim M, f (E, g) * ∏ i : Fin w, kap3 β (E i.castSucc) (g i) (E i.succ) ∂(Measure.pi fun _ => tmm M)‖ ≤
      ∫ g : Fin w → Tim M, a * ∏ i : Fin w, kap3 β (E i.castSucc) (g i) (E i.succ) ∂(Measure.pi fun _ => tmm M) := by
    refine norm_integral_le_of_norm_le hi (Eventually.of_forall fun g => ?_)
    rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (h0 g)]
    exact mul_le_mul_of_nonneg_right (ha _) (h0 g)
  rw [← Real.norm_eq_abs]
  refine h1.trans (le_of_eq ?_)
  rw [integral_const_mul]
  congr 1
  have h := integral_fintype_prod_eq_prod (μ := fun _ : Fin w => tmm M)
    (f := fun (i : Fin w) (h : Tim M) => kap3 β (E i.castSucc) h (E i.succ))
  exact h.trans (Finset.prod_congr rfl fun i _ => kap3_int _ _)

/-! ### The integral over the links between the slices -/

section Step
variable {m : ℕ}

omit [∀ i, NeZero (M i)] in
/-- The slice with which the slice `t` is compared. -/
def nx (b : Bool) (V : Fin (m+2) → Space M) (t : Fin (m+2)) : Space M :=
  if b = true ∧ t = -1 then flip (V (t + 1)) else V (t + 1)

omit [∀ i, NeZero (M i)] in
theorem nx_cast (b : Bool) (V : Fin (m+2) → Space M) (t : Fin (m+1)) : nx b V t.castSucc = V t.succ := by
  unfold nx
  have hlast : Fin.last (m+1) = -1 := eq_neg_of_add_eq_zero_left (Fin.last_add_one (m+1))
  have h3 : ¬ (b = true ∧ t.castSucc = -1) := by
    rintro ⟨-, h⟩
    rw [← hlast] at h
    exact absurd h (Fin.castSucc_lt_last t).ne
  rw [if_neg h3, Fin.coeSucc_eq_succ]

omit [∀ i, NeZero (M i)] in
theorem nx_last (b : Bool) (V : Fin (m+2) → Space M) : nx b V (Fin.last (m+1)) = if b = true then flip (V 0) else V 0 := by
  unfold nx
  have hlast : Fin.last (m+1) = -1 := eq_neg_of_add_eq_zero_left (Fin.last_add_one (m+1))
  rw [Fin.last_add_one]
  by_cases hb : b = true
  · rw [if_pos ⟨hb, hlast⟩, if_pos hb]
  · rw [if_neg fun h => hb h.1, if_neg hb]

omit [∀ i, NeZero (M i)] in
theorem nx_win {w : ℕ} (hw : w ≤ m) (h1 : w + 1 ≤ m + 2) (h2 : w ≤ m + 2) (b : Bool) (V : Fin (m+2) → Space M) (i : Fin w) :
    nx b V (Fin.castLE h2 i) = V (Fin.castLE h1 i.succ) := by
  have e := nx_cast b V (Fin.castLE (hw.trans (Nat.le_succ m)) i)
  have e1 : (Fin.castLE (hw.trans (Nat.le_succ m)) i).castSucc = Fin.castLE h2 i := Fin.ext rfl
  have e2 : (Fin.castLE (hw.trans (Nat.le_succ m)) i).succ = Fin.castLE h1 i.succ := Fin.ext rfl
  rwa [e1, e2] at e

attribute [local irreducible] kap3 ker

theorem win_prod {w : ℕ} (hw : w ≤ m) (h1 : w + 1 ≤ m + 2) (h2 : w ≤ m + 2) (b : Bool) (V : Fin (m+2) → Space M)
    (g : Fin w → Tim M) : ∏ i : Fin w, kap3 β (V (Fin.castLE h2 i)) (g i) (nx b V (Fin.castLE h2 i)) =
      ∏ i : Fin w, kap3 β (V (Fin.castLE h1 i.castSucc)) (g i) (V (Fin.castLE h1 i.succ)) := by
  refine Finset.prod_congr rfl fun i _ => ?_
  rw [nx_win hw h1 h2]
  have e1 : (Fin.castLE h2 i) = Fin.castLE h1 i.castSucc := Fin.ext rfl
  rw [e1]

theorem last_prod {w : ℕ} (hw : w ≤ m) (b : Bool) (V : Fin (m+2) → Space M) :
    ∏ t : Fin (m+2), (if (t : ℕ) < w then (1:ℝ) else ∫ h, kap3 β (V t) h (nx b V t) ∂tmm M) =
      (∏ t : Fin (m+1), if (t : ℕ) < w then 1 else ker β (V t.castSucc) (V t.succ)) *
        ker β (V (Fin.last (m+1))) (if b = true then flip (V 0) else V 0) := by
  rw [Fin.prod_univ_castSucc]
  have e4 : ¬ ((Fin.last (m+1) : Fin (m+2)) : ℕ) < w := by rw [Fin.val_last]; omega
  rw [if_neg e4, kap3_int, nx_last]
  congr 1
  refine Finset.prod_congr rfl fun t _ => ?_
  rw [Fin.val_castSucc]
  split_ifs
  · rfl
  · rw [kap3_int, nx_cast]

/-- The integral over the links between the slices, for a function of a window. -/
theorem inner_window {w : ℕ} (hw : w ≤ m) (h1 : w + 1 ≤ m + 2) (h2 : w ≤ m + 2) (b : Bool)
    (f : (Fin (w+1) → Space M) × (Fin w → Tim M) → ℝ) (V : Fin (m+2) → Space M) :
    ∫ g : Fin (m+2) → Tim M, f (fun i => V (Fin.castLE h1 i), fun i => g (Fin.castLE h2 i)) *
        ∏ t : Fin (m+2), kap3 β (V t) (g t) (nx b V t) ∂(Measure.pi fun _ => tmm M) =
      Phi β f (fun i => V (Fin.castLE h1 i)) *
        ((∏ t : Fin (m+1), if (t : ℕ) < w then 1 else ker β (V t.castSucc) (V t.succ)) *
          ker β (V (Fin.last (m+1))) (if b = true then flip (V 0) else V 0)) := by
  have h := int_first (ν := tmm M) w (m+2) h2 (fun t h => kap3 β (V t) h (nx b V t))
    (fun g' => f (fun i => V (Fin.castLE h1 i), g'))
  refine h.trans ?_
  rw [last_prod hw b V]
  congr 1
  unfold Phi
  refine integral_congr_ae (Eventually.of_forall fun g' => ?_)
  exact congrArg (fun z => f (fun i => V (Fin.castLE h1 i), g') * z) (win_prod hw h1 h2 b V g')
end Step

/-! ### The integral over the slices -/

/-- The weight of a field on the box with `m + 2` slices. -/
theorem weight_fin {m : ℕ} (b : Bool) (V : Fin (m+2) → Space M) (g : Fin (m+2) → Tim M) :
    Real.exp (-β * action b (glue (n := m+2) (V, g))) = ∏ t : Fin (m+2), kap3 β (V t) (g t) (nx b V t) :=
  weight_split (n := m+2) b V g

section Num
variable {w m : ℕ} (hβ : 0 ≤ β) (hw : w ≤ m) (h1 : w + 1 ≤ m + 2) (h2 : w ≤ m + 2) (b : Bool)
  {f : (Fin (w+1) → Space M) × (Fin w → Tim M) → ℝ} (hf : Measurable f) {a : ℝ} (ha : ∀ p, |f p| ≤ a)
  {F : Field (sd (m+2) M) → ℝ} (hFm : Measurable F)
  (hF : ∀ (V : Fin (m+2) → Space M) (g : Fin (m+2) → Tim M),
    F (glue (n := m+2) (V, g)) = f (fun i => V (Fin.castLE h1 i), fun i => g (Fin.castLE h2 i)))

include hβ ha hFm hF in
theorem num_glue : ∫ U, F U * Real.exp (-β * action b U) ∂links (sd (m+2) M) =
    ∫ V : Fin (m+2) → Space M, ∫ g : Fin (m+2) → Tim M, f (fun i => V (Fin.castLE h1 i), fun i => g (Fin.castLE h2 i)) *
      ∏ t : Fin (m+2), kap3 β (V t) (g t) (nx b V t) ∂(Measure.pi fun _ => tmm M) ∂(Measure.pi fun _ => spm M) := by
  have hc : Continuous fun U : Field (sd (m+2) M) => Real.exp (-β * action b U) :=
    Real.continuous_exp.comp (continuous_const.mul (continuous_action b))
  have hm : Measurable fun U : Field (sd (m+2) M) => F U * Real.exp (-β * action b U) := hFm.mul hc.measurable
  have e2 : ∫ U, F U * Real.exp (-β * action b U) ∂links (sd (m+2) M) =
      ∫ p : (Fin (m+2) → Space M) × (Fin (m+2) → Tim M), F (glue (n := m+2) p) * Real.exp (-β * action b (glue (n := m+2) p))
        ∂((Measure.pi fun _ : Fin (m+2) => spm M).prod (Measure.pi fun _ : Fin (m+2) => tmm M)) := by
    have e3 := (glue_mp (n := m+2) (M := M)).map_eq
    rw [← e3, integral_map glue_cont.measurable.aemeasurable hm.stronglyMeasurable.aestronglyMeasurable]
    rfl
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha (fun _ => 1, fun _ => 1))
  have hgm : Measurable fun p : (Fin (m+2) → Space M) × (Fin (m+2) → Tim M) => (glue (n := m+2) p : Field (sd (m+2) M)) :=
    (glue_cont (n := m+2) (M := M)).measurable
  have hi : Integrable (fun p : (Fin (m+2) → Space M) × (Fin (m+2) → Tim M) =>
      F (glue (n := m+2) p) * Real.exp (-β * action b (glue (n := m+2) p)))
      ((Measure.pi fun _ : Fin (m+2) => spm M).prod (Measure.pi fun _ : Fin (m+2) => tmm M)) := by
    refine prob_integrable (hm.comp hgm).stronglyMeasurable (c := a * 1) fun p => ?_
    obtain ⟨V, g⟩ := p
    change |F (glue (n := m+2) (V, g)) * Real.exp (-β * action b (glue (n := m+2) (V, g)))| ≤ _
    rw [abs_mul, hF V g, weight_fin, Finset.abs_prod]
    refine mul_le_mul (ha _) (Finset.prod_le_one (fun _ _ => abs_nonneg _) fun t _ => ?_)
      (Finset.prod_nonneg fun _ _ => abs_nonneg _) ha0
    rw [abs_of_nonneg (kap3_nonneg _ _ _)]; exact kap3_le hβ _ _ _
  rw [e2, integral_prod _ hi]
  refine integral_congr_ae (Eventually.of_forall fun V => integral_congr_ae (Eventually.of_forall fun g => ?_))
  change F (glue (n := m+2) (V, g)) * Real.exp (-β * action b (glue (n := m+2) (V, g))) = _
  rw [hF V g, weight_fin]

attribute [local irreducible] kap3 ker Phi

/-- The weight of a window is bounded by the bound of the function. -/
theorem Phi_bound (hβ : 0 ≤ β) {w : ℕ} {f : (Fin (w+1) → Space M) × (Fin w → Tim M) → ℝ} {a : ℝ} (ha : ∀ p, |f p| ≤ a)
    (E : Fin (w+1) → Space M) : |Phi β f E| ≤ a := by
  have ha0 : 0 ≤ a := (abs_nonneg _).trans (ha (fun _ => 1, fun _ => 1))
  refine (Phi_le ha E).trans ?_
  have h3 : ∏ i : Fin w, ker β (E i.castSucc) (E i.succ) ≤ 1 := Finset.prod_le_one (fun _ _ => ker_nonneg _ _) fun i _ =>
    (le_abs_self _).trans (ker_bound hβ _ _)
  nlinarith

/-- The end of the chain in the class `b`: the kernel to the slice 0, with the center symmetry in class b. -/
def endK (β : ℝ) (b : Bool) (u v : Space M) : ℝ := ker β v (if b = true then flip u else u)

theorem endK_meas (hβ : 0 ≤ β) (b : Bool) : StronglyMeasurable (Function.uncurry (endK (M := M) β b)) := by
  have hfl : Measurable fun u : Space M => if b = true then flip u else u := by
    cases b
    · exact measurable_id
    · exact flip_mp.measurable
  exact (ker_good (M := M) hβ).meas.comp_measurable (measurable_snd.prodMk (hfl.comp measurable_fst))

theorem endK_bound (hβ : 0 ≤ β) (b : Bool) (u v : Space M) : |endK β b u v| ≤ 1 := ker_bound hβ _ _

include hw in
theorem inner_end (V : Fin (m+2) → Space M) : (∫ g : Fin (m+2) → Tim M,
      f (fun i => V (Fin.castLE h1 i), fun i => g (Fin.castLE h2 i)) *
        ∏ t : Fin (m+2), kap3 β (V t) (g t) (nx b V t) ∂(Measure.pi fun _ => tmm M)) =
      Phi β f (fun i => V (Fin.castLE h1 i)) *
        (∏ t : Fin (m+1), if (t : ℕ) < w then 1 else ker β (V t.castSucc) (V t.succ)) *
          endK β b (V 0) (V (Fin.last (m+1))) :=
  (inner_window hw h1 h2 b f V).trans (mul_assoc _ _ _).symm

attribute [local irreducible] endK

include hβ hw hf ha hFm hF in
/-- **The integral of a function of a window as an integral over closed chains.** -/
theorem num_window : ∫ U, F U * Real.exp (-β * action b U) ∂links (sd (m+2) M) =
      ∫ E : Fin (w+1) → Space M, Phi β f E * ((op (spm M) (ker β))^[m + 1 - w] (endK β b (E 0))) (E (Fin.last w))
          ∂(Measure.pi fun _ => spm M) := by
  have hker := ker_good (M := M) hβ
  have key := chain_first (μ := spm M) (K := ker β) hker.meas hker.bound w (m+1) (hw.trans (Nat.le_succ m)) (Phi β f) a
    (Phi_meas hf) (Phi_bound hβ ha) (endK β b) 1 (endK_meas hβ b) (endK_bound hβ b)
  refine (num_glue hβ h1 h2 b ha hFm hF).trans (Eq.trans ?_ key)
  exact integral_congr_ae (Eventually.of_forall fun V => inner_end hw h1 h2 b V)
end Num
end Lattice

end YMR110x
#print axioms YMR110x.inner_window
#print axioms YMR110x.num_window
