import DetFlip
import DetTop
/-!
# YM-R110xw: one detector on the circle

`detector`: let `l = 2 h`, let `y > h` be the length of a circle and let `O`, `0 ≤ O ≤ 1`, be a measurable function of the links of
`K + 1` independent copies of the SU(2) field in a cell `[0, h] × [0, h] × (small torus)` that does not depend on the links on the
sides of the cell.  Let `f = stack β a b` be the function that changes the sign of a stack of plaquettes inside the cell, `c` a real
number and `e = O - c f`.  Then

  `(1 + 2 c) λ₁^h λ₀^(K h) ≤ λ₀^((K+1) h) + 2 (I4 · λ₀'^((K+1) l))^(1/4)`,

where `λ₀`, `λ₁` are the largest eigenvalues of the transfer matrix on the circle `y` in the sectors `ε = 1`, `ε = -1` of the center
symmetry, `λ₀'` is the largest eigenvalue for `ε = 1` on the circle `2 y - l`, and `I4 = I4 β e` is the integral over the box with
the sides `l, l, l, l`, class `false`, of the product of the four reflected copies of `e` with the Wilson weights.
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

/-! ### Quadratic forms of kernels -/

section Quad
variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {S S' : Ω → Ω → ℝ} {φ : Ω → ℝ}

/-- The quadratic form of a kernel. -/
def qf (μ : Measure Ω) (φ : Ω → ℝ) (S : Ω → Ω → ℝ) : ℝ := ∫ u, ∫ v, φ u * S u v * φ v ∂μ ∂μ

theorem BK.lin (hS : BK S) (hS' : BK S') (a b : ℝ) : BK fun u v => a * S u v + b * S' u v := by
  obtain ⟨d, hd⟩ := hS.bd
  obtain ⟨d', hd'⟩ := hS'.bd
  refine ⟨(hS.meas.const_mul a).add (hS'.meas.const_mul b), |a| * d + |b| * d', fun u v => ?_⟩
  refine (abs_add_le _ _).trans (add_le_add ?_ ?_)
  · rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hd u v) (abs_nonneg _)
  · rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hd' u v) (abs_nonneg _)

theorem qf_prod (hS : BK S) (hφ : BM φ) : Integrable (fun p : Ω × Ω => φ p.1 * S p.1 p.2 * φ p.2) (μ.prod μ) ∧
    qf μ φ S = ∫ p, φ p.1 * S p.1 p.2 * φ p.2 ∂(μ.prod μ) := by
  obtain ⟨c, hc⟩ := hφ.2
  obtain ⟨d, hd⟩ := hS.bd
  have hi : Integrable (fun p : Ω × Ω => φ p.1 * S p.1 p.2 * φ p.2) (μ.prod μ) := by
    refine prob_integrable (c := c * d * c) (((hφ.1.comp_measurable measurable_fst).mul hS.meas).mul
      (hφ.1.comp_measurable measurable_snd)) fun p => ?_
    have h0 : 0 ≤ c := (abs_nonneg _).trans (hc p.1)
    have h1 : 0 ≤ d := (abs_nonneg _).trans (hd p.1 p.2)
    rw [abs_mul, abs_mul]
    exact mul_le_mul (mul_le_mul (hc _) (hd _ _) (abs_nonneg _) h0) (hc _) (abs_nonneg _) (mul_nonneg h0 h1)
  exact ⟨hi, (integral_prod _ hi).symm⟩

theorem qf_lin (hS : BK S) (hS' : BK S') (hφ : BM φ) (a b : ℝ) :
    qf μ φ (fun u v => a * S u v + b * S' u v) = a * qf μ φ S + b * qf μ φ S' := by
  rw [(qf_prod (μ := μ) (hS.lin hS' a b) hφ).2, (qf_prod (μ := μ) hS hφ).2, (qf_prod (μ := μ) hS' hφ).2, ← integral_const_mul,
    ← integral_const_mul, ← integral_add ((qf_prod hS hφ).1.const_mul a) ((qf_prod hS' hφ).1.const_mul b)]
  exact integral_congr_ae (Eventually.of_forall fun p => by ring)

theorem qf_abs (hS : BK S) (hS' : BK S') (hφ : BM φ) (hle : ∀ u v, |S u v| ≤ S' u v) :
    qf μ φ S ≤ qf μ (fun u => |φ u|) S' := by
  rw [(qf_prod (μ := μ) hS hφ).2, (qf_prod (μ := μ) hS' (abs_BM hφ)).2]
  refine integral_mono (qf_prod hS hφ).1 (qf_prod hS' (abs_BM hφ)).1 fun p => ?_
  refine (le_abs_self _).trans ?_
  change |φ p.1 * S p.1 p.2 * φ p.2| ≤ |φ p.1| * S' p.1 p.2 * |φ p.2|
  rw [abs_mul, abs_mul]
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (hle _ _) (abs_nonneg _)) (abs_nonneg _)

/-- A symmetry `z` in the kernel and an odd function. -/
theorem qf_odd [Group Ω] [MeasurableMul Ω] [Measure.IsMulLeftInvariant μ] (z : Ω) (hφ : ∀ v, φ (z * v) = -φ v)
    (hS : ∀ u v, S' u v = S u (z * v)) : qf μ φ S' = -qf μ φ S := by
  have h1 : ∀ u, ∫ v, φ u * S' u v * φ v ∂μ = -∫ v, φ u * S u v * φ v ∂μ := by
    intro u
    have h2 : ∀ v, φ u * S' u v * φ v = (fun w => -(φ u * S u w * φ w)) (z * v) := by
      intro v
      change _ = -(φ u * S u (z * v) * φ (z * v))
      rw [hS, hφ]
      ring
    calc ∫ v, φ u * S' u v * φ v ∂μ = ∫ v, (fun w => -(φ u * S u w * φ w)) (z * v) ∂μ :=
          integral_congr_ae (Eventually.of_forall h2)
      _ = ∫ w, -(φ u * S u w * φ w) ∂μ := integral_mul_left_eq_self (fun w => -(φ u * S u w * φ w)) z
      _ = -∫ v, φ u * S u v * φ v ∂μ := integral_neg _
  unfold qf
  rw [← integral_neg]
  exact integral_congr_ae (Eventually.of_forall h1)

/-- The inequality between the quadratic forms: `S₁` without a function, `SO` with `O`, `Sf` with `f`, `Se` with `O - c f`. -/
theorem split_abs {S₁ SO Sf Se : Ω → Ω → ℝ} (hφ : BM φ) (k₁ : BK S₁) (kO : BK SO) (kf : BK Sf) (c : ℝ)
    (he : ∀ u v, Se u v = 1 * SO u v + (-c) * Sf u v) (hO : ∀ u v, |1 * S₁ u v + (-2) * SO u v| ≤ S₁ u v)
    (hf : qf μ φ Sf = -qf μ φ S₁) : (1 + 2*c) * qf μ φ S₁ ≤ qf μ (fun u => |φ u|) S₁ + 2 * qf μ φ Se := by
  have h1 := qf_abs (μ := μ) (k₁.lin kO 1 (-2)) k₁ hφ hO
  rw [qf_lin k₁ kO hφ] at h1
  have h2 : qf μ φ Se = 1 * qf μ φ SO + (-c) * qf μ φ Sf := by
    rw [← qf_lin kO kf hφ]
    exact congrArg (qf μ φ) (funext fun u => funext fun v => he u v)
  rw [h2, hf]
  linarith
end Quad

theorem pow_alg (I C L : ℝ) (i K l : ℕ) :
    I ^ (2*(i+1)) * (C * L ^ ((2*i+2) * l)) ^ K = C ^ K * ((I * L ^ (K*l)) ^ 2) ^ (i+1) := by
  have e1 : (L ^ ((2*i+2) * l)) ^ K = ((L ^ (K*l)) ^ 2) ^ (i+1) := by
    rw [← pow_mul, ← pow_mul, ← pow_mul]; congr 1; ring
  rw [mul_pow C, e1, mul_pow I, mul_pow (I^2), ← pow_mul I]
  ring

/-- From the eighth power to the fourth root. -/
theorem root_four {x A : ℝ} (hA : 0 ≤ A) (h : x ^ 8 ≤ A ^ 2) : x ≤ A ^ ((1:ℝ)/4) := by
  have h9 : (x ^ 4) ^ 2 ≤ A ^ 2 := by rw [← pow_mul]; exact h
  have p4 : 0 ≤ x ^ 4 := by positivity
  have h4 : |x| ^ 4 ≤ A := by
    rw [pow_abs, abs_of_nonneg p4]
    exact (pow_le_pow_iff_left₀ p4 hA two_ne_zero).1 h9
  have h6 := Real.pow_rpow_inv_natCast (abs_nonneg x) (show (4:ℕ) ≠ 0 by norm_num)
  have h7 : (((4:ℕ) : ℝ))⁻¹ = (1:ℝ)/4 := by norm_num
  rw [h7] at h6
  calc x ≤ |x| := le_abs_self x
    _ = (|x| ^ 4) ^ ((1:ℝ)/4) := h6.symm
    _ ≤ A ^ ((1:ℝ)/4) := Real.rpow_le_rpow (by positivity) h4 (by norm_num)

section Product
variable {K : ℕ} {M : Fin 3 → ℕ} [∀ i, NeZero (M i)] {β : ℝ}

/-- The steps without a function, for a product of functions of the copies. -/
theorem one_prod (hβ : 0 ≤ β) {φs : Fin K → Space M → ℝ} (h : ∀ k, BM (φs k)) (n : ℕ) :
    qf (muK K M) (fun u => ∏ k, φs k (u k)) (winK (muK K M) (gaK K M) (stepK β) fun _ : Inn (SK K M) (TK K M) n => 1) =
      ∏ k, ∫ u, φs k u * (op (spm M) (ker β))^[n+1] (φs k) u ∂spm M := by
  have h1 := one_pair (μ := muK K M) (γ := gaK K M) (n := n) (stepK_good hβ) (prod_BM h) (prod_BM h)
  refine h1.trans (Eq.trans (integral_congr_ae (Eventually.of_forall fun u => ?_))
    (int_prod φs fun k => (op (spm M) (ker β))^[n+1] (φs k)))
  exact congrArg (fun t => (∏ k, φs k (u k)) * t) (congrFun (iter_prod (β := β) (n+1) φs) u)
end Product

section Main
variable {K y l m : ℕ} [NeZero y] [NeZero l] {β : ℝ}

theorem stack_cell (hl : l = 1 * ((m+1)+(m+1))) {a b : ℕ} (ha : 1 ≤ a) (ha' : a < m) (hb : 1 ≤ b) (hb' : b < m) :
    InCell (m+1) (stack (K := K) (l := l) β a b) := by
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
  have hs : ∀ c : ZMod l × ZMod l, plaq (U 0) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1 =
      plaq (V 0) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1 := fun c => by
    rw [plaq_at, plaq_at, hUV 0 _ _ c 0 A0 B0 (Or.inl rfl) (Or.inr (ne vb hb)),
      hUV 0 _ _ c 1 A1 B0 (Or.inr (ne va1 (by omega))) (Or.inl rfl),
      hUV 0 _ _ c 0 A0 B1 (Or.inl rfl) (Or.inr (ne vb1 (by omega))),
      hUV 0 _ _ c 1 A0 B0 (Or.inr (ne va ha)) (Or.inl rfl)]
  unfold stack
  rw [Finset.sum_congr rfl fun c _ => congrArg a0 (hs c)]

/-- The difference `O - c f` is a bounded measurable function of the cell. -/
theorem diff_props (hl : l = 1 * ((m+1)+(m+1))) {a b : ℕ} (ha : 1 ≤ a) (ha' : a < m) (hb : 1 ≤ b) (hb' : b < m)
    {O : FK (K+1) (sd l ![l, l, l]) → ℝ} (hOm : Measurable O) (hOb : ∃ d, ∀ U, |O U| ≤ d) (hO : InCell (m+1) O) (c : ℝ) :
    Measurable (fun U => O U - c * stack β a b U) ∧ (∃ d, ∀ U, |O U - c * stack β a b U| ≤ d) ∧
      InCell (m+1) fun U => O U - c * stack β a b U := by
  refine ⟨hOm.sub ((stack_cont β a b).measurable.const_mul c), ?_, fun U V hUV => ?_⟩
  · obtain ⟨d, hd⟩ := hOb
    obtain ⟨d', hd'⟩ := stack_bd (K := K) (l := l) β a b
    refine ⟨d + |c| * d', fun U => ?_⟩
    rw [sub_eq_add_neg]
    refine (abs_add_le _ _).trans (add_le_add (hd U) ?_)
    rw [abs_neg, abs_mul]; exact mul_le_mul_of_nonneg_left (hd' U) (abs_nonneg _)
  · change O U - c * stack β a b U = O V - c * stack β a b V
    rw [hO U V hUV, stack_cell hl ha ha' hb hb' U V hUV]

/-- The quadratic form of the detector in a unit function, bounded by the box (l, l, l, l). -/
theorem quad_bound (hβ : 0 ≤ β) (hl : l = 1 * ((m+1)+(m+1))) {n₂ y' : ℕ} [NeZero y'] (hy : y = 1 * ((m+1)+(n₂+1)))
    (hy' : y' = 1 * ((n₂+1)+(n₂+1))) {e : FK K (sd l ![l, l, l]) → ℝ} (hem : Measurable e) (heb : ∃ c, ∀ U, |e U| ≤ c)
    (he : InCell (m+1) e) (B : ZMod y) {ι₂ : Type} {lam₂ : ι₂ → ℝ} {top₂ : ι₂} (H₂ : Reads (Abox l 1 β) y' lam₂ top₂)
    {φ : SK K ![y, l, l] → ℝ} (hφ : BM φ) (hφ1 : ∫ v, φ v ^ 2 ∂muK K ![y, l, l] = 1) :
    qf (muK K ![y, l, l]) φ (kerE hl β (atB B e)) ≤ (I4 β e * lam₂ top₂ ^ (K*l)) ^ ((1:ℝ)/4) := by
  have hS : BK (kerE (K := K) (M := ![y, l, l]) hl β (atB B e)) :=
    winK_BK (stepK_good hβ) (wf_BM hl (atB_meas B hem) (heb.imp fun _ h U => h _))
  set x := qf (muK K ![y, l, l]) φ (kerE hl β (atB B e)) with hx
  have hI : 0 ≤ I4 β e := by rw [I4_eq hl hβ hem heb he]; exact hs_nonneg
  have hL : 0 ≤ lam₂ top₂ := H₂.1.top_pos.le
  have hA : 0 ≤ I4 β e * lam₂ top₂ ^ (K*l) := mul_nonneg hI (pow_nonneg hL _)
  have hl' : (m+1)+(m+1) = l := by rw [hl, Nat.one_mul]
  refine root_four hA (root_limit (C := (2 * (1 + exc lam₂ top₂ 2)) ^ K) (sq_nonneg _) fun i => ?_)
  haveI : NeZero ((2*i+2) * ((m+1)+(m+1))) := ⟨Nat.mul_ne_zero (by omega) (by omega)⟩
  have h1 : x ^ (2*(2*i+2)) ≤ loop (muK K ![y, l, l]) (sqK (muK K ![y, l, l]) (kerE hl β (atB B e))) (2*i) :=
    quad_le_loop (μ := muK K ![y, l, l]) hS hφ hφ1 (2*i)
  have h2 := chain_bound hl hβ (i := i) rfl hy hy' hem heb he B
  have h3 := box_le H₂ (n := (2*i+2) * ((m+1)+(m+1))) ((show 2 ≤ 2*i+2 by omega).trans (Nat.le_mul_of_pos_right _ (by omega)))
  have h4 : (0:ℝ) ≤ x ^ (2*(2*i+2)) := by rw [pow_mul]; exact pow_nonneg (sq_nonneg _) _
  have h5 : Z (sd y' ![(2*i+2) * ((m+1)+(m+1)), l, l]) false β ^ K ≤
      (2 * (1 + exc lam₂ top₂ 2) * lam₂ top₂ ^ ((2*i+2) * ((m+1)+(m+1)))) ^ K := pow_le_pow_left₀ (Z_pos _ _).le h3 K
  calc (x ^ 8) ^ (i+1) = (x ^ (2*(2*i+2))) ^ 2 := by rw [← pow_mul, ← pow_mul]; congr 1; ring
    _ ≤ loop (muK K ![y, l, l]) (sqK (muK K ![y, l, l]) (kerE hl β (atB B e))) (2*i) ^ 2 := pow_le_pow_left₀ h4 h1 2
    _ ≤ I4 β e ^ (2*(i+1)) * Z (sd y' ![(2*i+2) * ((m+1)+(m+1)), l, l]) false β ^ K := h2
    _ ≤ I4 β e ^ (2*(i+1)) * (2 * (1 + exc lam₂ top₂ 2) * lam₂ top₂ ^ ((2*i+2) * ((m+1)+(m+1)))) ^ K :=
        mul_le_mul_of_nonneg_left h5 (pow_nonneg hI _)
    _ = (2 * (1 + exc lam₂ top₂ 2)) ^ K * ((I4 β e * lam₂ top₂ ^ (K*l)) ^ 2) ^ (i+1) := by
        rw [hl']; exact pow_alg _ _ _ i K l

theorem detector_aux (hβ : 0 ≤ β) (hl : l = 1 * ((m+1)+(m+1))) {n₂ y' : ℕ} [NeZero y'] (hy : y = 1 * ((m+1)+(n₂+1)))
    (hy' : y' = 1 * ((n₂+1)+(n₂+1))) {a b : ℕ} (ha : 1 ≤ a) (ha' : a < m) (hb : 1 ≤ b) (hb' : b < m)
    {O : FK (K+1) (sd l ![l, l, l]) → ℝ} (hOm : Measurable O) (h0 : ∀ U, 0 ≤ O U) (h1 : ∀ U, O U ≤ 1) (hO : InCell (m+1) O)
    (c : ℝ) {ι₀ ι₁ ι₂ : Type} {lam₀ : ι₀ → ℝ} {lam₁ : ι₁ → ℝ} {lam₂ : ι₂ → ℝ} {top₀ : ι₀} {top₁ : ι₁} {top₂ : ι₂}
    (H₀ : Reads (Abox l 1 β) y lam₀ top₀) (H₁ : Reads (Abox l (-1) β) y lam₁ top₁) (H₂ : Reads (Abox l 1 β) y' lam₂ top₂) :
    (1 + 2*c) * (lam₁ top₁ ^ (m+1) * lam₀ top₀ ^ (K*(m+1))) ≤ lam₀ top₀ ^ ((K+1)*(m+1)) +
      2 * (I4 β (fun U => O U - c * stack β a b U) * lam₂ top₂ ^ ((K+1)*l)) ^ ((1:ℝ)/4) := by
  have hgood := stepK_good (K := K+1) (M := ![y, l, l]) hβ
  have hOb : ∃ d, ∀ U, |O U| ≤ d := ⟨1, fun U => abs_le.2 ⟨by linarith [h0 U], h1 U⟩⟩
  obtain ⟨hem, heb, hec⟩ := diff_props (β := β) hl ha ha' hb hb' hOm hOb hO c
  -- the kernels
  have bO := wf_BM (K := K+1) (M := ![y, l, l]) hl (atB_meas (-1 - ((b : ℕ) : ZMod y)) hOm) (hOb.imp fun _ h _ => h _)
  have bf := wf_BM (K := K+1) (M := ![y, l, l]) hl (atB_meas (-1 - ((b : ℕ) : ZMod y)) (stack_cont β a b).measurable)
    ((stack_bd (K := K) (l := l) β a b).imp fun _ h _ => h _)
  have b1 : BM fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => (1:ℝ) := ⟨stronglyMeasurable_const, 1, fun _ => by simp⟩
  have k₁ := winK_BK (μ := muK (K+1) ![y, l, l]) (γ := gaK (K+1) ![y, l, l]) hgood b1
  have kO := winK_BK (μ := muK (K+1) ![y, l, l]) (γ := gaK (K+1) ![y, l, l]) hgood bO
  have kf := winK_BK (μ := muK (K+1) ![y, l, l]) (γ := gaK (K+1) ![y, l, l]) hgood bf
  -- the eigenfunctions
  obtain ⟨⟨φ₀, b₀, s₀, n₀, t₀⟩, -⟩ := sector hβ (Or.inl rfl) H₀
  obtain ⟨⟨φ₁, b₁, s₁, n₁, t₁⟩, -⟩ := sector hβ (Or.inr rfl) H₁
  obtain ⟨φs, z0s, zss⟩ : ∃ φs : Fin (K+1) → Space ![y, l, l] → ℝ, φs 0 = φ₁ ∧ ∀ k : Fin K, φs k.succ = φ₀ :=
    ⟨Fin.cons (α := fun _ => Space ![y, l, l] → ℝ) φ₁ fun _ => φ₀, rfl, fun _ => rfl⟩
  have hφs : ∀ k, BM (φs k) := fun k => by
    refine Fin.cases ?_ (fun k => ?_) k
    · rw [z0s]; exact b₁
    · rw [zss]; exact b₀
  have hφ : BM fun u : SK (K+1) ![y, l, l] => ∏ k, φs k (u k) := prod_BM hφs
  have hφ1 : ∫ v : SK (K+1) ![y, l, l], (∏ k, φs k (v k)) ^ 2 ∂muK (K+1) ![y, l, l] = 1 := by
    have e0 : ∀ v : SK (K+1) ![y, l, l], (∏ k, φs k (v k)) ^ 2 = (∏ k, φs k (v k)) * ∏ k, φs k (v k) := fun v => sq _
    refine (integral_congr_ae (Eventually.of_forall e0)).trans ((int_prod φs φs).trans (Finset.prod_eq_one fun k _ => ?_))
    refine Fin.cases ?_ (fun k => ?_) k
    · rw [z0s]; exact (integral_congr_ae (Eventually.of_forall fun u => (sq (φ₁ u)).symm)).trans n₁
    · rw [zss]; exact (integral_congr_ae (Eventually.of_forall fun u => (sq (φ₀ u)).symm)).trans n₀
  have hφo : ∀ v : SK (K+1) ![y, l, l], ∏ k, φs k ((z0 K y l * v) k) = -∏ k, φs k (v k) := by
    intro v
    rw [Fin.prod_univ_succ, Fin.prod_univ_succ]
    have e0 : φs 0 ((z0 K y l * v) 0) = -φs 0 (v 0) := by
      rw [z0s, z0_zero, s₁]; ring
    have e1 : ∀ k : Fin K, φs k.succ ((z0 K y l * v) k.succ) = φs k.succ (v k.succ) := fun k => by rw [z0_succ]
    rw [e0, Finset.prod_congr rfl fun k _ => e1 k]
    ring
  -- the steps without a function
  have T1 := one_prod (K := K+1) (M := ![y, l, l]) hβ hφs m
  have T1' : ∏ k : Fin (K+1), ∫ u, φs k u * (op (spm ![y, l, l]) (ker β))^[m+1] (φs k) u ∂spm ![y, l, l] =
      lam₁ top₁ ^ (m+1) * lam₀ top₀ ^ (K*(m+1)) := by
    have e1 : ∀ k : Fin K, ∫ u, φs k.succ u * (op (spm ![y, l, l]) (ker β))^[m+1] (φs k.succ) u ∂spm ![y, l, l] =
        lam₀ top₀ ^ (m+1) := fun k => by rw [zss]; exact t₀ (m+1)
    rw [Fin.prod_univ_succ, Finset.prod_congr rfl fun k _ => e1 k, z0s, t₁ (m+1), Finset.prod_const, Finset.card_univ,
      Fintype.card_fin, ← pow_mul, Nat.mul_comm (m+1) K]
  have hk0 : ∀ u v : Space ![y, l, l], 0 ≤ ker β u v := fun u v =>
    mul_nonneg (mul_nonneg (wt_pos u).le (wt_pos v).le) (integral_nonneg fun _ => (Real.exp_pos _).le)
  have T2 := one_prod (K := K+1) (M := ![y, l, l]) hβ (φs := fun k v => |φs k v|) (fun k => abs_BM (hφs k)) m
  have T2' : ∏ k : Fin (K+1), ∫ u, |φs k u| * (op (spm ![y, l, l]) (ker β))^[m+1] (fun v => |φs k v|) u ∂spm ![y, l, l] ≤
      lam₀ top₀ ^ ((K+1)*(m+1)) := by
    calc ∏ k : Fin (K+1), ∫ u, |φs k u| * (op (spm ![y, l, l]) (ker β))^[m+1] (fun v => |φs k v|) u ∂spm ![y, l, l] ≤
          ∏ _k : Fin (K+1), lam₀ top₀ ^ (m+1) := by
          refine Finset.prod_le_prod (fun k _ => integral_nonneg fun u => mul_nonneg (abs_nonneg _) ((abs_nonneg _).trans
            (iter_abs (ker_good (M := ![y, l, l]) hβ) hk0 (abs_BM (hφs k)) (abs_BM (hφs k)) (fun v => by rw [abs_abs]) (m+1) u)))
            fun k _ => ?_
          refine Fin.cases ?_ (fun k => ?_) k
          · rw [z0s]; exact sector_abs hβ (Or.inr rfl) H₀ b₁ s₁ n₁ (m+1)
          · rw [zss]; exact sector_abs hβ (Or.inl rfl) H₀ b₀ s₀ n₀ (m+1)
      _ = lam₀ top₀ ^ ((K+1)*(m+1)) := by
          rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin, ← pow_mul, Nat.mul_comm (m+1) (K+1)]
  have ea : (fun u : SK (K+1) ![y, l, l] => |∏ k, φs k (u k)|) = fun u => ∏ k, |φs k (u k)| := funext fun u => Finset.abs_prod _ _
  -- the stack of plaquettes
  have T3 := qf_odd (μ := muK (K+1) ![y, l, l]) (φ := fun u : SK (K+1) ![y, l, l] => ∏ k, φs k (u k)) (z0 K y l) hφo
    (stack_twist hl hβ ha ha' hb')
  -- the function `1 - 2 O`
  have T4 : ∀ u v, |1 * winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l]) (stepK β)
      (fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => (1:ℝ)) u v +
      (-2) * winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l]) (stepK β) (wf hl (atB (-1 - ((b : ℕ) : ZMod y)) O)) u v| ≤
      winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l]) (stepK β)
        (fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => (1:ℝ)) u v := by
    intro u v
    have h2 : ∀ p, |1 * (1:ℝ) + (-2) * wf hl (atB (-1 - ((b : ℕ) : ZMod y)) O) p| ≤ 1 := fun p => by
      have p0 : 0 ≤ wf hl (atB (-1 - ((b : ℕ) : ZMod y)) O) p := h0 _
      have p1 : wf hl (atB (-1 - ((b : ℕ) : ZMod y)) O) p ≤ 1 := h1 _
      rw [abs_le]; constructor <;> linarith
    have h3 := winK_dom hgood (μ := muK (K+1) ![y, l, l]) (γ := gaK (K+1) ![y, l, l]) (lin_BM b1 bO 1 (-2)) (a := 1) h2 u v
    have h4 := winK_lin (μ := muK (K+1) ![y, l, l]) (γ := gaK (K+1) ![y, l, l]) hgood b1 bO 1 (-2) u v
    exact (congrArg abs h4.symm).trans_le (h3.trans (le_of_eq (one_mul _)))
  -- the function `O - c f`
  have T5 : ∀ u v, kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) fun U => O U - c * stack β a b U) u v =
      1 * winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l]) (stepK β) (wf hl (atB (-1 - ((b : ℕ) : ZMod y)) O)) u v + (-c) *
        winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l]) (stepK β) (wf hl (atB (-1 - ((b : ℕ) : ZMod y)) (stack β a b))) u v := by
    intro u v
    refine Eq.trans ?_ (winK_lin (μ := muK (K+1) ![y, l, l]) (γ := gaK (K+1) ![y, l, l]) hgood bO bf 1 (-c) u v)
    refine congrArg (fun G => winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l]) (stepK β) G u v) (funext fun p => ?_)
    have e0 : ∀ s t : ℝ, s - c * t = 1 * s + -c * t := fun s t => by ring
    exact e0 _ _
  have T6 := quad_bound hβ hl hy hy' hem heb hec (-1 - ((b : ℕ) : ZMod y)) H₂ hφ hφ1
  have T7 := split_abs (μ := muK (K+1) ![y, l, l]) hφ k₁ kO kf c T5 T4 T3
  have T8 : (1 + 2*c) * qf (muK (K+1) ![y, l, l]) (fun u => ∏ k, φs k (u k)) (winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l])
      (stepK β) fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => (1:ℝ)) ≤
      qf (muK (K+1) ![y, l, l]) (fun u => ∏ k, |φs k (u k)|) (winK (muK (K+1) ![y, l, l]) (gaK (K+1) ![y, l, l])
        (stepK β) fun _ : Inn (SK (K+1) ![y, l, l]) (TK (K+1) ![y, l, l]) m => (1:ℝ)) +
      2 * qf (muK (K+1) ![y, l, l]) (fun u => ∏ k, φs k (u k))
        (kerE (M := ![y, l, l]) hl β (atB (-1 - ((b : ℕ) : ZMod y)) fun U => O U - c * stack β a b U)) := by
    rw [← ea]; exact T7
  have T9 := T8.trans (add_le_add (T2.trans_le T2') (mul_le_mul_of_nonneg_left T6 (by norm_num : (0:ℝ) ≤ 2)))
  exact (congrArg (fun t => (1 + 2*c) * t) (T1.trans T1').symm).trans_le T9
end Main

/-- The integral over the box (l, l, l, l) of the four reflected copies is not negative. -/
theorem I4_nonneg {β : ℝ} (hβ : 0 ≤ β) {K h l : ℕ} [NeZero l] (hl : l = 2 * h) {a b : ℕ} (ha : 1 ≤ a) (ha' : a + 2 ≤ h) (hb : 1 ≤ b)
    (hb' : b + 2 ≤ h) {O : FK (K+1) (sd l ![l, l, l]) → ℝ} (hOm : Measurable O) (h0 : ∀ U, 0 ≤ O U) (h1 : ∀ U, O U ≤ 1)
    (hO : InCell h O) (c : ℝ) : 0 ≤ I4 β fun U => O U - c * stack β a b U := by
  obtain ⟨m, rfl⟩ : ∃ m, h = m + 1 := ⟨h - 1, by omega⟩
  have hl' : l = 1 * ((m+1)+(m+1)) := by omega
  obtain ⟨hem, heb, hec⟩ := diff_props (β := β) hl' ha (by omega) hb (by omega) hOm
    ⟨1, fun U => abs_le.2 ⟨by linarith [h0 U], h1 U⟩⟩ hO c
  rw [I4_eq hl' hβ hem heb hec]
  exact hs_nonneg

/-- **One detector on the circle.** -/
theorem detector {β : ℝ} (hβ : 0 ≤ β) {K h l y : ℕ} [NeZero l] (hl : l = 2 * h) (hy : h < y) {a b : ℕ} (ha : 1 ≤ a) (ha' : a + 2 ≤ h)
    (hb : 1 ≤ b) (hb' : b + 2 ≤ h) {O : FK (K+1) (sd l ![l, l, l]) → ℝ} (hOm : Measurable O) (h0 : ∀ U, 0 ≤ O U)
    (h1 : ∀ U, O U ≤ 1) (hO : InCell h O) (c : ℝ) {ι₀ ι₁ ι₂ : Type} {lam₀ : ι₀ → ℝ} {lam₁ : ι₁ → ℝ} {lam₂ : ι₂ → ℝ}
    {top₀ : ι₀} {top₁ : ι₁} {top₂ : ι₂} (H₀ : Reads (Abox l 1 β) y lam₀ top₀) (H₁ : Reads (Abox l (-1) β) y lam₁ top₁)
    (H₂ : Reads (Abox l 1 β) (2*y - l) lam₂ top₂) :
    (1 + 2*c) * (lam₁ top₁ ^ h * lam₀ top₀ ^ (K*h)) ≤ lam₀ top₀ ^ ((K+1)*h) +
      2 * (I4 β (fun U => O U - c * stack β a b U) * lam₂ top₂ ^ ((K+1)*l)) ^ ((1:ℝ)/4) := by
  obtain ⟨m, rfl⟩ : ∃ m, h = m + 1 := ⟨h - 1, by omega⟩
  haveI : NeZero y := ⟨by omega⟩
  haveI : NeZero (2*y - l) := ⟨by omega⟩
  exact detector_aux hβ (by omega) (n₂ := y - (m+1) - 1) (by omega) (by omega) ha (by omega) hb (by omega) hOm h0 h1 hO c H₀ H₁ H₂
end YMR110x.Det
#print axioms YMR110x.Det.quad_bound
#print axioms YMR110x.Det.detector
