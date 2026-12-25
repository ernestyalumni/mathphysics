import DetCopy
/-!
# YM-R110xw: detectors as functions of a field on the small box

A detector is a function `e` of `K` fields on the box with the period `l = 2 h` in the direction of time.  It is read in a larger
box through the following maps of fields.

* `rdT l A`: the links at the times `A, …, A + l - 1` as a field with the period `l`;  `rfT`: the reflection `t ↦ -t` of the time;
  `shT A`: a translation of the time;  `swF`: the exchange of the directions 0 and 1.
* `FI_map`: a map of fields that preserves the measure and the action can be put into the integral `FI`;  `FI_swap`, `FI_shift`.
* `Dep0 h E`: the function depends only on the links between the times `0` and `h`, without those at the times `0` and `h`.
* `wf E`: such a function as a function of the inner variables of a window of `h` steps;  `read_fwd`, `read_bwd`: its values at the
  blocks of a box that is glued from units, for the detector and for its reflection.
* `col_loop`, `col_one`, `col_pair`: the integrals over boxes with a detector and its reflection in every block.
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

/-- A map of fields, applied to each of the `K` copies. -/
def cw {K : ℕ} {L L' : Fin 4 → ℕ} (T : Field L → Field L') (U : FK K L) : FK K L' := fun k => T (U k)

/-! ### Maps that preserve the measure and the action -/

section General
variable {K : ℕ} {β : ℝ} {L L' : Fin 4 → ℕ}

theorem cw_meas {T : Field L → Field L'} (h : Measurable T) : Measurable (cw (K := K) T) :=
  measurable_pi_lambda _ fun k => h.comp (measurable_pi_apply k)

variable [∀ i, NeZero (L i)] [∀ i, NeZero (L' i)]

theorem weight_meas : Measurable fun U : FK K L => ∏ k, Real.exp (-β * action false (U k)) :=
  Finset.measurable_fun_prod _ fun k _ =>
    (Real.continuous_exp.comp (continuous_const.mul (continuous_action false))).measurable.comp (measurable_pi_apply k)

theorem hom_links {T : Field L' → Field L} (h1 : T 1 = 1) (hm : ∀ U V, T (U * V) = T U * T V) (hc : Continuous T)
    (hs : Function.Surjective T) : MeasurePreserving T (links L') (links L) := by
  haveI a1 : (links L).IsHaarMeasure := by unfold links; exact Measure.pi.isHaarMeasure _
  haveI a2 : (links L').IsHaarMeasure := by unfold links; exact Measure.pi.isHaarMeasure _
  let f : Field L' →* Field L := { toFun := T, map_one' := h1, map_mul' := hm }
  exact hom_mp f hc hs

theorem FI_map {T : Field L' → Field L} (hT : MeasurePreserving T (links L') (links L))
    (ha : ∀ U, action false (T U) = action false U) {Φ : FK K L → ℝ} (hΦ : Measurable Φ) :
    FI β L Φ = FI β L' fun U => Φ (cw T U) := by
  have hm : MeasurePreserving (cw (K := K) T) (Measure.pi fun _ : Fin K => links L') (Measure.pi fun _ : Fin K => links L) :=
    measurePreserving_pi (fun _ : Fin K => links L') (fun _ => links L) fun _ => hT
  have hF : Measurable fun U : FK K L => Φ U * ∏ k, Real.exp (-β * action false (U k)) := hΦ.mul weight_meas
  unfold FI
  rw [← hm.map_eq, integral_map hm.measurable.aemeasurable hF.aestronglyMeasurable]
  refine integral_congr_ae (Eventually.of_forall fun U => ?_)
  change Φ (cw T U) * ∏ k, Real.exp (-β * action false (T (U k))) = Φ (cw T U) * ∏ k, Real.exp (-β * action false (U k))
  simp only [ha]

theorem FI_congr {Φ Ψ : FK K L → ℝ} (h : ∀ U, Φ U = Ψ U) : FI β L Φ = FI β L Ψ := by rw [show Φ = Ψ from funext h]

/-- Without a function: a power of the partition function. -/
theorem FI_one : FI β L (fun _ : FK K L => 1) = Z L false β ^ K := by
  unfold FI
  simp only [one_mul]
  rw [integral_fintype_prod_eq_prod (μ := fun _ : Fin K => links L) (f := fun _ U => Real.exp (-β * action false U))]
  rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin]
  rfl
end General

/-! ### Reading, reflection and translation of the time -/

section Time
variable {n l : ℕ} {M : Fin 3 → ℕ}

theorem pts (x : Box (sd n M)) : ∃ t s, x = pt t s := ⟨x 0, fun i => x i.succ, (ptE.right_inv x).symm⟩

theorem fext {U V : Field (sd n M)} (h0 : ∀ t s, U (pt t s, 0) = V (pt t s, 0))
    (h1 : ∀ t s (j : Fin 3), U (pt t s, j.succ) = V (pt t s, j.succ)) : U = V := by
  funext ⟨x, i⟩
  obtain ⟨t, s, rfl⟩ := pts x
  exact Fin.cases (h0 t s) (fun j => h1 t s j) i

/-- The links at the times `A, …, A + l - 1` as a field with the period `l`. -/
def rdT (l : ℕ) (A : ZMod n) (U : Field (sd n M)) : Field (sd l M) := fun q =>
  U (pt (A + ((ZMod.val (q.1 0 : ZMod l) : ℕ) : ZMod n)) (fun i => q.1 i.succ), q.2)

/-- The value of the reflected field at the link from `(t, s)` in the direction `i`. -/
def rfA (U : Field (sd n M)) (t : ZMod n) (s : Slice M) (i : Fin 4) : SU2 :=
  Fin.cases (motive := fun _ => SU2) (U (pt (-t - 1) s, 0))⁻¹ (fun j => U (pt (-t) s, j.succ)) i

/-- The reflection `t ↦ -t` of the time.  A link in the direction of time is read backwards. -/
def rfT (U : Field (sd n M)) : Field (sd n M) := fun q => rfA U (q.1 0) (fun i => q.1 i.succ) q.2

/-- The translation of the time by `A`. -/
def shT (A : ZMod n) (U : Field (sd n M)) : Field (sd n M) := fun q => U (q.1 + pt A 0, q.2)

theorem rdT_at (A : ZMod n) (U : Field (sd n M)) (t : ZMod l) (s : Slice M) (i : Fin 4) :
    rdT l A U (pt t s, i) = U (pt (A + ((t.val : ℕ) : ZMod n)) s, i) := rfl
theorem rfT_zero (U : Field (sd n M)) (t : ZMod n) (s : Slice M) : rfT U (pt t s, 0) = (U (pt (-t - 1) s, 0))⁻¹ := rfl
theorem rfT_succ (U : Field (sd n M)) (t : ZMod n) (s : Slice M) (j : Fin 3) :
    rfT U (pt t s, j.succ) = U (pt (-t) s, j.succ) := rfl

theorem pt_shift (t A : ZMod n) (s : Slice M) : pt t s + pt A 0 = pt (t + A) s := by
  funext i
  refine Fin.cases rfl (fun j => ?_) i
  exact add_zero (s j)

theorem shT_at (A : ZMod n) (U : Field (sd n M)) (t : ZMod n) (s : Slice M) (i : Fin 4) :
    shT A U (pt t s, i) = U (pt (t + A) s, i) := by
  change U (pt t s + pt A 0, i) = _
  rw [pt_shift]

theorem rdT_shT (A B : ZMod n) (U : Field (sd n M)) : rdT l B (shT A U) = rdT l (B + A) U := by
  funext ⟨x, i⟩
  obtain ⟨t, s, rfl⟩ := pts x
  rw [rdT_at, shT_at, rdT_at, add_right_comm]

theorem rdT_self [NeZero n] (U : Field (sd n M)) : rdT n 0 U = U := by
  funext ⟨x, i⟩
  obtain ⟨t, s, rfl⟩ := pts x
  rw [rdT_at, zero_add, ZMod.natCast_zmod_val]

theorem rdT_meas (A : ZMod n) : Measurable (rdT (M := M) l A) := measurable_pi_lambda _ fun _ => measurable_pi_apply _

theorem rfA_meas (t : ZMod n) (s : Slice M) (i : Fin 4) : Measurable fun U : Field (sd n M) => rfA U t s i := by
  refine Fin.cases ?_ (fun j => ?_) i
  · exact Measurable.inv (measurable_pi_apply ((pt (-t - 1) s, 0) : Box (sd n M) × Fin 4))
  · exact measurable_pi_apply ((pt (-t) s, j.succ) : Box (sd n M) × Fin 4)

theorem rfT_meas : Measurable (rfT (n := n) (M := M)) := measurable_pi_lambda _ fun q => rfA_meas (q.1 0) (fun i => q.1 i.succ) q.2

variable [∀ i, NeZero (M i)] [NeZero n]

theorem shT_mp (A : ZMod n) : MeasurePreserving (shT (M := M) A) (links (sd n M)) (links (sd n M)) := by
  refine hom_links rfl (fun _ _ => rfl) (continuous_pi fun _ => continuous_apply _) fun U => ⟨shT (-A) U, ?_⟩
  funext ⟨x, i⟩
  obtain ⟨t, s, rfl⟩ := pts x
  rw [shT_at, shT_at, add_neg_cancel_right]

theorem shT_action (A : ZMod n) (U : Field (sd n M)) : action false (shT A U) = action false U := by
  unfold action
  refine Eq.trans ?_ (Equiv.sum_comp (Equiv.addRight (pt A 0 : Box (sd n M))) fun x : Box (sd n M) =>
    ∑ i, ∑ j, if i < j then 1 - sign false x i j * a0 (plaq U x i j) else 0)
  refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  have h1 : plaq (shT A U) x i j = plaq U (x + pt A 0) i j := by
    change U (x + pt A 0, i) * U (x + e i + pt A 0, j) * (U (x + e j + pt A 0, i))⁻¹ * (U (x + pt A 0, j))⁻¹ = _
    rw [add_right_comm x (e i), add_right_comm x (e j)]
    rfl
  have h2 : sign false (x + pt A 0 : Box (sd n M)) i j = sign false x i j := by
    have a2 : (x + pt A 0 : Box (sd n M)) 2 = x 2 := add_zero (x 2)
    have a3 : (x + pt A 0 : Box (sd n M)) 3 = x 3 := add_zero (x 3)
    unfold sign
    rw [a2, a3]
    simp
  change (if i < j then 1 - sign false x i j * a0 (plaq (shT A U) x i j) else 0) =
    if i < j then 1 - sign false (x + pt A 0 : Box (sd n M)) i j * a0 (plaq U (x + pt A 0) i j) else 0
  rw [h1, h2]

theorem FI_shift {K : ℕ} {β : ℝ} (A : ZMod n) {Φ : FK K (sd n M) → ℝ} (hΦ : Measurable Φ) :
    FI β (sd n M) Φ = FI β (sd n M) fun U => Φ (cw (shT A) U) := FI_map (shT_mp A) (shT_action A) hΦ
end Time

/-! ### The exchange of the directions 0 and 1 -/

section Swap
variable {n m l : ℕ}

/-- The point `(b, c)` of a slice of the box with the sides `n, m, l, l`. -/
def sl (b : ZMod m) (c : ZMod l × ZMod l) : Slice ![m, l, l] :=
  Fin.cons (α := fun i => ZMod ((![m, l, l] : Fin 3 → ℕ) i)) b
    (Fin.cons (α := fun i => ZMod ((![l, l] : Fin 2 → ℕ) i)) c.1
      (Fin.cons (α := fun i => ZMod ((![l] : Fin 1 → ℕ) i)) c.2 fun i => i.elim0))

def slE : ZMod m × (ZMod l × ZMod l) ≃ Slice ![m, l, l] where
  toFun p := sl p.1 p.2
  invFun s := (s 0, (s 1, s 2))
  left_inv _ := rfl
  right_inv s := by funext i; fin_cases i <;> rfl

theorem spts (s : Slice ![m, l, l]) : ∃ b c, s = sl b c := ⟨s 0, (s 1, s 2), (slE.right_inv s).symm⟩

theorem fext4 {U V : Field (sd n ![m, l, l])} (h : ∀ a b c i, U (pt a (sl b c), i) = V (pt a (sl b c), i)) : U = V := by
  funext ⟨x, i⟩
  obtain ⟨a, s, rfl⟩ := pts x
  obtain ⟨b, c, rfl⟩ := spts s
  exact h a b c i

theorem sl_step (b : ZMod m) (c : ZMod l × ZMod l) : sl b c + e3 0 = sl (b + 1) c := by
  funext i
  fin_cases i
  · rfl
  · exact add_zero c.1
  · exact add_zero c.2

/-- The site with the coordinates 0 and 1 exchanged. -/
def sz (z : Box (sd m ![n, l, l])) : Box (sd n ![m, l, l]) := pt (z 1) (sl (z 0) (z 2, z 3))

def szE : Box (sd m ![n, l, l]) ≃ Box (sd n ![m, l, l]) where
  toFun := sz
  invFun := sz
  left_inv z := by funext i; fin_cases i <;> rfl
  right_inv z := by funext i; fin_cases i <;> rfl

theorem sz_add (z w : Box (sd m ![n, l, l])) : sz (z + w) = sz z + sz w := by funext i; fin_cases i <;> rfl
theorem sz_e (i : Fin 4) : sz (e i : Box (sd m ![n, l, l])) = e (sw i) := by
  funext k; fin_cases i <;> fin_cases k <;> rfl

theorem sw_sw (i : Fin 4) : sw (sw i) = i := by fin_cases i <;> rfl

/-- The exchange of the directions 0 and 1. -/
def swF (U : Field (sd n ![m, l, l])) : Field (sd m ![n, l, l]) := fun q => U (sz q.1, sw q.2)

theorem swF_at (U : Field (sd n ![m, l, l])) (a : ZMod n) (b : ZMod m) (c : ZMod l × ZMod l) (i : Fin 4) :
    swF U (pt b (sl a c), i) = U (pt a (sl b c), sw i) := rfl

theorem swF_swF (U : Field (sd n ![m, l, l])) : swF (swF U) = U := fext4 fun a b c i => by rw [swF_at, swF_at, sw_sw]

theorem swF_meas : Measurable (swF (n := n) (m := m) (l := l)) := measurable_pi_lambda _ fun _ => measurable_pi_apply _

theorem plaq_swF (U : Field (sd n ![m, l, l])) (z : Box (sd m ![n, l, l])) (i j : Fin 4) :
    plaq (swF U) z i j = plaq U (sz z) (sw i) (sw j) := by
  change U (sz z, sw i) * U (sz (z + e i), sw j) * (U (sz (z + e j), sw i))⁻¹ * (U (sz z, sw j))⁻¹ = _
  rw [sz_add, sz_add, sz_e, sz_e]
  rfl

variable [NeZero n] [NeZero m] [NeZero l]

theorem swF_action (U : Field (sd n ![m, l, l])) : action false (swF U) = action false U := by
  unfold action
  rw [← (szE (n := n) (m := m) (l := l)).sum_comp]
  refine Finset.sum_congr rfl fun z _ => ?_
  change _ = ∑ i, ∑ j, if i < j then 1 - sign false (sz z) i j * a0 (plaq U (sz z) i j) else 0
  rw [six (fun i j => 1 - sign false z i j * a0 (plaq (swF U) z i j)),
    six (fun i j => 1 - sign false (sz z) i j * a0 (plaq U (sz z) i j))]
  have p01 : plaq (swF U) z 0 1 = (plaq U (sz z) 0 1)⁻¹ := by rw [← plaq_inv]; exact plaq_swF U z 0 1
  have p02 : plaq (swF U) z 0 2 = plaq U (sz z) 1 2 := plaq_swF U z 0 2
  have p03 : plaq (swF U) z 0 3 = plaq U (sz z) 1 3 := plaq_swF U z 0 3
  have p12 : plaq (swF U) z 1 2 = plaq U (sz z) 0 2 := plaq_swF U z 1 2
  have p13 : plaq (swF U) z 1 3 = plaq U (sz z) 0 3 := plaq_swF U z 1 3
  have p23 : plaq (swF U) z 2 3 = plaq U (sz z) 2 3 := plaq_swF U z 2 3
  have s01 : ∀ {L : Fin 4 → ℕ} (x : Box L), sign false x 0 1 = 1 := fun x => by rw [sign_01, if_neg (by simp)]
  have s23 : sign false (sz z) 2 3 = sign false z 2 3 := by rw [sign_23, sign_23]; rfl
  rw [p01, p02, p03, p12, p13, p23, a0_inv, s01, s01, s23]
  rw [sign_other false z (i := 0) (j := 2) (by decide) (by decide), sign_other false z (i := 0) (j := 3) (by decide) (by decide),
    sign_other false z (i := 1) (j := 2) (by decide) (by decide), sign_other false z (i := 1) (j := 3) (by decide) (by decide),
    sign_other false (sz z) (i := 0) (j := 2) (by decide) (by decide),
    sign_other false (sz z) (i := 0) (j := 3) (by decide) (by decide),
    sign_other false (sz z) (i := 1) (j := 2) (by decide) (by decide),
    sign_other false (sz z) (i := 1) (j := 3) (by decide) (by decide)]
  ring

theorem swF_mp : MeasurePreserving (swF (n := n) (m := m) (l := l)) (links (sd n ![m, l, l])) (links (sd m ![n, l, l])) :=
  hom_links rfl (fun _ _ => rfl) (continuous_pi fun _ => continuous_apply _) fun U => ⟨swF U, swF_swF U⟩

theorem FI_swap {K : ℕ} {β : ℝ} {Φ : FK K (sd n ![m, l, l]) → ℝ} (hΦ : Measurable Φ) :
    FI β (sd n ![m, l, l]) Φ = FI β (sd m ![n, l, l]) fun U => Φ (cw swF U) := FI_map swF_mp swF_action hΦ
end Swap

/-! ### Functions of windows -/

section Window
variable {K : ℕ} {M : Fin 3 → ℕ} [∀ i, NeZero (M i)] {β : ℝ} {l m : ℕ} [NeZero l]

/-- Two fields agree on the links between the times `0` and `h`, without the links at the times `0` and `h`. -/
def Ag0 (h : ℕ) (U V : Field (sd l M)) : Prop := ∀ (t : ZMod l) (s : Slice M), t.val < h →
  U (pt t s, 0) = V (pt t s, 0) ∧ (t ≠ 0 → ∀ j : Fin 3, U (pt t s, j.succ) = V (pt t s, j.succ))

/-- The function depends only on the links between the times `0` and `h`, without the links at the times `0` and `h`. -/
def Dep0 (h : ℕ) (E : FK K (sd l M) → ℝ) : Prop := ∀ U V : FK K (sd l M), (∀ k, Ag0 h (U k) (V k)) → E U = E V

variable (hl : l = 1 * ((m+1)+(m+1)))

/-- The unit with the window `p` and the value 1 elsewhere. -/
def un1 (p : Inn (SK K M) (TK K M) m) : Fin 1 → Unt (SK K M) (TK K M) m m := fun _ => (1, (1, (p, 1)))

/-- The field with the period `l = 2 (m+1)` that is given by `p` between the times `0` and `m+1` and is 1 elsewhere. -/
def fld (p : Inn (SK K M) (TK K M) m) : FK K (sd l M) := glueK (path hl (un1 p))

/-- A function of fields as a function of the inner variables of a window of `m+1` steps. -/
def wf (E : FK K (sd l M) → ℝ) (p : Inn (SK K M) (TK K M) m) : ℝ := E (fld hl p)

theorem fld_meas : Measurable (fld (K := K) (M := M) hl) := by
  have c1 : Continuous fun p : Inn (SK K M) (TK K M) m => ((1, (1, (p, 1))) : Unt (SK K M) (TK K M) m m) :=
    continuous_const.prodMk (continuous_const.prodMk (continuous_id.prodMk continuous_const))
  have c2 : Continuous fun p : Inn (SK K M) (TK K M) m => path hl (un1 p) :=
    continuous_pi fun t => (unit_cont _).comp c1
  have m2 : Measurable fun p : Inn (SK K M) (TK K M) m => path hl (un1 p) := c2.measurable
  exact glueK_mp.measurable.comp m2

theorem wf_BM {E : FK K (sd l M) → ℝ} (hEm : Measurable E) (hEb : ∃ c, ∀ U, |E U| ≤ c) : BM (wf hl E) :=
  ⟨(hEm.comp (fld_meas hl)).stronglyMeasurable, hEb.imp fun _ h _ => h _⟩

theorem fld_at (p : Inn (SK K M) (TK K M) m) {t : ZMod l} (ht : t.val < m+1) :
    path hl (un1 p) t = (fr 1 p.1 ⟨t.val, ht⟩, p.2 ⟨t.val, ht⟩) := by
  have e2 : t = cE hl (0, Fin.castAdd (m+1) ⟨t.val, ht⟩) := by
    rw [cE_apply]
    change t = ((t.val + ((m+1)+(m+1)) * 0 : ℕ) : ZMod l)
    rw [Nat.mul_zero, Nat.add_zero, ZMod.natCast_zmod_val]
  conv_lhs => rw [e2]
  rw [path_at, unit_left]
  rfl

theorem succ_of_ne {t : ZMod l} (ht : t.val < m+1) (h0 : t ≠ 0) : ∃ i : Fin m, i.succ = (⟨t.val, ht⟩ : Fin (m+1)) := by
  have h1 : t.val ≠ 0 := fun h => h0 ((ZMod.val_eq_zero t).1 h)
  exact ⟨⟨t.val - 1, by omega⟩, Fin.ext (by change t.val - 1 + 1 = t.val; omega)⟩

/-- The value of the function at the block `s` of a glued box. -/
theorem read_fwd {n k n₂ : ℕ} [NeZero n] (hx : n = k * ((m+1)+(n₂+1))) {E : FK K (sd l M) → ℝ} (hE : Dep0 (m+1) E)
    (q : Fin k → Unt (SK K M) (TK K M) m n₂) (s : Fin k) :
    E (cw (rdT l ((((m+1)+(n₂+1)) * s.val : ℕ) : ZMod n)) (glueK (path hx q))) = wf hl E (q s).2.2.1 := by
  refine hE _ _ fun k' t σ ht => ?_
  have e1 : ((((m+1)+(n₂+1)) * s.val : ℕ) : ZMod n) + ((t.val : ℕ) : ZMod n) = cE hx (s, Fin.castAdd (n₂+1) ⟨t.val, ht⟩) := by
    rw [cE_apply, ← Nat.cast_add, Nat.add_comm]; rfl
  have a1 : path hx q ((((m+1)+(n₂+1)) * s.val : ℕ) + ((t.val : ℕ) : ZMod n)) =
      (fr (q s).1 (q s).2.2.1.1 ⟨t.val, ht⟩, (q s).2.2.1.2 ⟨t.val, ht⟩) := by rw [e1, path_at, unit_left]
  have a2 := fld_at hl (q s).2.2.1 ht
  constructor
  · change (path hx q ((((m+1)+(n₂+1)) * s.val : ℕ) + ((t.val : ℕ) : ZMod n))).2 k' σ = (path hl (un1 (q s).2.2.1) t).2 k' σ
    rw [a1, a2]
  · intro h0 j
    change (path hx q ((((m+1)+(n₂+1)) * s.val : ℕ) + ((t.val : ℕ) : ZMod n))).1 k' (σ, j) =
      (path hl (un1 (q s).2.2.1) t).1 k' (σ, j)
    rw [a1, a2]
    obtain ⟨i, hi⟩ := succ_of_ne ht h0
    rw [← hi]
    rfl

/-- The value of the reflected function at the block `s` of a glued box. -/
theorem read_bwd {n k : ℕ} [NeZero n] (hx : n = k * ((m+1)+(m+1))) {E : FK K (sd l M) → ℝ} (hE : Dep0 (m+1) E)
    (q : Fin k → Unt (SK K M) (TK K M) m m) (s : Fin k) :
    E (cw rfT (cw (rdT l ((((m+1)+(m+1)) * s.val : ℕ) : ZMod n)) (glueK (path hx q)))) = wf hl E (rv (q s).2.2.2) := by
  have hl' : l = (m+1)+(m+1) := by rw [hl, Nat.one_mul]
  refine hE _ _ fun k' t σ ht => ?_
  have a2 := fld_at hl (rv (q s).2.2.2) ht
  constructor
  · have v : (-t - 1 : ZMod l).val = (m+1) + (m - t.val) := by
      have h1 : (((m+1) + (m - t.val) : ℕ) : ZMod l) = -t - 1 := by
        have h2 : (((m+1) + (m - t.val) + t.val + 1 : ℕ) : ZMod l) = 0 := by
          rw [show (m+1) + (m - t.val) + t.val + 1 = l by omega, ZMod.natCast_self]
        rw [Nat.cast_add, Nat.cast_add _ t.val, ZMod.natCast_zmod_val, Nat.cast_one] at h2
        linear_combination h2
      rw [← h1]; exact ZMod.val_cast_of_lt (by omega)
    have e1 : ((((m+1)+(m+1)) * s.val : ℕ) : ZMod n) + (((-t - 1 : ZMod l).val : ℕ) : ZMod n) =
        cE hx (s, Fin.natAdd (m+1) (Fin.rev ⟨t.val, ht⟩)) := by
      rw [cE_apply, v, ← Nat.cast_add, Nat.add_comm]
      congr 2
      change (m+1) + (m - t.val) = (m+1) + (m + 1 - (t.val + 1))
      omega
    change ((path hx q ((((m+1)+(m+1)) * s.val : ℕ) + (((-t - 1 : ZMod l).val : ℕ) : ZMod n))).2 k' σ)⁻¹ =
      (path hl (un1 (rv (q s).2.2.2)) t).2 k' σ
    rw [e1, path_at, unit_right, a2]
    rfl
  · intro h0 j
    obtain ⟨i, hi⟩ := succ_of_ne ht h0
    have hiv : i.val + 1 = t.val := congrArg Fin.val hi
    have v : (-t : ZMod l).val = (m+1) + (m - i.val) := by
      have h1 : (((m+1) + (m - i.val) : ℕ) : ZMod l) = -t := by
        have h2 : (((m+1) + (m - i.val) + t.val : ℕ) : ZMod l) = 0 := by
          rw [show (m+1) + (m - i.val) + t.val = l by omega, ZMod.natCast_self]
        rw [Nat.cast_add, ZMod.natCast_zmod_val] at h2
        linear_combination h2
      rw [← h1]; exact ZMod.val_cast_of_lt (by omega)
    have e1 : ((((m+1)+(m+1)) * s.val : ℕ) : ZMod n) + (((-t : ZMod l).val : ℕ) : ZMod n) =
        cE hx (s, Fin.natAdd (m+1) (Fin.rev i).succ) := by
      rw [cE_apply, v, ← Nat.cast_add, Nat.add_comm]
      congr 2
      change (m+1) + (m - i.val) = (m+1) + (m - (i.val + 1) + 1)
      omega
    change (path hx q ((((m+1)+(m+1)) * s.val : ℕ) + (((-t : ZMod l).val : ℕ) : ZMod n))).1 k' (σ, j) =
      (path hl (un1 (rv (q s).2.2.2)) t).1 k' (σ, j)
    rw [e1, path_at, unit_right, a2, ← hi]
    rfl

/-- The kernel that a function inserts. -/
abbrev kerE (β : ℝ) (E : FK K (sd l M) → ℝ) : SK K M → SK K M → ℝ := winK (muK K M) (gaK K M) (stepK β) (wf hl E)

/-- The detector and its reflection in every block of a box with `k` blocks. -/
def colF (k n : ℕ) (H : ℕ) (E : FK K (sd l M) → ℝ) (U : FK K (sd n M)) : ℝ :=
  ∏ s : Fin k, E (cw (rdT l ((H * s.val : ℕ) : ZMod n)) U) * E (cw rfT (cw (rdT l ((H * s.val : ℕ) : ZMod n)) U))

theorem colF_meas (k n H : ℕ) {E : FK K (sd l M) → ℝ} (hEm : Measurable E) : Measurable (colF k n H E) :=
  Finset.measurable_fun_prod _ fun _ _ => (hEm.comp (cw_meas (rdT_meas _))).mul
    (hEm.comp ((cw_meas rfT_meas).comp (cw_meas (rdT_meas _))))

theorem colF_bd (k n H : ℕ) {E : FK K (sd l M) → ℝ} (hEb : ∃ c, ∀ U, |E U| ≤ c) : ∃ c, ∀ U, |colF k n H E U| ≤ c := by
  obtain ⟨c, hc⟩ := hEb
  have h0 : 0 ≤ c := (abs_nonneg _).trans (hc 1)
  refine ⟨(c * c)^k, fun U => ?_⟩
  unfold colF
  rw [Finset.abs_prod]
  calc ∏ s : Fin k, |E (cw (rdT l ((H * s.val : ℕ) : ZMod n)) U) * E (cw rfT (cw (rdT l ((H * s.val : ℕ) : ZMod n)) U))| ≤
        ∏ _s : Fin k, (c * c) := Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun s _ => by
          rw [abs_mul]; exact mul_le_mul (hc _) (hc _) (abs_nonneg _) h0
    _ = (c * c)^k := by simp

/-- **A closed chain of the kernels of a detector and of its reflection.** -/
theorem col_loop (hβ : 0 ≤ β) {n j : ℕ} [NeZero n] (hx : n = (j+2) * ((m+1)+(m+1))) {E : FK K (sd l M) → ℝ} (hEm : Measurable E)
    (hEb : ∃ c, ∀ U, |E U| ≤ c) (hE : Dep0 (m+1) E) :
    FI β (sd n M) (colF (j+2) n ((m+1)+(m+1)) E) = loop (muK K M) (sqK (muK K M) (kerE hl β E)) j := by
  refine box_loop hβ hx (wf_BM hl hEm hEb) (colF_meas _ _ _ hEm) fun q => ?_
  exact Finset.prod_congr rfl fun s _ => by rw [read_fwd hl hx hE, read_bwd hl hx hE]

/-- One detector and its reflection. -/
theorem col_one (hβ : 0 ≤ β) {E : FK K (sd l M) → ℝ} (hEm : Measurable E) (hEb : ∃ c, ∀ U, |E U| ≤ c) (hE : Dep0 (m+1) E) :
    FI β (sd l M) (fun U => E U * E (cw rfT U)) = hs (muK K M) (kerE hl β E) := by
  have hm : Measurable fun U : FK K (sd l M) => E U * E (cw rfT U) := hEm.mul (hEm.comp (cw_meas rfT_meas))
  refine box_one hβ hl (wf_BM hl hEm hEb) hm fun q => ?_
  have h0 : ∀ U : FK K (sd l M), cw (rdT l ((((m+1)+(m+1)) * (0 : Fin 1).val : ℕ) : ZMod l)) U = U := fun U => by
    funext k
    change rdT l ((((m+1)+(m+1)) * 0 : ℕ) : ZMod l) (U k) = U k
    rw [Nat.mul_zero, Nat.cast_zero, rdT_self]
  have h1 := read_fwd hl hl hE q 0
  have h2 := read_bwd hl hl hE q 0
  rw [h0] at h1 h2
  rw [Fin.prod_univ_one, h1, h2]

/-- One detector and `n₂ + 1` more steps, by the inequality of Cauchy and Schwarz. -/
theorem col_pair (hβ : 0 ≤ β) {n n₂ : ℕ} [NeZero n] (hx : n = 1 * ((m+1)+(n₂+1))) {E : FK K (sd l M) → ℝ} (hEm : Measurable E)
    (hEb : ∃ c, ∀ U, |E U| ≤ c) (hE : Dep0 (m+1) E) :
    FI β (sd n M) (fun U => E (cw (rdT l 0) U)) ^ 2 ≤ hs (muK K M) (kerE hl β E) *
      hs (muK K M) (winK (muK K M) (gaK K M) (stepK β) fun _ : Inn (SK K M) (TK K M) n₂ => 1) := by
  refine box_pair hβ hx (wf_BM hl hEm hEb) (hEm.comp (cw_meas (rdT_meas _))) fun q => ?_
  have h1 := read_fwd hl hx hE q 0
  have h0 : ((((m+1)+(n₂+1)) * (0 : Fin 1).val : ℕ) : ZMod n) = 0 := by
    change ((((m+1)+(n₂+1)) * 0 : ℕ) : ZMod n) = 0
    rw [Nat.mul_zero, Nat.cast_zero]
  rw [h0] at h1
  rw [Fin.prod_univ_one, h1, mul_one]

/-- The steps without a function. -/
theorem one_hs (hβ : 0 ≤ β) {n n₂ : ℕ} [NeZero n] (hx : n = 1 * ((n₂+1)+(n₂+1))) :
    hs (muK K M) (winK (muK K M) (gaK K M) (stepK β) fun _ : Inn (SK K M) (TK K M) n₂ => 1) = Z (sd n M) false β ^ K := by
  have h1 : BM fun _ : Inn (SK K M) (TK K M) n₂ => (1:ℝ) := ⟨stronglyMeasurable_const, 1, fun _ => by simp⟩
  rw [← FI_one, box_one hβ hx h1 measurable_const fun q => by simp]
end Window
end YMR110x.Det
#print axioms YMR110x.Det.FI_swap
#print axioms YMR110x.Det.FI_shift
#print axioms YMR110x.Det.col_loop
#print axioms YMR110x.Det.col_one
#print axioms YMR110x.Det.col_pair
#print axioms YMR110x.Det.one_hs
