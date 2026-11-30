import YM.Phase.Mixture

set_option autoImplicit false
noncomputable section

namespace YM.OS.Chamber

open Filter Set
open scoped Topology InnerProductSpace NNReal
variable {G : Gauge} {L : Register G} {S : Table L} {a : Axis} (C : Chamber S a)

/-- A scalar-vacuum-centered bound on the source's finite positive-time word span
extends to the full Hilbert space of this actual OS chamber. -/
theorem centered_bound_closure (t : ℝ≥0) (q : ℝ)
    (words : ∀ z : Future L a →₀ ℂ, let x := C.GNS.stems z
      (inner ℂ x (C.flow.E t x)).re - ‖inner ℂ C.omega x‖^2 ≤
        q*(‖x‖^2 - ‖inner ℂ C.omega x‖^2)) (x : C.H) :
    (inner ℂ x (C.flow.E t x)).re - ‖inner ℂ C.omega x‖^2 ≤
      q*(‖x‖^2 - ‖inner ℂ C.omega x‖^2) := by
  apply C.GNS.whole.induction_on (p := fun y =>
    (inner ℂ y (C.flow.E t y)).re - ‖inner ℂ C.omega y‖^2 ≤
      q*(‖y‖^2 - ‖inner ℂ C.omega y‖^2)) x
  · apply isClosed_le <;> fun_prop
  · exact words

/-- Testing at twice the time step controls the one-step operator on vacuum-orthogonal
vectors, with no compactness or pure-point assumption on the continuum energy spectrum. -/
theorem cutoff_contraction (t : ℝ≥0) (q : ℝ) (hq : 0 ≤ q)
    (words : ∀ z : Future L a →₀ ℂ, let x := C.GNS.stems z
      (inner ℂ x (C.flow.E (t+t) x)).re - ‖inner ℂ C.omega x‖^2 ≤
        q^2*(‖x‖^2 - ‖inner ℂ C.omega x‖^2)) (x : C.H) (hx : inner ℂ C.omega x = 0) :
    ‖C.flow.E t x‖ ≤ q*‖x‖ := by
  have bound := C.centered_bound_closure (t+t) (q^2) words x
  rw [hx] at bound
  have pair : inner ℂ x (C.flow.E (t+t) x) = inner ℂ (C.flow.E t x) (C.flow.E t x) := by
    rw [C.flow.time, ContinuousLinearMap.comp_apply, ← C.flow.swing]
  rw [pair, inner_self_eq_norm_sq_to_K] at bound
  simp [← Complex.ofReal_pow] at bound
  exact (sq_le_sq₀ (norm_nonneg _) (mul_nonneg hq (norm_nonneg x))).mp (by nlinarith [bound])

/-- The scalar-centered estimate also rules out a second independent ground vector. -/
theorem cutoff_ground_line (t : ℝ≥0) (q : ℝ) (hq : 0 ≤ q) (h1 : q < 1)
    (vac : ‖C.omega‖ = 1)
    (words : ∀ z : Future L a →₀ ℂ, let x := C.GNS.stems z
      (inner ℂ x (C.flow.E (t+t) x)).re - ‖inner ℂ C.omega x‖^2 ≤
        q^2*(‖x‖^2 - ‖inner ℂ C.omega x‖^2)) (x : C.H) (hx : x ∈ C.D) :
    x = (inner ℂ C.omega x) • C.omega := by
  let y := x - (inner ℂ C.omega x) • C.omega
  have hy : y ∈ C.D := C.D.sub_mem hx (C.D.smul_mem _ C.omega0.property)
  have horth : inner ℂ C.omega y = 0 := by
    simp [y, inner_sub_right, inner_smul_right, inner_self_eq_norm_sq_to_K, vac]
  have h := C.cutoff_contraction t q hq words y horth
  rw [(C.flow.fixed y).mp hy t] at h
  have yn : ‖y‖ = 0 := by
    by_contra hn
    have hp : 0 < ‖y‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm hn)
    nlinarith [mul_pos (sub_pos.mpr h1) hp]
  exact sub_eq_zero.mp (norm_eq_zero.mp yn)

theorem cutoff_unique_heat (basic : S.Basic) (t : ℝ≥0) (q : ℝ) (hq : 0 ≤ q) (h1 : q < 1)
    (words : ∀ z : Future L a →₀ ℂ, let x := C.GNS.stems z
      (inner ℂ x (C.flow.E (t+t) x)).re - ‖inner ℂ C.omega x‖^2 ≤
        q^2*(‖x‖^2 - ‖inner ℂ C.omega x‖^2)) : C.UniqueHeat := by
  intro v
  refine ⟨inner ℂ C.omega (v : C.H), Subtype.ext ?_⟩
  exact (C.cutoff_ground_line t q hq h1 (nil_norm C.GNS basic) words v v.property).symm

#print axioms cutoff_unique_heat
#print axioms centered_bound_closure
#print axioms cutoff_contraction
#print axioms cutoff_ground_line
end YM.OS.Chamber

namespace YM.OS.Spread.Resolution
open scoped InnerProductSpace
variable {G : Gauge} {L : Register G} {S : Table L} {V : Chamber S timeAxis}
    {P : Spread V} (R : P.Resolution)

/-- The actual character space of the mixed vacuum compression is a singleton
whenever the mixed chamber has just the vacuum line as its heat-fixed space. -/
theorem spectrum_subsingleton (out : R.Out) (h : V.UniqueHeat) : Subsingleton R.X := by
  constructor
  intro i j
  apply out.onto.1
  ext A
  obtain ⟨z,hz⟩ := h (A.val V.omega0)
  have scalar : A = algebraMap ℂ P.algebra z := by
    apply Subtype.ext
    ext1 v
    obtain ⟨c,rfl⟩ := h v
    change A.val (c • V.omega0) = z • (c • V.omega0)
    rw [map_smul, ← hz, smul_comm]
  rw [scalar]
  exact ((R.character i).commutes z).trans ((R.character j).commutes z).symm

/-- In this case the selected and unselected tables agree on each separated word.
This uses the probability normalization and barycenter of the actual resolution. -/
theorem selected_words_of_unique (out : R.Out) (h : V.UniqueHeat)
    (T : R.X → Table L) (receives : ∀ i, R.receives (T i) i) (hom : S.Homogeneous)
    (i : R.X) (w : L.Word) (hw : Word.distinct w) : (T i).expect w = S.expect w := by
  letI : Subsingleton R.X := R.spectrum_subsingleton out h
  letI := out.normalized
  have fixed : (fun j => (T j).expect w) = fun _ : R.X => (T i).expect w :=
    funext fun j => congrArg (fun k => (T k).expect w) (Subsingleton.elim j i)
  have hc := R.barycenter T out receives hom w hw
  rw [fixed] at hc
  simpa using hc

#print axioms selected_words_of_unique
#print axioms spectrum_subsingleton
end YM.OS.Spread.Resolution

namespace YM.OS.Chamber
open Word
open scoped InnerProductSpace NNReal
variable {G : Gauge} {L : Register G} {S T : Table L} {a : Axis}
variable (C : Chamber S a) (D : Chamber T a)

/-- The finite word heat matrix elements use only separated words, even at zero heat time. -/
theorem heat_forms_of_words (hw : ∀ w : L.Word, distinct w → T.expect w = S.expect w)
    (t : ℝ≥0) (x y : Future L a →₀ ℂ) :
    inner ℂ (D.GNS.stems x) (D.flow.E t (D.GNS.stems y)) =
    inner ℂ (C.GNS.stems x) (C.flow.E t (C.GNS.stems y)) := by
  induction x using Finsupp.induction_linear with
  | zero => simp
  | add x y hx hy => simp only [map_add, inner_add_left, hx, hy]
  | single u c =>
    induction y using Finsupp.induction_linear with
    | zero => simp
    | add x y hx hy => simp only [map_add, inner_add_right, hx, hy]
    | single v d =>
      simp only [Kernel.Gram.stems, Finsupp.linearCombination_single, map_smul,
        inner_smul_left, inner_smul_right, ← C.atBirth, ← D.atBirth, C.GNS.measure,
        D.GNS.measure, Table.gram, hw _ (twoSides u.property (travel v t).property)]

/-- A scalar-centered estimate on the mixed table transfers to any chamber of a
table agreeing on distinct words. The quotient and norms on both sides are actual. -/
theorem selected_contraction (hw : ∀ w : L.Word, distinct w → T.expect w = S.expect w)
    (t : ℝ≥0) (q : ℝ) (hq : 0 ≤ q)
    (words : ∀ z : Future L a →₀ ℂ, let x := C.GNS.stems z
      (inner ℂ x (C.flow.E (t+t) x)).re - ‖inner ℂ C.omega x‖^2 ≤
        q^2*(‖x‖^2 - ‖inner ℂ C.omega x‖^2)) (x : D.H) (hx : inner ℂ D.omega x = 0) :
    ‖D.flow.E t x‖ ≤ q*‖x‖ := by
  apply D.cutoff_contraction t q hq _ x hx
  intro z
  have normEq := C.heat_forms_of_words D hw 0 z z
  rw [C.flow.eZero,D.flow.eZero] at normEq
  have vacEq := C.heat_forms_of_words D hw 0 (Finsupp.single (air a) 1) z
  simp only [C.flow.eZero,D.flow.eZero,ContinuousLinearMap.id_apply,Kernel.Gram.one] at vacEq
  change inner ℂ D.omega (D.GNS.stems z) = inner ℂ C.omega (C.GNS.stems z) at vacEq
  dsimp only
  rw [C.heat_forms_of_words D hw, vacEq, sq_key D.GNS]
  simp only [ContinuousLinearMap.id_apply] at normEq
  rw [normEq, ← sq_key C.GNS]
  exact words z

#print axioms heat_forms_of_words
#print axioms selected_contraction
end YM.OS.Chamber
