import Errors
import Loud
import Clauses
/-!
# YM-R110sd, Section 4: the density of a level has the shape that `four_near` needs

`Q` is a density in the form of the source (`Rep`), with the bounds of the source (`Rep.Lawful`).

* `gOf Q`: the majorant of the factor `gas`, as a function of the sites of the large plaquettes;
* **`shape_of`**: `Shape` holds with `E₀ = exp (v V)` and with every `η` that is at least `V` times (the error of the short action + the bound
  `δ` of the remainder per site);
* `loud_dens`: the last term of `four_near` is at most `exp η * loud Q`;
* **`four_level`**: `|four Q| ≤ c ^ 4 * 16 * ((e^η - 1) e^η M + e^{2 η} loud Q)`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs YM.Sectors MeasureTheory Set Function
open YM.Bridge (win rf four)
open YMR110s (majorant loud majorant_gas_congr majorant_gas_nonneg majorant_forced majorant_valid)
open scoped BigOperators Classical

variable {n : Side} {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]
variable {Q : Rep (pairGroup C) n} {σ A Λ δ w₁ : ℝ} {r : ℕ} {η : ℝ}

/-- The extra tests of the cluster weights depend only on the flagged sites. -/
def FlagTests (Q : Rep (pairGroup C) n) : Prop := ∀ (i : ℕ) (U V : Config (pairGroup C) n), flags Q.p.threshold U = flags Q.p.threshold V →
  ((Q.activities.forced i).extraTest U ↔ (Q.activities.forced i).extraTest V)

/-- The majorant of the factor `gas` as a function of the flagged sites. -/
def gOf (Q : Rep (pairGroup C) n) (S : Support n) : ℝ :=
  if h : ∃ U : Config (pairGroup C) n, flags Q.p.threshold U = S then (majorant Q.activities Q.p 1).gas Q.p h.choose else 0

theorem gOf_flags (ht : FlagTests Q) (U : Config (pairGroup C) n) : gOf Q (flags Q.p.threshold U) = (majorant Q.activities Q.p 1).gas Q.p U := by
  have h : ∃ V : Config (pairGroup C) n, flags Q.p.threshold V = flags Q.p.threshold U := ⟨U, rfl⟩
  unfold gOf
  rw [dif_pos h]
  exact majorant_gas_congr (fun i => ht i _ _ h.choose_spec) h.choose_spec

theorem gOf_nonneg (S : Support n) : 0 ≤ gOf Q S := by
  unfold gOf
  split_ifs
  · exact majorant_gas_nonneg zero_le_one _
  · exact le_rfl

theorem bd_env {F : Config (pairGroup C) n → ℝ} (h : Envelope F) : Bd F := by
  obtain ⟨K, hK⟩ := h.cost
  exact ⟨h.meas, K, fun U => by rw [← Real.norm_eq_abs]; exact hK U⟩

/-- The exponent against the short action. -/
theorem exponent_near (h : Q.Lawful σ A Λ δ w₁) (hβ : 0 ≤ Q.beta) (hη : ((n.val:ℝ)^4) * (cutErr σ A Λ Q.beta r + δ) ≤ η) (U : Config (pairGroup C) n) :
    |Q.exponent U - (Q.v * (n.val:ℝ)^4 - (cut r Q.path).inChannels Q.clip Q.p Q.beta U)| ≤ η := by
  have h1 := cut_bound (n := n) (p := Q.p) h.paths hβ r U
  have h2 := Activities.additive_le h.labels U
  have h3 : (Fintype.card (Site n) : ℝ) = (n.val:ℝ)^4 := by rw [site_card]; push_cast; rfl
  rw [h3] at h1
  unfold Rep.exponent
  rw [h3]
  have k1 := abs_le.1 h1
  have k2 := abs_le.1 h2
  rw [abs_le]
  constructor <;> nlinarith [k1.1, k1.2, k2.1, k2.2]

/-- **The density of a level has the shape that is needed.** -/
theorem shape_of (h : Q.Lawful σ A Λ δ w₁) (ht : FlagTests Q) (hn : ∀ U, 0 ≤ Q.eval U) (hβ : 0 ≤ Q.beta) (η0 : 0 ≤ η)
    (hη : ((n.val:ℝ)^4) * (cutErr σ A Λ Q.beta r + δ) ≤ η) :
    Shape r Q.path Q.clip Q.p Q.beta (Real.exp (Q.v * (n.val:ℝ)^4)) η (gOf Q) Q.eval where
  bd := bd_env (Q.envelope h)
  nonneg := hn
  E0 := (Real.exp_pos _).le
  g0 := gOf_nonneg
  eta := η0
  lo := fun U hU => by
    have h1 := (abs_le.1 (exponent_near (r := r) h hβ hη U)).1
    unfold Rep.eval
    rw [Activities.gas_one _ _ hU, mul_one, ← Real.exp_add, ← Real.exp_add]
    exact Real.exp_le_exp.2 (by linarith)
  hi := fun U hU => by
    have h1 := (abs_le.1 (exponent_near (r := r) h hβ hη U)).2
    unfold Rep.eval
    rw [Activities.gas_one _ _ hU, mul_one, ← Real.exp_add, ← Real.exp_add]
    exact Real.exp_le_exp.2 (by linarith)
  loud := fun U hU => by
    have h1 := (abs_le.1 (exponent_near (r := r) h hβ hη U)).2
    have h2 := YMR110s.gas_le (q := 1) le_rfl h.labels hU
    rw [inv_one, one_mul, ← gOf_flags ht U] at h2
    have g0 := gOf_nonneg (Q := Q) (flags Q.p.threshold U)
    have h3 : Real.exp (Q.exponent U) ≤ Real.exp η * (Real.exp (-(cut r Q.path).inChannels Q.clip Q.p Q.beta U) * Real.exp (Q.v * (n.val:ℝ)^4)) := by
      rw [← Real.exp_add, ← Real.exp_add]; exact Real.exp_le_exp.2 (by linarith)
    calc Q.eval U ≤ Real.exp (Q.exponent U) * |Q.activities.gas Q.p U| := mul_le_mul_of_nonneg_left (le_abs_self _) (Real.exp_pos _).le
      _ ≤ Real.exp (Q.exponent U) * gOf Q (flags Q.p.threshold U) := mul_le_mul_of_nonneg_left h2 (Real.exp_pos _).le
      _ ≤ (Real.exp η * (Real.exp (-(cut r Q.path).inChannels Q.clip Q.p Q.beta U) * Real.exp (Q.v * (n.val:ℝ)^4))) * gOf Q (flags Q.p.threshold U) :=
          mul_le_mul_of_nonneg_right h3 g0
      _ = _ := by ring

/-- The integrand of `loud`. -/
theorem loud_bd (h : Q.Lawful σ A Λ δ w₁) : Bd fun U : Config (pairGroup C) n => if flags Q.p.threshold U = ∅ then 0 else
    Real.exp (Q.exponent U) * (majorant Q.activities Q.p 1).gas Q.p U := by
  have h1 : Bd fun U => Real.exp (Q.exponent U) := bd_env (Q.exponentEnv h).exp
  have h2 : Bd ((majorant Q.activities Q.p 1).gas Q.p) :=
    bd_env ⟨Activities.gas_measurable (majorant_forced h.labels.forced), (Activities.gasSeries (majorant_valid zero_le_one h.labels)).bound⟩
  have h3 := flags_bd (C := C) (n := n) Q.p.threshold fun S => if S = ∅ then 0 else 1
  have e : (fun U : Config (pairGroup C) n => if flags Q.p.threshold U = ∅ then 0 else Real.exp (Q.exponent U) * (majorant Q.activities Q.p 1).gas Q.p U) =
      fun U => (if flags Q.p.threshold U = ∅ then (0:ℝ) else 1) * (Real.exp (Q.exponent U) * (majorant Q.activities Q.p 1).gas Q.p U) := by
    funext U
    split_ifs
    · rw [zero_mul]
    · rw [one_mul]
  rw [e]
  exact h3.mul (h1.mul h2)

/-- **The weight of the fields with a large plaquette.** -/
theorem loud_dens (h : Q.Lawful σ A Λ δ w₁) (ht : FlagTests Q) (hβ : 0 ≤ Q.beta) (hη : ((n.val:ℝ)^4) * (cutErr σ A Λ Q.beta r + δ) ≤ η) :
    ∫ V, dens r Q.path Q.clip Q.p Q.beta (gLoud (Real.exp (Q.v * (n.val:ℝ)^4)) (gOf Q)) V ∂prior (pairGroup C) n ≤ Real.exp η * loud Q := by
  unfold YMR110s.loud
  rw [← integral_const_mul]
  refine integral_mono ((dens_bd (weak_of h.paths) _).integrable _) (((loud_bd h).integrable _).const_mul _) fun U => ?_
  have h1 := (abs_le.1 (exponent_near (r := r) h hβ hη U)).1
  unfold dens gLoud
  show _ ≤ Real.exp η * (if flags Q.p.threshold U = ∅ then 0 else Real.exp (Q.exponent U) * (majorant Q.activities Q.p 1).gas Q.p U)
  by_cases hU : flags Q.p.threshold U = ∅
  · rw [if_pos hU, if_pos hU, mul_zero, mul_zero]
  · rw [if_neg hU, if_neg hU, gOf_flags ht U]
    have g0 := majorant_gas_nonneg (A := Q.activities) (p := Q.p) zero_le_one U
    have h3 : Real.exp (-(cut r Q.path).inChannels Q.clip Q.p Q.beta U) * Real.exp (Q.v * (n.val:ℝ)^4) ≤ Real.exp η * Real.exp (Q.exponent U) := by
      rw [← Real.exp_add, ← Real.exp_add]; exact Real.exp_le_exp.2 (by linarith)
    calc _ = (Real.exp (-(cut r Q.path).inChannels Q.clip Q.p Q.beta U) * Real.exp (Q.v * (n.val:ℝ)^4)) * (majorant Q.activities Q.p 1).gas Q.p U := by ring
      _ ≤ (Real.exp η * Real.exp (Q.exponent U)) * (majorant Q.activities Q.p 1).gas Q.p U := mul_le_mul_of_nonneg_right h3 g0
      _ = _ := by ring

/-- **The sum of the sixteen terms for the density of a level.** -/
theorem four_level [Nonempty C] {w q : ℕ} {c₁ c₂ : Per n} {c ts : ℝ} {Γ : Finset (Edge (Site n))} [Nonempty Γ]
    (hF : Frame Q.path Q.clip Q.p σ A Λ Q.beta r w q Γ c₁ c₂ c ts) (h : Q.Lawful σ A Λ δ w₁) (ht : FlagTests Q) (hn : ∀ U, 0 ≤ Q.eval U)
    (hβ : 0 ≤ Q.beta) (η0 : 0 ≤ η) (hη : ((n.val:ℝ)^4) * (cutErr σ A Λ Q.beta r + δ) ≤ η) {M : ℝ}
    (hM : ∀ B : C → ZMod 2, ∫ V in Good (comp C) n {pat B}, Q.eval V ∂prior (pairGroup C) n ≤ M) :
    |four Q.eval (Phi1 Q.path Q.clip Q.p Q.beta r w q Γ c ts) (T1 w ts) c| ≤
      c ^ 4 * (16 * ((Real.exp η - 1) * Real.exp η * M + Real.exp (2 * η) * loud Q)) := by
  refine (four_near hF (shape_of (r := r) h ht hn hβ η0 hη) hM).trans ?_
  have h1 := mul_le_mul_of_nonneg_left (loud_dens (r := r) h ht hβ hη) (Real.exp_pos η).le
  have e : Real.exp η * (Real.exp η * loud Q) = Real.exp (2 * η) * loud Q := by rw [← mul_assoc, ← Real.exp_add, two_mul]
  rw [e] at h1
  refine mul_le_mul_of_nonneg_left ?_ (pow_nonneg hF.pos 4)
  linarith
end YMR110sd
#print axioms YMR110sd.shape_of
#print axioms YMR110sd.four_level
