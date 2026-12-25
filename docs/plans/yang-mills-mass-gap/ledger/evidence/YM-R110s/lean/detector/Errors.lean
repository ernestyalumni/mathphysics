import Sixteen
/-!
# YM-R110sd, Section 4: the sum of the sixteen terms for the real density

`Shape`: the density `ρ` is the density `dens` of the short action up to a factor `exp (± η)` on the fields without a large plaquette, and on
the other fields it is at most `exp η * E₀ * exp (-short action) * g (sites of the large plaquettes)`.

* `Shape.near`: `ρ` differs from a density with sum zero by at most a density `dens`;
* `four_le`: for densities of the form `dens` each of the sixteen terms has the size `c ^ 4`;
* **`four_near`**: `|four ρ| ≤ c ^ 4 * 16 * ((e^η - 1) e^η M + e^η L)`; `M` bounds the integral of `ρ` over a sector, `L` is the integral over the
  fields with a large plaquette.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs YM.Sectors MeasureTheory Set Function
open YM.Bridge (win rf four)
open scoped BigOperators Classical

variable {n : Side} {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {w q : ℕ} {c₁ c₂ : Per n}
variable {R : PathData (pairGroup C)} {cl : Clip} {p : BudgetPoint} {sg A Λ β c ts : ℝ} {r : ℕ} {Γ : Finset (Edge (Site n))}

/-! ### Linearity and order -/

theorem Bd.neg' {Ω : Type*} [MeasurableSpace Ω] {f : Ω → ℝ} (hf : Bd f) : Bd fun ω => -f ω := by
  obtain ⟨K, hK⟩ := hf.bound
  exact ⟨hf.meas.neg, K, fun ω => by rw [abs_neg]; exact hK ω⟩

theorem Bd.sub {Ω : Type*} [MeasurableSpace Ω] {f g : Ω → ℝ} (hf : Bd f) (hg : Bd g) : Bd fun ω => f ω - g ω := by
  simpa only [sub_eq_add_neg] using hf.add hg.neg'

/-- The product of the four factors. -/
def fac (Φ T : Config (pairGroup C) n → ℝ) (S : Finset (Bool × Bool)) (V : Config (pairGroup C) n) : ℝ :=
  ∏ σ, (if σ ∈ S then Φ else T) (Lattice.pull (rf σ) 0 V)

variable {Φ T ρ ρ' D : Config (pairGroup C) n → ℝ}

theorem fac_bd (hΦ : Bd Φ) (hT : Bd T) (S : Finset (Bool × Bool)) : Bd (fac Φ T S) := by
  unfold fac
  refine Bd.prod _ fun σ _ => ?_
  split_ifs
  · exact hΦ.comp (prior_pull (rf σ) (0 : Site n)).measurable
  · exact hT.comp (prior_pull (rf σ) (0 : Site n)).measurable

theorem fac_mem (hΦ : ∀ U, 0 ≤ Φ U ∧ Φ U ≤ 1) (hT : ∀ U, 0 ≤ T U ∧ T U ≤ 1) (S : Finset (Bool × Bool)) (U : Config (pairGroup C) n) :
    0 ≤ fac Φ T S U ∧ fac Φ T S U ≤ 1 := by
  have h : ∀ σ : Bool × Bool, 0 ≤ (if σ ∈ S then Φ else T) (Lattice.pull (rf σ) 0 U) ∧ (if σ ∈ S then Φ else T) (Lattice.pull (rf σ) 0 U) ≤ 1 := by
    intro σ
    split_ifs
    · exact hΦ _
    · exact hT _
  exact ⟨Finset.prod_nonneg fun σ _ => (h σ).1, Finset.prod_le_one (fun σ _ => (h σ).1) fun σ _ => (h σ).2⟩

theorem term_eq (ρ : Config (pairGroup C) n → ℝ) (S : Finset (Bool × Bool)) (a : Bool × Bool → C) :
    term ρ Φ T S a = ∫ V in Good (comp C) n {pat (∑ σ ∈ Finset.univ \ S, Pi.single (a σ) 1)}, fac Φ T S V * ρ V ∂prior (pairGroup C) n := rfl

theorem term_sub (hΦ : Bd Φ) (hT : Bd T) (h1 : Bd ρ) (h2 : Bd ρ') (S : Finset (Bool × Bool)) (a : Bool × Bool → C) :
    term (fun V => ρ V - ρ' V) Φ T S a = term ρ Φ T S a - term ρ' Φ T S a := by
  rw [term_eq, term_eq, term_eq, ← integral_sub (((fac_bd hΦ hT S).mul h1).integrable _) (((fac_bd hΦ hT S).mul h2).integrable _)]
  exact integral_congr_ae (Filter.Eventually.of_forall fun V => mul_sub _ _ _)

theorem YS_sub (hΦ : Bd Φ) (hT : Bd T) (h1 : Bd ρ) (h2 : Bd ρ') (S : Finset (Bool × Bool)) :
    YS (fun V => ρ V - ρ' V) Φ T S = YS ρ Φ T S - YS ρ' Φ T S := by
  unfold YS
  rw [Finset.sum_congr rfl fun a _ => term_sub hΦ hT h1 h2 S a, Finset.sum_sub_distrib, mul_sub]

theorem four_sub (hΦ : Bd Φ) (hT : Bd T) (h1 : Bd ρ) (h2 : Bd ρ') :
    four (fun V => ρ V - ρ' V) Φ T c = four ρ Φ T c - four ρ' Φ T c := by
  rw [four_YS, four_YS, four_YS, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun S _ => by rw [YS_sub hΦ hT h1 h2 S, mul_sub]

theorem term_abs (hΦ : Bd Φ) (hT : Bd T) (h0 : ∀ U, 0 ≤ Φ U ∧ Φ U ≤ 1) (h1 : ∀ U, 0 ≤ T U ∧ T U ≤ 1) (hD : Bd D) (h : ∀ U, |ρ U| ≤ D U)
    (S : Finset (Bool × Bool)) (a : Bool × Bool → C) : |term ρ Φ T S a| ≤ term D Φ T S a := by
  rw [term_eq, term_eq, ← Real.norm_eq_abs]
  refine norm_integral_le_of_norm_le (((fac_bd hΦ hT S).mul hD).integrable _) (Filter.Eventually.of_forall fun U => ?_)
  have h2 := (fac_mem h0 h1 S U).1
  rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg h2]
  exact mul_le_mul_of_nonneg_left (h U) h2

theorem YS_abs (hΦ : Bd Φ) (hT : Bd T) (h0 : ∀ U, 0 ≤ Φ U ∧ Φ U ≤ 1) (h1 : ∀ U, 0 ≤ T U ∧ T U ≤ 1) (hD : Bd D) (h : ∀ U, |ρ U| ≤ D U)
    (S : Finset (Bool × Bool)) : |YS ρ Φ T S| ≤ YS D Φ T S := by
  unfold YS
  have hk : 0 ≤ ((Fintype.card C : ℝ)⁻¹) ^ 4 := by positivity
  rw [abs_mul, abs_of_nonneg hk]
  exact mul_le_mul_of_nonneg_left ((Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun a _ => term_abs hΦ hT h0 h1 hD h S a)) hk

/-! ### The size of the sixteen terms -/

/-- The mean of the integrals over the sectors. -/
theorem YS_empty (hΦ : Bd Φ) (hT : Bd T) (h0 : ∀ U, 0 ≤ Φ U ∧ Φ U ≤ 1) (h1 : ∀ U, 0 ≤ T U ∧ T U ≤ 1) (hD : Bd D) (hD0 : ∀ U, 0 ≤ D U) [Nonempty C] {M : ℝ}
    (hM : ∀ B : C → ZMod 2, ∫ V in Good (comp C) n {pat B}, D V ∂prior (pairGroup C) n ≤ M) : YS D Φ T ∅ ≤ M := by
  have hc : (Fintype.card C : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  have key : ∀ a : Bool × Bool → C, term D Φ T ∅ a ≤ M := by
    intro a
    rw [term_eq]
    refine le_trans (integral_mono (((fac_bd hΦ hT ∅).mul hD).integrable _) (hD.integrable _) fun U => ?_) (hM _)
    exact mul_le_of_le_one_left (hD0 U) (fac_mem h0 h1 ∅ U).2
  have hk : 0 ≤ ((Fintype.card C : ℝ)⁻¹) ^ 4 := by positivity
  have e : (Fintype.card (Bool × Bool → C) : ℝ) = (Fintype.card C : ℝ) ^ 4 := by
    rw [Fintype.card_fun]; push_cast; norm_num
  unfold YS
  calc ((Fintype.card C : ℝ)⁻¹) ^ 4 * ∑ a, term D Φ T ∅ a ≤ ((Fintype.card C : ℝ)⁻¹) ^ 4 * ∑ _a : Bool × Bool → C, M :=
        mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun a _ => key a) hk
    _ = M := by
        rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, e, ← mul_assoc, ← mul_pow, inv_mul_cancel₀ hc, one_pow, one_mul]

/-- **Each of the sixteen terms has the size `c ^ 4`.** -/
theorem four_le [Nonempty Γ] (h : Frame R cl p sg A Λ β r w q Γ c₁ c₂ c ts) (g : Support n → ℝ)
    (hD : ∀ U, |ρ U| ≤ dens r R cl p β g U) :
    |four ρ (Phi1 R cl p β r w q Γ c ts) (T1 w ts) c| ≤ 16 * c ^ 4 * YS (dens r R cl p β g) (Phi1 R cl p β r w q Γ c ts) (T1 w ts) ∅ := by
  have b1 : Bd (Phi1 R cl p β r w q Γ c ts) := obs_bd h.pos h.win1
  have b2 : Bd (T1 (C := C) (n := n) w ts) := ind_bd
  have m1 : ∀ U, 0 ≤ Phi1 R cl p β r w q Γ c ts U ∧ Phi1 R cl p β r w q Γ c ts U ≤ 1 := fun U => obs_mem h.pos U
  have m2 : ∀ U, 0 ≤ T1 (C := C) (n := n) w ts U ∧ T1 (C := C) (n := n) w ts U ≤ 1 := fun U => ind_mem U
  have bD := dens_bd (n := n) (cl := cl) (p := p) (β := β) (r := r) h.weak g
  rw [four_YS]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  have key : ∀ S : Finset (Bool × Bool), |(-c) ^ (4 - S.card) * YS ρ (Phi1 R cl p β r w q Γ c ts) (T1 w ts) S| ≤
      c ^ 4 * YS (dens r R cl p β g) (Phi1 R cl p β r w q Γ c ts) (T1 w ts) ∅ := by
    intro S
    have h4 : S.card ≤ 4 := (Finset.card_le_univ S).trans_eq rfl
    rw [abs_mul, abs_pow, abs_neg, abs_of_nonneg h.pos]
    refine (mul_le_mul_of_nonneg_left (YS_abs b1 b2 m1 m2 bD hD S) (pow_nonneg h.pos _)).trans (le_of_eq ?_)
    rw [YS_pow h g S, ← mul_assoc, ← pow_add, Nat.sub_add_cancel h4]
  refine (Finset.sum_le_sum fun S _ => key S).trans (le_of_eq ?_)
  have e : (Finset.univ : Finset (Finset (Bool × Bool))).card = 16 := rfl
  rw [Finset.sum_const, e, nsmul_eq_mul]
  push_cast
  ring

/-! ### The real density -/

/-- The shape of the density of a level. -/
structure Shape (r : ℕ) (R : PathData (pairGroup C)) (cl : Clip) (p : BudgetPoint) (β E₀ η : ℝ) (g : Support n → ℝ)
    (ρ : Config (pairGroup C) n → ℝ) : Prop where
  bd : Bd ρ
  nonneg (U : Config (pairGroup C) n) : 0 ≤ ρ U
  E0 : 0 ≤ E₀
  g0 (S : Support n) : 0 ≤ g S
  eta : 0 ≤ η
  lo (U : Config (pairGroup C) n) (h : flags p.threshold U = ∅) : E₀ * Real.exp (-(cut r R).inChannels cl p β U) ≤ Real.exp η * ρ U
  hi (U : Config (pairGroup C) n) (h : flags p.threshold U = ∅) : ρ U ≤ Real.exp η * (E₀ * Real.exp (-(cut r R).inChannels cl p β U))
  loud (U : Config (pairGroup C) n) (h : flags p.threshold U ≠ ∅) :
    ρ U ≤ Real.exp η * (Real.exp (-(cut r R).inChannels cl p β U) * (E₀ * g (flags p.threshold U)))

variable {E₀ η : ℝ} {g : Support n → ℝ}

/-- The function of the flagged sites for the main part. -/
def gMain (n : Side) (E₀ : ℝ) (S : Support n) : ℝ := if S = ∅ then E₀ else 0
/-- The function of the flagged sites for the fields with a large plaquette. -/
def gLoud (E₀ : ℝ) (g : Support n → ℝ) (S : Support n) : ℝ := if S = ∅ then 0 else E₀ * g S
/-- The function of the flagged sites for the difference. -/
def gDiff (E₀ η : ℝ) (g : Support n → ℝ) (S : Support n) : ℝ := if S = ∅ then E₀ * (Real.exp η - 1) else Real.exp η * (E₀ * g S)

theorem Shape.near (h : Shape r R cl p β E₀ η g ρ) (U : Config (pairGroup C) n) :
    |ρ U - dens r R cl p β (gMain n E₀) U| ≤ dens r R cl p β (gDiff E₀ η g) U := by
  have e1 : 1 ≤ Real.exp η := Real.one_le_exp h.eta
  unfold dens
  by_cases hU : flags p.threshold U = ∅
  · obtain ⟨x, hx⟩ : ∃ x, x = E₀ * Real.exp (-(cut r R).inChannels cl p β U) := ⟨_, rfl⟩
    have h1 := h.lo U hU
    have h2 := h.hi U hU
    rw [← hx] at h1 h2
    have x0 : 0 ≤ x := by rw [hx]; exact mul_nonneg h.E0 (Real.exp_pos _).le
    unfold gMain gDiff
    rw [if_pos hU, if_pos hU]
    have e2 : Real.exp (-(cut r R).inChannels cl p β U) * E₀ = x := by rw [hx]; ring
    have e3 : Real.exp (-(cut r R).inChannels cl p β U) * (E₀ * (Real.exp η - 1)) = x * (Real.exp η - 1) := by rw [hx]; ring
    rw [e2, e3, abs_le]
    constructor
    · -- `x ≤ e ρ`, so `x - ρ ≤ (e - 1) ρ`; compare with `(e - 1) x`
      by_contra hh
      push Not at hh
      have h3 : ρ U < x * (2 - Real.exp η) := by linarith
      have h4 : Real.exp η * ρ U < Real.exp η * (x * (2 - Real.exp η)) := mul_lt_mul_of_pos_left h3 (Real.exp_pos _)
      nlinarith [mul_nonneg x0 (sq_nonneg (Real.exp η - 1))]
    · linarith
  · unfold gMain gDiff
    rw [if_neg hU, if_neg hU, mul_zero, sub_zero, abs_of_nonneg (h.nonneg U)]
    refine (h.loud U hU).trans (le_of_eq ?_)
    ring

/-- The difference is small in the mean over every sector. -/
theorem Shape.diff (hR : Weak R sg A Λ) (h : Shape r R cl p β E₀ η g ρ) {M : ℝ}
    (hM : ∀ B : C → ZMod 2, ∫ V in Good (comp C) n {pat B}, ρ V ∂prior (pairGroup C) n ≤ M) (B : C → ZMod 2) :
    ∫ V in Good (comp C) n {pat B}, dens r R cl p β (gDiff E₀ η g) V ∂prior (pairGroup C) n ≤
      (Real.exp η - 1) * Real.exp η * M + Real.exp η * ∫ V, dens r R cl p β (gLoud E₀ g) V ∂prior (pairGroup C) n := by
  have e1 : 0 ≤ Real.exp η - 1 := by linarith [Real.one_le_exp h.eta]
  have e0 := (Real.exp_pos η).le
  have b1 := dens_bd (n := n) (cl := cl) (p := p) (β := β) (r := r) hR (gDiff E₀ η g)
  have b2 := dens_bd (n := n) (cl := cl) (p := p) (β := β) (r := r) hR (gLoud E₀ g)
  have p2 : ∀ V : Config (pairGroup C) n, 0 ≤ dens r R cl p β (gLoud E₀ g) V := by
    intro V
    unfold dens gLoud
    refine mul_nonneg (Real.exp_pos _).le ?_
    split_ifs
    · exact le_rfl
    · exact mul_nonneg h.E0 (h.g0 _)
  have pw : ∀ V : Config (pairGroup C) n, dens r R cl p β (gDiff E₀ η g) V ≤
      (Real.exp η - 1) * Real.exp η * ρ V + Real.exp η * dens r R cl p β (gLoud E₀ g) V := by
    intro V
    unfold dens gDiff gLoud
    by_cases hV : flags p.threshold V = ∅
    · rw [if_pos hV, if_pos hV, mul_zero, mul_zero, add_zero]
      have h1 := mul_le_mul_of_nonneg_left (h.lo V hV) e1
      calc Real.exp (-(cut r R).inChannels cl p β V) * (E₀ * (Real.exp η - 1)) = (Real.exp η - 1) * (E₀ * Real.exp (-(cut r R).inChannels cl p β V)) := by ring
        _ ≤ (Real.exp η - 1) * (Real.exp η * ρ V) := h1
        _ = _ := by ring
    · rw [if_neg hV, if_neg hV]
      have h1 := mul_nonneg (mul_nonneg e1 e0) (h.nonneg V)
      calc Real.exp (-(cut r R).inChannels cl p β V) * (Real.exp η * (E₀ * g (flags p.threshold V)))
          = Real.exp η * (Real.exp (-(cut r R).inChannels cl p β V) * (E₀ * g (flags p.threshold V))) := by ring
        _ ≤ _ := le_add_of_nonneg_left h1
  have i1 : Bd fun V => (Real.exp η - 1) * Real.exp η * ρ V := (Bd.const _).mul h.bd
  have i2 : Bd fun V => Real.exp η * dens r R cl p β (gLoud E₀ g) V := (Bd.const _).mul b2
  calc ∫ V in Good (comp C) n {pat B}, dens r R cl p β (gDiff E₀ η g) V ∂prior (pairGroup C) n
      ≤ ∫ V in Good (comp C) n {pat B}, ((Real.exp η - 1) * Real.exp η * ρ V + Real.exp η * dens r R cl p β (gLoud E₀ g) V) ∂prior (pairGroup C) n :=
        integral_mono (b1.integrable _) ((i1.add i2).integrable _) pw
    _ = (Real.exp η - 1) * Real.exp η * ∫ V in Good (comp C) n {pat B}, ρ V ∂prior (pairGroup C) n +
        Real.exp η * ∫ V in Good (comp C) n {pat B}, dens r R cl p β (gLoud E₀ g) V ∂prior (pairGroup C) n := by
        rw [integral_add (i1.integrable _) (i2.integrable _), integral_const_mul, integral_const_mul]
    _ ≤ _ := by
        refine add_le_add (mul_le_mul_of_nonneg_left (hM B) (mul_nonneg e1 e0)) (mul_le_mul_of_nonneg_left ?_ e0)
        exact setIntegral_le_integral (b2.integrable _) (Filter.Eventually.of_forall p2)

/-- **The sum of the sixteen terms for the real density.** -/
theorem four_near [Nonempty Γ] [Nonempty C] (h : Frame R cl p sg A Λ β r w q Γ c₁ c₂ c ts) (hs : Shape r R cl p β E₀ η g ρ) {M : ℝ}
    (hM : ∀ B : C → ZMod 2, ∫ V in Good (comp C) n {pat B}, ρ V ∂prior (pairGroup C) n ≤ M) :
    |four ρ (Phi1 R cl p β r w q Γ c ts) (T1 w ts) c| ≤
      c ^ 4 * (16 * ((Real.exp η - 1) * Real.exp η * M + Real.exp η * ∫ V, dens r R cl p β (gLoud E₀ g) V ∂prior (pairGroup C) n)) := by
  have b1 : Bd (Phi1 R cl p β r w q Γ c ts) := obs_bd h.pos h.win1
  have b2 : Bd (T1 (C := C) (n := n) w ts) := ind_bd
  have m1 : ∀ U, 0 ≤ Phi1 R cl p β r w q Γ c ts U ∧ Phi1 R cl p β r w q Γ c ts U ≤ 1 := fun U => obs_mem h.pos U
  have m2 : ∀ U, 0 ≤ T1 (C := C) (n := n) w ts U ∧ T1 (C := C) (n := n) w ts U ≤ 1 := fun U => ind_mem U
  have b3 := dens_bd (n := n) (cl := cl) (p := p) (β := β) (r := r) h.weak (gMain n E₀)
  have b4 := dens_bd (n := n) (cl := cl) (p := p) (β := β) (r := r) h.weak (gDiff E₀ η g)
  have e1 := four_sub (c := c) b1 b2 hs.bd b3
  rw [four_dens h, sub_zero] at e1
  rw [← e1]
  refine (four_le h (gDiff E₀ η g) hs.near).trans ?_
  have h3 : ∀ U : Config (pairGroup C) n, 0 ≤ dens r R cl p β (gDiff E₀ η g) U := fun U => (abs_nonneg _).trans (hs.near U)
  have h4 := YS_empty b1 b2 m1 m2 b4 h3 (hs.diff h.weak hM)
  calc 16 * c ^ 4 * YS (dens r R cl p β (gDiff E₀ η g)) (Phi1 R cl p β r w q Γ c ts) (T1 w ts) ∅ ≤ 16 * c ^ 4 * _ :=
        mul_le_mul_of_nonneg_left h4 (mul_nonneg (by norm_num) (pow_nonneg h.pos 4))
    _ = _ := by ring
end YMR110sd
#print axioms YMR110sd.four_near
