import BridgeSigns
/-!
# YM-R110yb, part 2: the integrals of the detector as sums over sectors of the field of level `m`

`Φ`, `T` are functions of the field of level `m`; `bk` is the conditional expectation on the finest lattice.

* `eOne`: the function `O - c₀ f̄ τ` of the fields of the detector.  With `(Φ, T)` it is `e₁`, with `(0, 1 - T)` it is `e₂`, and
  `O - c₀ f̄ = e₁ + e₂`;
* `four ρ Φ T c₀`: a sum over the assignments `a` of copies to the four quarters and over the subsets `S` of the quarters of integrals over
  the sectors with the density `ρ`;
* `I4_one`: `KK * I4 (eOne) = four (bare β) (bk Φ) (bk T) c₀` on the finest lattice;
* `four_level`: the same sum at level `m`, up to 16 times the error of one sector;
* **`bridge`**: all that the theorem on the detector asks for.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Bridge
open Lattice Wilson RG Cells MeasureTheory Set Filter Function Sectors Push.GridApprox
open YM.Sheets (Q)
open YM.Flats (std)
open YM.Pairs (Lab pairGroup comp Phi KK KK_pos Conf cls pat)
open YMR110x (a0 Box Field plaq sign action links sd pt)
open YMR110x.Det (FK FI cw cw_meas sl rfT rfS stackAt stackAt_cont stackAt_bd stackAt_cell stackMean stackMean_meas stackMean_bd I4 InCell)
open scoped BigOperators

/-! ### Real functions of a region -/

section Real
variable {G : Gauge} {n : Side} {X : Set (Site n)} {φ : Config G n → ℝ}

theorem int_env (h : Interior X (cx φ)) : Envelope φ := by
  obtain ⟨c, hc⟩ := h.cost
  exact ⟨Complex.measurable_re.comp h.borel, c, fun V => (Complex.norm_real (φ V)).symm.le.trans (hc V)⟩

theorem int_one_sub (h : Interior X (cx φ)) : Interior X (cx fun V => 1 - φ V) := by
  have h1 := (Interior.constant (G := G) X (1:ℂ)).plus (h.scale (-1))
  have e : (fun x => (1:ℂ) + -1 * cx φ x) = cx fun V => 1 - φ V := funext fun V => by
    change (1:ℂ) + -1 * ((φ V : ℝ) : ℂ) = ((1 - φ V : ℝ) : ℂ)
    push_cast; ring
  rwa [e] at h1

theorem int_zero (X : Set (Site n)) : Interior X (cx fun _ : Config G n => (0:ℝ)) := by
  have h1 := Interior.constant (G := G) X (0:ℂ)
  have e : (fun _ : Config G n => (0:ℂ)) = cx fun _ => (0:ℝ) := funext fun V => Complex.ofReal_zero.symm
  rwa [e] at h1

theorem rf_id : rf (false, false) = 1 := by
  refine Signed.ext rfl (funext fun i => ?_)
  change (if i = 0 then false else if i = 1 then false else false) = false
  split_ifs <;> rfl

theorem pull_ff (V : Config G n) : Lattice.pull (rf (false, false)) 0 V = V := by rw [rf_id, pull_id]
end Real

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side} {K : ℕ} (ι : C ≃ Fin K)

/-! ### Integrals over the fields of the detector -/

section Linear
variable {β : ℝ} {L : Fin 4 → ℕ} [∀ i, NeZero (L i)]

theorem FI_int {Φ : FK K L → ℝ} (hm : Measurable Φ) (hb : ∃ c, ∀ U, |Φ U| ≤ c) :
    Integrable (fun U => Φ U * ∏ k, Real.exp (-β * action false (U k))) (Measure.pi fun _ : Fin K => links L) := by
  obtain ⟨c, hc⟩ := hb
  have hw : Continuous fun U : FK K L => ∏ k, Real.exp (-β * action false (U k)) :=
    continuous_finsetProd _ fun k _ => Real.continuous_exp.comp
      (continuous_const.mul ((YMR110x.continuous_action false).comp (continuous_apply k)))
  exact (hw.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)).bdd_mul hm.aestronglyMeasurable
    (Eventually.of_forall hc)

theorem FI_sum {J : Type*} (s : Finset J) (r : J → ℝ) (Φ : J → FK K L → ℝ) (hm : ∀ i ∈ s, Measurable (Φ i))
    (hb : ∀ i ∈ s, ∃ c, ∀ U, |Φ i U| ≤ c) : FI β L (fun U => ∑ i ∈ s, r i * Φ i U) = ∑ i ∈ s, r i * FI β L (Φ i) := by
  unfold YMR110x.Det.FI
  have h : ∀ U : FK K L, (∑ i ∈ s, r i * Φ i U) * (∏ k, Real.exp (-β * action false (U k))) =
      ∑ i ∈ s, r i * (Φ i U * ∏ k, Real.exp (-β * action false (U k))) := fun U => by
    rw [Finset.sum_mul]; exact Finset.sum_congr rfl fun i _ => mul_assoc _ _ _
  rw [integral_congr_ae (Eventually.of_forall h), integral_finsetSum _ fun i hi => (FI_int (hm i hi) (hb i hi)).const_mul _]
  exact Finset.sum_congr rfl fun i _ => integral_const_mul _ _

theorem sum_bd {J : Type*} (s : Finset J) (r : J → ℝ) (Φ : J → FK K L → ℝ) (hb : ∀ i ∈ s, ∃ c, ∀ U, |Φ i U| ≤ c) :
    ∃ c, ∀ U, |∑ i ∈ s, r i * Φ i U| ≤ c := by
  classical
  induction s using Finset.induction_on with
  | empty => exact ⟨0, fun U => by simp⟩
  | insert i s hi ih =>
    obtain ⟨c, hc⟩ := ih fun j hj => hb j (Finset.mem_insert_of_mem hj)
    obtain ⟨d, hd⟩ := hb i (Finset.mem_insert_self _ _)
    refine ⟨|r i| * d + c, fun U => ?_⟩
    rw [Finset.sum_insert hi]
    refine (abs_add_le _ _).trans (add_le_add ?_ (hc U))
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hd U) (abs_nonneg _)

theorem prod_bd {J : Type*} (s : Finset J) (Φ : J → FK K L → ℝ) (hb : ∀ i ∈ s, ∃ c, ∀ U, |Φ i U| ≤ c) :
    ∃ c, ∀ U, |∏ i ∈ s, Φ i U| ≤ c := by
  classical
  induction s using Finset.induction_on with
  | empty => exact ⟨1, fun U => by simp⟩
  | insert i s hi ih =>
    obtain ⟨c, hc⟩ := ih fun j hj => hb j (Finset.mem_insert_of_mem hj)
    obtain ⟨d, hd⟩ := hb i (Finset.mem_insert_self _ _)
    refine ⟨d * c, fun U => ?_⟩
    rw [Finset.prod_insert hi, abs_mul]
    exact mul_le_mul (hd U) (hc U) (abs_nonneg _) ((abs_nonneg _).trans (hd U))
end Linear

/-- The product of the four reflected copies. -/
theorem I4_prod (β : ℝ) (e : FK K (LS n) → ℝ) :
    I4 (l := n.val) β e = FI β (LS n) fun U => ∏ σ : Bool × Bool, e (cw (mir σ) U) := by
  refine YMR110x.Det.FI_congr fun U => ?_
  rw [Fintype.prod_prod_type, Fintype.prod_bool, Fintype.prod_bool, Fintype.prod_bool]
  change e U * e (cw rfS U) * (e (cw rfT U) * e (cw rfS (cw rfT U))) =
    e (cw rfS (cw rfT U)) * e (cw rfT U) * (e (cw rfS U) * e U)
  ring

theorem mir_meas (σ : Bool × Bool) : Measurable (mir (n := n) σ) := by
  rcases σ with ⟨s, t⟩
  cases s <;> cases t
  · exact measurable_id
  · exact YMR110x.Det.rfS_meas
  · exact YMR110x.Det.rfT_meas
  · exact YMR110x.Det.rfS_meas.comp YMR110x.Det.rfT_meas

/-! ### The function `O - c₀ f̄ τ` -/

/-- `Φ - c₀ f̄ T` on the fields of the detector. -/
def eOne (β c₀ : ℝ) (Φ T : Config (pairGroup C) n → ℝ) (U : FK K (LS n)) : ℝ :=
  Φ (conf0 ι U) - c₀ * stackMean (l := n.val) β 1 1 U * T (conf0 ι U)

theorem eOne_meas (β c₀ : ℝ) {Φ T : Config (pairGroup C) n → ℝ} (h1 : Measurable Φ) (h2 : Measurable T) :
    Measurable (eOne ι β c₀ Φ T) :=
  (h1.comp (conf0_meas ι)).sub (((stackMean_meas β 1 1).const_mul c₀).mul (h2.comp (conf0_meas ι)))

theorem eOne_bd (β c₀ : ℝ) {Φ T : Config (pairGroup C) n → ℝ} (h1 : Envelope Φ) (h2 : Envelope T) :
    ∃ c, ∀ U, |eOne ι β c₀ Φ T U| ≤ c := by
  obtain ⟨a, ha⟩ := h1.cost
  obtain ⟨b, hb⟩ := h2.cost
  obtain ⟨d, hd⟩ := stackMean_bd (K := K) (l := n.val) β 1 1
  refine ⟨a + |c₀| * d * b, fun U => ?_⟩
  unfold eOne
  refine (abs_sub _ _).trans (add_le_add (ha _) ?_)
  rw [abs_mul, abs_mul]
  exact mul_le_mul (mul_le_mul_of_nonneg_left (hd U) (abs_nonneg _)) (hb _) (abs_nonneg _)
    (mul_nonneg (abs_nonneg _) ((abs_nonneg _).trans (hd U)))

/-- A function of the first quarter is a function of the cell. -/
theorem conf0_cell {h : ℕ} (hh : n.val = 2 * h) {φ : Config (pairGroup C) n → ℝ} (hφ : Interior (win n 2 (false, false)) (cx φ)) :
    InCell (l := n.val) h fun U : FK K (LS n) => φ (conf0 ι U) := by
  intro U V hUV
  refine Complex.ofReal_injective (hφ.localSites (conf0 ι U) (conf0 ι V) fun e he _ => ?_)
  obtain ⟨x, i⟩ := e
  refine congrArg (fun u => Phi u (std n (pat 0) (x, i))) (funext fun c => ?_)
  change U (ι c) (pt (x 0) (sl (x 1) (x 2, x 3)), i) = V (ι c) (pt (x 0) (sl (x 1) (x 2, x 3)), i)
  have key : ∀ j : Axis, ((2:ℕ):ℤ) ≤ lift x j → 2 * lift x j + 2 * ((2:ℕ):ℤ) ≤ n.val → (x j).val < h ∧ x j ≠ 0 := by
    intro j h1 h2
    obtain ⟨z, hz⟩ := Int.eq_ofNat_of_zero_le (show 0 ≤ lift x j by omega)
    have h3 : x j = ((z : ℕ) : Per n) := by rw [lift_cast x j, hz]; push_cast; rfl
    have h4 : (x j).val = z := by rw [h3]; exact ZMod.val_cast_of_lt (by omega)
    refine ⟨by omega, fun h5 => ?_⟩
    rw [h5, ZMod.val_zero] at h4
    omega
  obtain ⟨⟨a, b⟩, c', d⟩ := he
  dsimp only at a b c' d
  rw [sgB_false, one_mul] at a b c' d
  exact hUV (ι c) (x 0) (x 1) (x 2, x 3) i (key 0 a b).1 (key 1 c' d).1 (Or.inr (key 0 a b).2) (Or.inr (key 1 c' d).2)

theorem eOne_cell {h : ℕ} (hh : n.val = 2 * h) (h3 : 3 ≤ h) (β c₀ : ℝ) {Φ T : Config (pairGroup C) n → ℝ}
    (iΦ : Interior (win n 2 (false, false)) (cx Φ)) (iT : Interior (win n 2 (false, false)) (cx T)) :
    InCell (l := n.val) h (eOne ι β c₀ Φ T) := by
  intro U V hUV
  obtain ⟨m, rfl⟩ : ∃ m, h = m + 1 := ⟨h - 1, by omega⟩
  have e1 : Φ (conf0 ι U) = Φ (conf0 ι V) := conf0_cell ι hh iΦ U V hUV
  have e2 : T (conf0 ι U) = T (conf0 ι V) := conf0_cell ι hh iT U V hUV
  have e3 : ∀ k, stackAt (l := n.val) β 1 1 k U = stackAt (l := n.val) β 1 1 k V := fun k =>
    stackAt_cell (l := n.val) (by omega) le_rfl (by omega) le_rfl (by omega) k U V hUV
  have e4 : stackMean (l := n.val) β 1 1 U = stackMean (l := n.val) β 1 1 V := by
    unfold YMR110x.Det.stackMean; rw [Finset.sum_congr rfl fun k _ => e3 k]
  unfold eOne
  rw [e1, e2, e4]

/-- The mean of the flips over the copies. -/
theorem stackMean_sum (β : ℝ) (U : FK K (LS n)) :
    stackMean (l := n.val) β 1 1 U = (Fintype.card C : ℝ)⁻¹ * ∑ c, stackAt (l := n.val) β 1 1 (ι c) U := by
  unfold YMR110x.Det.stackMean
  rw [← Equiv.sum_comp ι, Fintype.card_congr ι, Fintype.card_fin]

/-- The product of the four reflected copies, multiplied out. -/
theorem four_expand (β c₀ : ℝ) (Φ T : Config (pairGroup C) n → ℝ) (U : FK K (LS n)) :
    ∏ σ : Bool × Bool, eOne ι β c₀ Φ T (cw (mir σ) U) = ((Fintype.card C : ℝ)⁻¹)^4 * ∑ a : Bool × Bool → C,
      ∑ S ∈ (Finset.univ : Finset (Bool × Bool)).powerset, (-c₀)^(Finset.univ \ S).card *
        ((∏ σ, (if σ ∈ S then Φ else T) (conf0 ι (cw (mir σ) U))) *
          ∏ σ ∈ Finset.univ \ S, stackAt (l := n.val) β 1 1 (ι (a σ)) (cw (mir σ) U)) := by
  have hc : (Fintype.card C : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  have h1 : ∀ W : FK K (LS n), eOne ι β c₀ Φ T W = (Fintype.card C : ℝ)⁻¹ *
      ∑ c, (Φ (conf0 ι W) + -c₀ * T (conf0 ι W) * stackAt (l := n.val) β 1 1 (ι c) W) := by
    intro W
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_add, ← mul_assoc, inv_mul_cancel₀ hc, one_mul,
      ← Finset.mul_sum]
    unfold eOne; rw [stackMean_sum ι]; ring
  rw [Finset.prod_congr rfl fun σ _ => h1 (cw (mir σ) U), Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ,
    show Fintype.card (Bool × Bool) = 4 from rfl, Finset.prod_univ_sum, Fintype.piFinset_univ]
  congr 1
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.prod_add]
  refine Finset.sum_congr rfl fun S _ => ?_
  rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib, Finset.prod_const]
  have h2 : ∏ σ : Bool × Bool, (if σ ∈ S then Φ else T) (conf0 ι (cw (mir σ) U)) =
      (∏ σ ∈ S, Φ (conf0 ι (cw (mir σ) U))) * ∏ σ ∈ Finset.univ \ S, T (conf0 ι (cw (mir σ) U)) := by
    rw [← Finset.prod_sdiff (Finset.subset_univ S), mul_comm]
    congr 1
    · exact Finset.prod_congr rfl fun σ hσ => by rw [if_pos hσ]
    · exact Finset.prod_congr rfl fun σ hσ => by rw [if_neg (Finset.mem_sdiff.1 hσ).2]
  rw [h2]; ring

/-! ### The sum over the sectors -/

/-- The sum over the assignments `a` of copies to the quarters and over the subsets `S` of the quarters. -/
def four (ρ Φ T : Config (pairGroup C) n → ℝ) (c₀ : ℝ) : ℝ :=
  ((Fintype.card C : ℝ)⁻¹)^4 * ∑ a : Bool × Bool → C, ∑ S ∈ (Finset.univ : Finset (Bool × Bool)).powerset,
    (-c₀)^(Finset.univ \ S).card * ∫ V in Good (comp C) n {pat (∑ σ ∈ Finset.univ \ S, Pi.single (a σ) 1)},
      (∏ σ, (if σ ∈ S then Φ else T) (Lattice.pull (rf σ) 0 V)) * ρ V ∂prior (pairGroup C) n

/-- **The integral of the detector over its box, as a sum over sectors of the finest lattice.** -/
theorem I4_one (hn : 4 ≤ n.val) {Φ T : Config (pairGroup C) n → ℝ} (iΦ : Interior (win n 2 (false, false)) (cx Φ))
    (iT : Interior (win n 2 (false, false)) (cx T)) (β c₀ : ℝ) :
    KK C n * I4 (l := n.val) (β / Fintype.card C) (eOne ι (β / Fintype.card C) c₀ Φ T) = four (bare β) Φ T c₀ := by
  set β' := β / Fintype.card C with hβ'
  have hΦ := int_env iΦ
  have hT := int_env iT
  have hE : ∀ (S : Finset (Bool × Bool)) (σ : Bool × Bool), Envelope (if σ ∈ S then Φ else T) := fun S σ => by
    split_ifs; exacts [hΦ, hT]
  have hI : ∀ (S : Finset (Bool × Bool)) (σ : Bool × Bool), Interior (win n 2 (false, false)) (cx (if σ ∈ S then Φ else T)) :=
    fun S σ => by split_ifs; exacts [iΦ, iT]
  obtain ⟨g, hg⟩ : ∃ g : (Bool × Bool → C) → Finset (Bool × Bool) → FK K (LS n) → ℝ, g = fun a S U =>
      (∏ σ, (if σ ∈ S then Φ else T) (conf0 ι (cw (mir σ) U))) *
        ∏ σ ∈ Finset.univ \ S, stackAt (l := n.val) β' 1 1 (ι (a σ)) (cw (mir σ) U) := ⟨_, rfl⟩
  have gm : ∀ a S, Measurable (g a S) := fun a S => by
    rw [hg]
    exact (Finset.measurable_prod _ fun σ _ => (hE S σ).meas.comp ((conf0_meas ι).comp (cw_meas (mir_meas σ)))).mul
      (Finset.measurable_prod _ fun σ _ => (stackAt_cont β' 1 1 (ι (a σ))).measurable.comp (cw_meas (mir_meas σ)))
  have gb : ∀ a S, ∃ c, ∀ U, |g a S U| ≤ c := fun a S => by
    obtain ⟨c, hc⟩ := prod_bd Finset.univ (fun (σ : Bool × Bool) (U : FK K (LS n)) => (if σ ∈ S then Φ else T) (conf0 ι (cw (mir σ) U)))
      fun σ _ => (hE S σ).cost.imp fun _ h _ => h _
    obtain ⟨d, hd⟩ := prod_bd (Finset.univ \ S) (fun (σ : Bool × Bool) (U : FK K (LS n)) =>
      stackAt (l := n.val) β' 1 1 (ι (a σ)) (cw (mir σ) U)) fun σ _ => (stackAt_bd β' 1 1 (ι (a σ))).imp fun _ h _ => h _
    refine ⟨c * d, fun U => ?_⟩
    rw [hg]
    change |(∏ σ : Bool × Bool, (if σ ∈ S then Φ else T) (conf0 ι (cw (mir σ) U))) * _| ≤ _
    rw [abs_mul]; exact mul_le_mul (hc U) (hd U) (abs_nonneg _) ((abs_nonneg _).trans (hc U))
  have e1 : I4 (l := n.val) β' (eOne ι β' c₀ Φ T) = FI β' (LS n) fun U => ∑ a : Bool × Bool → C, ((Fintype.card C : ℝ)⁻¹)^4 *
      ∑ S ∈ (Finset.univ : Finset (Bool × Bool)).powerset, (-c₀)^(Finset.univ \ S).card * g a S U := by
    rw [I4_prod]
    refine YMR110x.Det.FI_congr fun U => ?_
    rw [four_expand ι β' c₀ Φ T U, Finset.mul_sum, hg]
  have e2 : I4 (l := n.val) β' (eOne ι β' c₀ Φ T) = ((Fintype.card C : ℝ)⁻¹)^4 * ∑ a : Bool × Bool → C,
      ∑ S ∈ (Finset.univ : Finset (Bool × Bool)).powerset, (-c₀)^(Finset.univ \ S).card * FI β' (LS n) (g a S) := by
    rw [e1, FI_sum Finset.univ (fun _ => ((Fintype.card C : ℝ)⁻¹)^4)
      (fun a U => ∑ S ∈ (Finset.univ : Finset (Bool × Bool)).powerset, (-c₀)^(Finset.univ \ S).card * g a S U)
      (fun a _ => Finset.measurable_sum _ fun S _ => (gm a S).const_mul _) (fun a _ => sum_bd _ _ _ fun S _ => gb a S), Finset.mul_sum]
    exact Finset.sum_congr rfl fun a _ => congrArg _ (FI_sum _ _ _ (fun S _ => gm a S) fun S _ => gb a S)
  rw [e2]
  unfold four
  rw [mul_left_comm, Finset.mul_sum]
  congr 1
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun S _ => ?_
  rw [mul_left_comm]
  congr 1
  rw [hg]
  exact sector_four ι hn (φ := fun σ => if σ ∈ S then Φ else T) (hE S) (hI S) a (Finset.univ \ S) β

/-- Without the first function only the term with four flips remains. -/
theorem four_zero (ρ T : Config (pairGroup C) n → ℝ) (c₀ : ℝ) : four ρ (fun _ => 0) T c₀ = ((Fintype.card C : ℝ)⁻¹)^4 *
    ∑ a : Bool × Bool → C, c₀^4 * ∫ V in Good (comp C) n {pat (∑ σ, Pi.single (a σ) 1)},
      (∏ σ : Bool × Bool, T (Lattice.pull (rf σ) 0 V)) * ρ V ∂prior (pairGroup C) n := by
  unfold four
  congr 1
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.sum_eq_single ∅]
  · rw [Finset.sdiff_empty, Finset.card_univ, show Fintype.card (Bool × Bool) = 4 from rfl, Even.neg_pow (by decide)]
    congr 1
  · intro S _ hS
    obtain ⟨σ₀, h₀⟩ := Finset.nonempty_iff_ne_empty.2 hS
    have h : ∀ V : Config (pairGroup C) n, (∏ σ, (if σ ∈ S then (fun _ => (0:ℝ)) else T) (Lattice.pull (rf σ) 0 V)) * ρ V = 0 := fun V => by
      rw [Finset.prod_eq_zero (Finset.mem_univ σ₀) (by rw [if_pos h₀]), zero_mul]
    rw [integral_congr_ae (Eventually.of_forall h), integral_zero, mul_zero]
  · intro h; exact absurd (Finset.empty_mem_powerset _) h

/-- The number of the assignments. -/
theorem card_assign : ((Fintype.card C : ℝ)⁻¹)^4 * (Fintype.card (Bool × Bool → C) : ℝ) = 1 := by
  have hc : (Fintype.card C : ℝ) ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
  rw [Fintype.card_fun, show Fintype.card (Bool × Bool) = 4 from rfl]
  push_cast
  rw [← mul_pow, inv_mul_cancel₀ hc, one_pow]

/-- The bound of the term with four flips by one factor. -/
theorem four_zero_le {ρ T : Config (pairGroup C) n → ℝ} (hρ : ∀ V, 0 ≤ ρ V) (iρ : Integrable ρ (prior (pairGroup C) n))
    (hT : Measurable T) (h0 : ∀ V, 0 ≤ T V) (h1 : ∀ V, T V ≤ 1) {D : ℝ}
    (hD : ∀ B : C → ZMod 2, (∫ V in Good (comp C) n {pat B}, T V * ρ V ∂prior (pairGroup C) n) ≤ D) {c₀ : ℝ} (hc : 0 ≤ c₀) :
    0 ≤ four ρ (fun _ => 0) T c₀ ∧ four ρ (fun _ => 0) T c₀ ≤ c₀^4 * D := by
  have hTp : ∀ σ : Bool × Bool, Measurable fun V : Config (pairGroup C) n => T (Lattice.pull (rf σ) 0 V) := fun σ =>
    hT.comp (continuous_pull (rf σ) 0).measurable
  have p0 : ∀ V : Config (pairGroup C) n, 0 ≤ ∏ σ : Bool × Bool, T (Lattice.pull (rf σ) 0 V) := fun V =>
    Finset.prod_nonneg fun σ _ => h0 _
  have p1 : ∀ V : Config (pairGroup C) n, ∏ σ : Bool × Bool, T (Lattice.pull (rf σ) 0 V) ≤ T V := fun V => by
    rw [← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ (false, false)), pull_ff]
    exact mul_le_of_le_one_right (h0 V) (Finset.prod_le_one (fun σ _ => h0 _) fun σ _ => h1 _)
  have i1 : Integrable (fun V => T V * ρ V) (prior (pairGroup C) n) :=
    iρ.bdd_mul hT.aestronglyMeasurable (Eventually.of_forall fun V => by rw [Real.norm_eq_abs, abs_of_nonneg (h0 V)]; exact h1 V)
  have i2 : Integrable (fun V => (∏ σ : Bool × Bool, T (Lattice.pull (rf σ) 0 V)) * ρ V) (prior (pairGroup C) n) :=
    iρ.bdd_mul (Finset.measurable_prod _ fun σ _ => hTp σ).aestronglyMeasurable
      (Eventually.of_forall fun V => by rw [Real.norm_eq_abs, abs_of_nonneg (p0 V)]; exact (p1 V).trans (h1 V))
  have b0 : ∀ B : C → ZMod 2, 0 ≤ ∫ V in Good (comp C) n {pat B}, (∏ σ : Bool × Bool, T (Lattice.pull (rf σ) 0 V)) * ρ V ∂prior (pairGroup C) n :=
    fun B => integral_nonneg fun V => mul_nonneg (p0 V) (hρ V)
  have b1 : ∀ B : C → ZMod 2, (∫ V in Good (comp C) n {pat B}, (∏ σ : Bool × Bool, T (Lattice.pull (rf σ) 0 V)) * ρ V
      ∂prior (pairGroup C) n) ≤ D := fun B =>
    (integral_mono i2.integrableOn i1.integrableOn fun V => mul_le_mul_of_nonneg_right (p1 V) (hρ V)).trans (hD B)
  have q0 : 0 ≤ ((Fintype.card C : ℝ)⁻¹)^4 := by positivity
  rw [four_zero]
  constructor
  · exact mul_nonneg q0 (Finset.sum_nonneg fun a _ => mul_nonneg (pow_nonneg hc 4) (b0 _))
  · calc _ ≤ ((Fintype.card C : ℝ)⁻¹)^4 * ∑ _a : Bool × Bool → C, c₀^4 * D :=
          mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun a _ => mul_le_mul_of_nonneg_left (b1 _) (pow_nonneg hc 4)) q0
      _ = c₀^4 * D := by
          rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, ← mul_assoc, card_assign, one_mul]

/-! ### The change of the level -/

section Level
variable {A : History (pairGroup C)} {N p m : ℕ}

/-- **The sum over the sectors at level `m`.**  `D` is the error of one sector (`sector_bk`). -/
theorem four_level (hm : m ≤ N) {w : ℕ} (hw : 30 * (A.levels.clock.J m + 5) ≤ w) {Φ T : Config (pairGroup C) (A.S.side m p) → ℝ}
    (iΦ : Interior (win (A.S.side m p) w (false, false)) (cx Φ)) (iT : Interior (win (A.S.side m p) w (false, false)) (cx T))
    (bΦ : ∀ V, |Φ V| ≤ 1) (bT : ∀ V, |T V| ≤ 1) {D : ℝ}
    (hD : ∀ (H : Set (Axis → Lab C)) (φ : Config (pairGroup C) (A.S.side m p) → ℝ), Measurable φ → (∀ U, |φ U| ≤ 1) →
      |(∫ U in Good (comp C) (A.S.side N p) H, bk A N p hm φ U * bare (A.β N p N) U ∂prior (pairGroup C) (A.S.side N p)) -
        ∫ V in Good (comp C) (A.S.side m p) H, φ V * (A.rep N p m).eval V ∂prior (pairGroup C) (A.S.side m p)| ≤ D)
    {c₀ : ℝ} (h0 : 0 ≤ c₀) (h1 : c₀ ≤ 1) :
    |four (bare (A.β N p N)) (bk A N p hm Φ) (bk A N p hm T) c₀ - four (A.rep N p m).eval Φ T c₀| ≤ 16 * D := by
  have q0 : 0 ≤ ((Fintype.card C : ℝ)⁻¹)^4 := by positivity
  have hE : ∀ (S : Finset (Bool × Bool)) (σ : Bool × Bool), Envelope (if σ ∈ S then Φ else T) := fun S σ => by
    split_ifs; exacts [int_env iΦ, int_env iT]
  have hI : ∀ (S : Finset (Bool × Bool)) (σ : Bool × Bool),
      Interior (win (A.S.side m p) w (false, false)) (cx (if σ ∈ S then Φ else T)) := fun S σ => by split_ifs; exacts [iΦ, iT]
  have hB : ∀ (S : Finset (Bool × Bool)) (σ : Bool × Bool) (V), |(if σ ∈ S then Φ else T) V| ≤ 1 := fun S σ V => by
    split_ifs; exacts [bΦ V, bT V]
  have hS : ∀ (S : Finset (Bool × Bool)) (U : Config (pairGroup C) (A.S.side N p)),
      ∏ σ, (if σ ∈ S then bk A N p hm Φ else bk A N p hm T) (Lattice.pull (rf σ) 0 U) =
        bk A N p hm (fun V => ∏ σ, (if σ ∈ S then Φ else T) (Lattice.pull (rf σ) 0 V)) U := fun S U => by
    rw [bk_four A N p hm hw (fun σ => if σ ∈ S then Φ else T) (hE S) (hI S) U]
    exact Finset.prod_congr rfl fun σ _ => by split_ifs <;> rfl
  have D0 : 0 ≤ D := (abs_nonneg _).trans (hD ∅ (fun _ => 0) measurable_const fun _ => by simp)
  have t : ∀ (a : Bool × Bool → C) (S : Finset (Bool × Bool)),
      |(-c₀)^(Finset.univ \ S).card * (∫ U in Good (comp C) (A.S.side N p) {pat (∑ σ ∈ Finset.univ \ S, Pi.single (a σ) 1)},
        (∏ σ, (if σ ∈ S then bk A N p hm Φ else bk A N p hm T) (Lattice.pull (rf σ) 0 U)) * bare (A.β N p N) U
          ∂prior (pairGroup C) (A.S.side N p)) -
        (-c₀)^(Finset.univ \ S).card * ∫ V in Good (comp C) (A.S.side m p) {pat (∑ σ ∈ Finset.univ \ S, Pi.single (a σ) 1)},
          (∏ σ, (if σ ∈ S then Φ else T) (Lattice.pull (rf σ) 0 V)) * (A.rep N p m).eval V
            ∂prior (pairGroup C) (A.S.side m p)| ≤ D := by
    intro a S
    rw [← mul_sub, abs_mul]
    have k1 : |(-c₀)^(Finset.univ \ S).card| ≤ 1 := by
      rw [abs_pow, abs_neg, abs_of_nonneg h0]; exact pow_le_one₀ h0 h1
    have k2 := hD {pat (∑ σ ∈ Finset.univ \ S, Pi.single (a σ) 1)} (fun V => ∏ σ, (if σ ∈ S then Φ else T) (Lattice.pull (rf σ) 0 V))
      (Finset.measurable_prod _ fun σ _ => (hE S σ).meas.comp (continuous_pull (rf σ) 0).measurable) fun V => by
        rw [Finset.abs_prod]; exact Finset.prod_le_one (fun σ _ => abs_nonneg _) fun σ _ => hB S σ _
    rw [integral_congr_ae (Eventually.of_forall fun U => congrArg (· * bare (A.β N p N) U) (hS S U))]
    exact (mul_le_mul k1 k2 (abs_nonneg _) zero_le_one).trans_eq (one_mul D)
  unfold four
  rw [← mul_sub, abs_mul, abs_of_nonneg q0, ← Finset.sum_sub_distrib]
  calc _ ≤ ((Fintype.card C : ℝ)⁻¹)^4 * ∑ _a : Bool × Bool → C, (16 * D) := by
        refine mul_le_mul_of_nonneg_left ((Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun a _ => ?_)) q0
        rw [← Finset.sum_sub_distrib]
        refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum fun S _ => t a S).trans_eq ?_)
        rw [Finset.sum_const, Finset.card_powerset, Finset.card_univ, show Fintype.card (Bool × Bool) = 4 from rfl, nsmul_eq_mul]
        norm_num
    _ = 16 * D := by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, ← mul_assoc, card_assign, one_mul]

/-- **The bridge.**  From two functions `Φ`, `T` of the window of level `m` to the functions of the detector on the finest lattice: `O`
has values in `[0, 1]`, `O - c₀ f̄ = e₁ + e₂`, both parts are functions of the cell, and their integrals over the box of the detector are
bounded by the sum over the sectors of level `m` and by the weight of `1 - T` at level `m`. -/
theorem bridge (ι : C ≃ Fin K) (hA : A.Selected) (hm : m ≤ N) {h : ℕ} (hh : (A.S.side N p).val = 2 * h) (h3 : 3 ≤ h) {w : ℕ}
    (hw : 30 * (A.levels.clock.J m + 5) + 1 ≤ w) {Φ T : Config (pairGroup C) (A.S.side m p) → ℝ}
    (iΦ : Interior (win (A.S.side m p) w (false, false)) (cx Φ)) (iT : Interior (win (A.S.side m p) w (false, false)) (cx T))
    (Φ0 : ∀ V, 0 ≤ Φ V) (Φ1 : ∀ V, Φ V ≤ 1) (T0 : ∀ V, 0 ≤ T V) (T1 : ∀ V, T V ≤ 1) {D : ℝ}
    (hD : ∀ (H : Set (Axis → Lab C)) (φ : Config (pairGroup C) (A.S.side m p) → ℝ), Measurable φ → (∀ U, |φ U| ≤ 1) →
      |(∫ U in Good (comp C) (A.S.side N p) H, bk A N p hm φ U * bare (A.β N p N) U ∂prior (pairGroup C) (A.S.side N p)) -
        ∫ V in Good (comp C) (A.S.side m p) H, φ V * (A.rep N p m).eval V ∂prior (pairGroup C) (A.S.side m p)| ≤ D)
    {D' : ℝ} (hD' : ∀ B : C → ZMod 2, (∫ V in Good (comp C) (A.S.side m p) {pat B}, (1 - T V) * (A.rep N p m).eval V
      ∂prior (pairGroup C) (A.S.side m p)) ≤ D') {c₀ : ℝ} (h0 : 0 ≤ c₀) (h1 : c₀ ≤ 1) :
    ∃ O e₁ e₂ : FK K (sd (A.S.side N p).val ![(A.S.side N p).val, (A.S.side N p).val, (A.S.side N p).val]) → ℝ,
      Measurable O ∧ (∀ U, 0 ≤ O U) ∧ (∀ U, O U ≤ 1) ∧
      (∀ U, O U - c₀ * stackMean (A.β N p N / Fintype.card C) 1 1 U = e₁ U + e₂ U) ∧
      (Measurable e₁ ∧ (∃ c, ∀ U, |e₁ U| ≤ c) ∧ InCell h e₁) ∧ (Measurable e₂ ∧ (∃ c, ∀ U, |e₂ U| ≤ c) ∧ InCell h e₂) ∧
      KK C (A.S.side N p) * I4 (A.β N p N / Fintype.card C) e₁ ≤ |four (A.rep N p m).eval Φ T c₀| + 16 * D ∧
      KK C (A.S.side N p) * I4 (A.β N p N / Fintype.card C) e₂ ≤ c₀^4 * D' + 16 * D := by
  set β' := A.β N p N / Fintype.card C with hβ'
  have hn : 4 ≤ (A.S.side N p).val := by omega
  have eΦ := int_env iΦ
  have eT := int_env iT
  have iU := int_one_sub iT
  have i0 := int_zero (G := pairGroup C) (win (A.S.side m p) w (false, false))
  have bΦ : ∀ V, |Φ V| ≤ 1 := fun V => by rw [abs_of_nonneg (Φ0 V)]; exact Φ1 V
  have bT : ∀ V, |T V| ≤ 1 := fun V => by rw [abs_of_nonneg (T0 V)]; exact T1 V
  have bU : ∀ V, |1 - T V| ≤ 1 := fun V => by rw [abs_of_nonneg (by linarith [T1 V])]; linarith [T0 V]
  have b0 : ∀ _ : Config (pairGroup C) (A.S.side m p), |(0:ℝ)| ≤ 1 := fun _ => by simp
  have jΦ := bk_win A N p hm (v := 1) hw eΦ iΦ
  have jT := bk_win A N p hm (v := 1) hw eT iT
  have jU := bk_win A N p hm (v := 1) hw (int_env iU) iU
  have j0 := bk_win A N p hm (v := 1) hw (int_env i0) i0
  have z0 : ∀ U, bk A N p hm (fun _ => (0:ℝ)) U = 0 := fun U => by
    have := bk_le A N p hm (φ := fun _ => (0:ℝ)) measurable_const (C := 0) (fun _ => by simp) U
    exact abs_nonpos_iff.1 this
  have L1 := four_level hm (by omega) iΦ iT bΦ bT hD h0 h1
  have L2 := four_level hm (by omega) i0 iU b0 bU hD h0 h1
  have mU : Measurable fun V => 1 - T V := measurable_const.sub eT.meas
  have L3 := four_zero_le (n := A.S.side m p) (rep_nonneg hA hm) (rep_integrable hA hm) mU
    (fun V => by linarith [T1 V]) (fun V => by linarith [T0 V]) hD' h0
  refine ⟨fun U => bk A N p hm Φ (conf0 ι U), eOne ι β' c₀ (bk A N p hm Φ) (bk A N p hm T),
    eOne ι β' c₀ (bk A N p hm fun _ => 0) (bk A N p hm fun V => 1 - T V), (bk_meas A N p hm eΦ).comp (conf0_meas ι),
    fun U => (bk_mem A N p hm eΦ.meas Φ0 Φ1 _).1, fun U => (bk_mem A N p hm eΦ.meas Φ0 Φ1 _).2, fun U => ?_,
    ⟨eOne_meas ι β' c₀ (bk_meas A N p hm eΦ) (bk_meas A N p hm eT), eOne_bd ι β' c₀ (bk_env A N p hm eΦ) (bk_env A N p hm eT),
      eOne_cell ι hh h3 β' c₀ jΦ jT⟩,
    ⟨eOne_meas ι β' c₀ (bk_meas A N p hm (int_env i0)) (bk_meas A N p hm (int_env iU)),
      eOne_bd ι β' c₀ (bk_env A N p hm (int_env i0)) (bk_env A N p hm (int_env iU)), eOne_cell ι hh h3 β' c₀ j0 jU⟩, ?_, ?_⟩
  · unfold eOne
    rw [z0, bk_one_sub A N p hm eT]; ring
  · rw [I4_one ι hn jΦ jT (A.β N p N) c₀]
    have := abs_le.1 L1
    linarith [le_abs_self (four (A.rep N p m).eval Φ T c₀), this.2]
  · rw [I4_one ι hn j0 jU (A.β N p N) c₀]
    have := abs_le.1 L2
    linarith [L3.2, this.2]
end Level
end YM.Bridge
#print axioms YM.Bridge.I4_one
#print axioms YM.Bridge.four_level
#print axioms YM.Bridge.bridge
