import YM.Work.H03
import YM.RG.ActivityBounds
import YM.Push.ABSOLUTE_SUMS.Basic

/-!
# The majorant of the cluster weights (YM-R110s, clause (C4) and the key step of Lemmas 3 and 6)

Every weight `K i` of an activity family is replaced by `q * sup |K i|` on the fields where the
label is eligible.  The new family satisfies all structural conditions of the old one, with the same
labels and the same permutations, and with the bound `q * w` in place of `w`.  Its cluster sum is a
function of the set of flagged sites alone when the labels carry no further test.  On a field with a
flagged site the old cluster sum is at most `q⁻¹` times the new one, for `q ≥ 1`.
-/

set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110s

open YM YM.RG YM.Lattice YM.Wilson MeasureTheory Filter Set
open scoped BigOperators Classical

variable {n : Side} {G : Gauge}

/-- The supremum of a weight. -/
def top (A : Activities G n) (i : ℕ) : ℝ := ⨆ U : Config G n, ‖A.K i U‖

/-- All weights replaced by `q` times their supremum on the eligible fields. -/
def majorant (A : Activities G n) (p : BudgetPoint) (q : ℝ) : Activities G n where
  reg := A.reg
  forced := A.forced
  E := A.E
  K i U := if (A.forced i).eligible p.threshold U then q * top A i else 0

variable {A : Activities G n} {p : BudgetPoint} {q δ w : ℝ}

lemma top_nonneg (i : ℕ) : 0 ≤ top A i := Real.iSup_nonneg fun _ => norm_nonneg _

lemma le_top {i : ℕ} {c : ℝ} (h : ∀ U, ‖A.K i U‖ ≤ c) (U : Config G n) : ‖A.K i U‖ ≤ top A i :=
  le_ciSup (f := fun U : Config G n => ‖A.K i U‖) ⟨c, by rintro _ ⟨V, rfl⟩; exact h V⟩ U

lemma top_le {i : ℕ} {c : ℝ} (h : ∀ U, ‖A.K i U‖ ≤ c) : top A i ≤ c := by
  haveI : Nonempty (Config G n) := ⟨1⟩
  exact ciSup_le h

/-- A lattice symmetry permutes the fields. -/
lemma pull_surjective (s : Signed) (b : Site n) :
    Function.Surjective (fun U : Config G n => pull s b U) := by
  intro U
  obtain ⟨a, ha⟩ : ∃ a : Site n, affine s⁻¹ a b = 0 := ⟨-(s⁻¹.act b), by simp [affine]⟩
  refine ⟨pull s⁻¹ a U, ?_⟩
  show pull s b (pull s⁻¹ a U) = U
  have hb : affine s⁻¹ a b = 0 := ha
  rw [pull_pull, hb, inv_mul_cancel, pull_id]

/-- The supremum does not change under a symmetry. -/
lemma top_move {s : Signed} {b : Site n} (F : A.Moves s b) (i : ℕ) : top A (F.kp i) = top A i := by
  unfold top
  simp_rw [F.valuesK i]
  exact (pull_surjective (G := G) s b).iSup_comp (fun V : Config G n => ‖A.K i V‖)

/-- The same permutations serve for the majorant. -/
def majorantMoves (q : ℝ) (p : BudgetPoint) {s : Signed} {b : Site n} (F : A.Moves s b) :
    (majorant A p q).Moves s b where
  ep := F.ep
  kp := F.kp
  reg_site := F.reg_site
  reg_support := F.reg_support
  forced_support := F.forced_support
  forced_inventory := F.forced_inventory
  forced_tests := F.forced_tests
  valuesE := F.valuesE
  valuesK i U := by
    have h := Work.H03.eligible_send s b p.threshold U (A.forced i) (A.forced (F.kp i))
      (F.forced_support i) (F.forced_inventory i) (F.forced_tests i U)
    show (if (A.forced (F.kp i)).eligible p.threshold U then q * top A (F.kp i) else 0) =
      if (A.forced i).eligible p.threshold (pull s b U) then q * top A i else 0
    rw [top_move F i]
    exact if_congr h rfl rfl

lemma majorant_forced (H : A.ForcedFamily p) : (majorant A p q).ForcedFamily p where
  sym i k U := by
    have h := Work.H03.eligible_gauge p.threshold (A.forced i) k U (H.symtest i k U)
    show (if _ then _ else _) = if _ then _ else _
    exact if_congr h rfl rfl
  symtest := H.symtest
  meas i := Measurable.ite (Work.H03.eligible_measurable p.threshold (A.forced i) (H.meas_test i))
    measurable_const measurable_const
  meas_test := H.meas_test
  reads i := by
    intro U V ha hf
    have h := Work.H03.eligible_reads p.threshold (A.forced i) (H.reads_test i) U V ha hf
    show (if _ then _ else _) = if _ then _ else _
    exact if_congr (iff_of_eq h) rfl rfl
  reads_test := H.reads_test
  permit i U h := by
    by_contra hn
    exact h (if_neg hn)

lemma majorant_bound (hq : 0 ≤ q) (H : A.KBound p w) : (majorant A p q).KBound p (q * w) := by
  obtain ⟨b, hb, hs⟩ := H
  refine ⟨fun i => q * b i, fun i => ⟨mul_nonneg hq (hb i).1, fun U => ?_⟩, fun x => ?_⟩
  · show ‖(if _ then q * top A i else 0 : ℝ)‖ ≤ q * b i
    split_ifs
    · rw [Real.norm_of_nonneg (mul_nonneg hq (top_nonneg i))]
      exact mul_le_mul_of_nonneg_left (top_le (hb i).2) hq
    · rw [norm_zero]; exact mul_nonneg hq (hb i).1
  · have h := Push.AbsoluteSums.budget_scale hq (hs x)
    refine (congrArg (fun f => SumBudget f (q * w)) ?_).mp h
    funext i
    show q * (if x ∈ (A.forced i).support then p.mass (A.forced i).support (b i) else 0) =
      if x ∈ (A.forced i).support then p.mass (A.forced i).support (q * b i) else 0
    split_ifs
    · unfold BudgetPoint.mass; ring
    · ring

/-- **Clause (C4).** The majorant is an admissible family with the bound `q * w`. -/
theorem majorant_valid (hq : 0 ≤ q) (H : A.Valid p δ w) : (majorant A p q).Valid p δ (q * w) where
  regular := ⟨H.regular.smooth, H.regular.at_flat, H.regular.vanish⟩
  forced := majorant_forced H.forced
  moves s b := (H.moves s b).map (majorantMoves q p)
  boundE := H.boundE
  boundK := majorant_bound hq H.boundK

/-- **Only the flagged sites enter.** If the further tests depend only on the flagged sites, the cluster sum of the majorant is a
function of the set of flagged sites. -/
theorem majorant_gas_congr {U V : Config G n} (ht : ∀ i, (A.forced i).extraTest U ↔ (A.forced i).extraTest V)
    (h : flags p.threshold U = flags p.threshold V) :
    (majorant A p q).gas p U = (majorant A p q).gas p V := by
  have he (i : ℕ) : (A.forced i).eligible p.threshold U ↔ (A.forced i).eligible p.threshold V := by
    unfold ForcedAddress.eligible
    rw [h]
    exact and_congr_right fun _ => ht i
  have hK (i : ℕ) : (majorant A p q).K i U = (majorant A p q).K i V := if_congr (he i) rfl rfl
  have ha (b : Finset ℕ) : (majorant A p q).admissible p U b ↔ (majorant A p q).admissible p V b := by
    unfold Activities.admissible; rw [h]
  unfold Activities.gas
  refine tsum_congr fun b => ?_
  unfold Activities.gasOccurrence
  exact if_congr (ha b) (Finset.prod_congr rfl fun i _ => hK i) rfl

lemma majorant_nonneg (hq : 0 ≤ q) (i : ℕ) (U : Config G n) : 0 ≤ (majorant A p q).K i U := by
  show 0 ≤ (if _ then q * top A i else 0 : ℝ)
  split_ifs
  · exact mul_nonneg hq (top_nonneg i)
  · exact le_rfl

/-- One weight against the majorant. -/
lemma weight_le (H : A.Valid p δ w) (i : ℕ) (U : Config G n) :
    ‖A.K i U‖ ≤ (majorant A p 1).K i U := by
  obtain ⟨b, hb, _⟩ := H.boundK
  show ‖A.K i U‖ ≤ (if _ then 1 * top A i else 0 : ℝ)
  split_ifs with h
  · rw [one_mul]; exact le_top (hb i).2 U
  · rw [norm_le_zero_iff]
    by_contra hn
    exact h (H.forced.permit i U hn)

lemma majorant_scale (i : ℕ) (U : Config G n) :
    (majorant A p q).K i U = q * (majorant A p 1).K i U := by
  show (if _ then q * top A i else 0 : ℝ) = q * (if _ then 1 * top A i else 0 : ℝ)
  split_ifs
  · rw [one_mul]
  · rw [mul_zero]

/-- One term of the cluster sum on a field with a flagged site. -/
lemma occurrence_le (hq : 1 ≤ q) (H : A.Valid p δ w) {U : Config G n}
    (hU : flags p.threshold U ≠ ∅) (b : Finset ℕ) :
    ‖A.gasOccurrence p b U‖ ≤ q⁻¹ * (majorant A p q).gasOccurrence p b U := by
  have hq0 : 0 < q := lt_of_lt_of_le zero_lt_one hq
  unfold Activities.gasOccurrence
  by_cases ha : A.admissible p U b
  · have ha' : (majorant A p q).admissible p U b := ha
    rw [if_pos ha, if_pos ha', norm_prod]
    have hb : b.Nonempty := by
      rw [Finset.nonempty_iff_ne_empty]
      rintro rfl
      apply hU
      rw [← ha.2]; simp
    have h1 : ∏ i ∈ b, ‖A.K i U‖ ≤ ∏ i ∈ b, (majorant A p 1).K i U :=
      Finset.prod_le_prod (fun _ _ => norm_nonneg _) fun i _ => weight_le H i U
    have h2 : ∏ i ∈ b, (majorant A p q).K i U = q ^ b.card * ∏ i ∈ b, (majorant A p 1).K i U := by
      simp_rw [majorant_scale (A := A) (p := p) (q := q)]
      rw [Finset.prod_mul_distrib, Finset.prod_const]
    have h3 : 0 ≤ ∏ i ∈ b, (majorant A p 1).K i U :=
      Finset.prod_nonneg fun i _ => majorant_nonneg zero_le_one i U
    have h4 : q ≤ q ^ b.card := le_self_pow₀ hq (Finset.card_pos.mpr hb).ne'
    rw [h2, ← mul_assoc]
    refine h1.trans (le_mul_of_one_le_left h3 ?_)
    rw [← div_eq_inv_mul, le_div_iff₀ hq0, one_mul]
    exact h4
  · have ha' : ¬ (majorant A p q).admissible p U b := ha
    rw [if_neg ha, if_neg ha', norm_zero, mul_zero]

/-- **The gain.** On a field with a flagged site the cluster sum is at most `q⁻¹` times that of the
majorant. -/
theorem gas_le (hq : 1 ≤ q) (H : A.Valid p δ w) {U : Config G n} (hU : flags p.threshold U ≠ ∅) :
    ‖A.gas p U‖ ≤ q⁻¹ * (majorant A p q).gas p U := by
  have hq0 : 0 ≤ q := zero_le_one.trans hq
  have hs : Summable fun b => (majorant A p q).gasOccurrence p b U := by
    obtain ⟨c, hc, h⟩ := Activities.gasSeries (majorant_valid hq0 H)
    exact Summable.of_norm_bounded hc fun b => h b U
  have ht := hs.mul_left q⁻¹
  unfold Activities.gas
  rw [← tsum_mul_left]
  exact tsum_of_norm_bounded ht.hasSum fun b => occurrence_le hq H hU b

end YMR110s

#print axioms YMR110s.majorant_valid
#print axioms YMR110s.majorant_gas_congr
#print axioms YMR110s.gas_le
