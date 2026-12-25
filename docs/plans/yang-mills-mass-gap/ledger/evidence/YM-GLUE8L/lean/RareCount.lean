import RareCond
/-!
# YM-GLUE8L: counting the regions, and the price of many bad cells

* `packing`: a set of cells has a part with mutual distances at least 5 that is not much smaller.
* `tally R M n₀ x`: the number of pairs `(J, N)` with `J` in the family `R`, `|J| ≥ M`, `N ⊆ J`, `|N| ≥ |J| / n₀`, for which all cells of `N` are bad in `x`.
* `tally_mean`: under the law of the field the mean of the tally is at most `2 ^ (-M)`, if the family is not too large and bad cells are rare enough.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
open MeasureTheory Finset Function
open scoped ENNReal

namespace Rare

variable {V : Type} [Fintype V] [DecidableEq V] {D : Cells V} {X : V → Type} [∀ v, MeasurableSpace (X v)]

theorem mem_ball {v u : V} {r : ℕ} : u ∈ D.ball v r ↔ D.d v u ≤ r := by simp [Cells.ball]

theorem mem_shell {v u : V} {r : ℕ} : u ∈ D.shell v r ↔ D.d v u = r := by simp [Cells.shell]

theorem self_mem_ball (v : V) (r : ℕ) : v ∈ D.ball v r := mem_ball.2 (by rw [D.self]; exact Nat.zero_le r)

/-- A part with mutual distances at least 5 that is not much smaller. -/
theorem packing {b : ℕ} (hb : ∀ v, (D.ball v 4).card ≤ b) (N : Finset V) :
    ∃ N₀ ⊆ N, (∀ u ∈ N₀, ∀ v ∈ N₀, u ≠ v → 5 ≤ D.d u v) ∧ N.card ≤ b * N₀.card := by
  induction N using Finset.strongInduction with
  | H N ih =>
    rcases N.eq_empty_or_nonempty with rfl | ⟨v, hv⟩
    · exact ⟨∅, subset_rfl, by simp, by simp⟩
    · have hs : N \ D.ball v 4 ⊂ N :=
        (Finset.ssubset_iff_of_subset sdiff_subset).2 ⟨v, hv, fun h => (mem_sdiff.1 h).2 (self_mem_ball v 4)⟩
      obtain ⟨N₁, h1, h2, h3⟩ := ih _ hs
      have hfar : ∀ u ∈ N₁, 5 ≤ D.d v u := fun u hu => by
        have := (mem_sdiff.1 (h1 hu)).2
        rw [mem_ball] at this
        omega
      have hv1 : v ∉ N₁ := fun h => by
        have := hfar v h
        rw [D.self] at this
        omega
      refine ⟨insert v N₁, insert_subset hv (h1.trans sdiff_subset), fun u hu w hw hne => ?_, ?_⟩
      · rcases mem_insert.1 hu with e1 | hu1
        · rcases mem_insert.1 hw with e2 | hw1
          · exact absurd (e1.trans e2.symm) hne
          · rw [e1]
            exact hfar w hw1
        · rcases mem_insert.1 hw with e2 | hw1
          · rw [e2, D.symm]
            exact hfar u hu1
          · exact h2 u hu1 w hw1 hne
      · rw [card_insert_of_notMem hv1, mul_add, mul_one]
        have := card_le_card_sdiff_add_card (s := N) (t := D.ball v 4)
        have := hb v
        omega

section Bad
variable {F : Field D X} {good : V → Finset V → Set (∀ v, X v)} {δ z : ℝ≥0∞}

/-- Whether a cell is bad is decided by the values at distance at most 2. -/
theorem Criterion.bad_of (hC : Criterion F good δ z) {Q : V} {x y : ∀ v, X v} (h : ∀ v ∈ D.ball Q 2, x v = y v) (hx : x ∈ bad D good Q) :
    y ∈ bad D good Q := by
  obtain ⟨K, hQ, hK, hx⟩ := hx
  exact ⟨K, hQ, hK, fun hy => hx (hC.loc Q K y x (fun v hv _ => (h v hv).symm) hy)⟩

theorem Criterion.bad_meas (hC : Criterion F good δ z) (Q : V) : MeasurableSet (bad D good Q) := by
  have e : bad D good Q = ⋃ K : Finset V, {x | Q ∈ K ∧ K ⊆ D.ball Q 1 ∧ x ∉ good Q K} := by
    ext x
    simp [bad]
  rw [e]
  refine MeasurableSet.iUnion fun K => ?_
  by_cases h : Q ∈ K ∧ K ⊆ D.ball Q 1
  · have e : {x | Q ∈ K ∧ K ⊆ D.ball Q 1 ∧ x ∉ good Q K} = (good Q K)ᶜ := by
      ext x
      simp [h.1, h.2]
    rw [e]
    exact (hC.meas Q K).compl
  · have e : {x | Q ∈ K ∧ K ⊆ D.ball Q 1 ∧ x ∉ good Q K} = ∅ := by
      ext x
      simp only [Set.mem_setOf_eq, Set.mem_empty_iff_false, iff_false]
      exact fun h' => h ⟨h'.1, h'.2.1⟩
    rw [e]
    exact MeasurableSet.empty

/-- All cells of `N` are bad. -/
def badAll (D : Cells V) (good : V → Finset V → Set (∀ v, X v)) (N : Finset V) : Set (∀ v, X v) := {x | ∀ Q ∈ N, x ∈ bad D good Q}

theorem Criterion.badAll_meas (hC : Criterion F good δ z) (N : Finset V) : MeasurableSet (badAll D good N) := by
  have e : badAll D good N = ⋂ Q ∈ N, bad D good Q := by
    ext x
    simp [badAll]
  rw [e]
  exact Finset.measurableSet_biInter N fun Q _ => hC.bad_meas Q

/-- The number of pairs `(J, N)`: a large member `J` of the family and a part `N` of it with at least `|J| / n₀` cells, all of them bad. -/
def tally (D : Cells V) (good : V → Finset V → Set (∀ v, X v)) (R : Finset (Finset V)) (M n₀ : ℕ) (x : ∀ v, X v) : ℝ≥0∞ :=
  ∑ J ∈ R.filter fun J => M ≤ J.card, ∑ N ∈ J.powerset.filter fun N => J.card ≤ n₀ * N.card, (badAll D good N).indicator 1 x

theorem Criterion.tally_meas (hC : Criterion F good δ z) (R : Finset (Finset V)) (M n₀ : ℕ) : Measurable (tally D good R M n₀) := by
  unfold tally
  exact Finset.measurable_fun_sum _ fun J _ => Finset.measurable_fun_sum _ fun N _ => measurable_one.indicator (hC.badAll_meas N)

theorem tally_mono {R R' : Finset (Finset V)} (h : R ⊆ R') (M n₀ : ℕ) (x : ∀ v, X v) : tally D good R M n₀ x ≤ tally D good R' M n₀ x :=
  Finset.sum_le_sum_of_subset (filter_subset_filter _ h)

theorem one_le_tally {R : Finset (Finset V)} {M n₀ : ℕ} {J N : Finset V} (hJ : J ∈ R) (hM : M ≤ J.card) (hN : N ⊆ J) (hn : J.card ≤ n₀ * N.card)
    {x : ∀ v, X v} (hx : x ∈ badAll D good N) : 1 ≤ tally D good R M n₀ x := by
  have h1 : (badAll D good N).indicator (1 : (∀ v, X v) → ℝ≥0∞) x = 1 := by rw [Set.indicator_of_mem hx, Pi.one_apply]
  have hJ' : J ∈ R.filter fun J => M ≤ J.card := mem_filter.2 ⟨hJ, hM⟩
  have h2 : (badAll D good N).indicator (1 : (∀ v, X v) → ℝ≥0∞) x
      ≤ ∑ N ∈ J.powerset.filter fun N => J.card ≤ n₀ * N.card, (badAll D good N).indicator (1 : (∀ v, X v) → ℝ≥0∞) x :=
    Finset.single_le_sum (f := fun N => (badAll D good N).indicator (1 : (∀ v, X v) → ℝ≥0∞) x) (fun _ _ => zero_le)
      (mem_filter.2 ⟨mem_powerset.2 hN, hn⟩)
  rw [← h1]
  refine h2.trans ?_
  exact Finset.single_le_sum
    (f := fun J => ∑ N ∈ J.powerset.filter fun N => J.card ≤ n₀ * N.card, (badAll D good N).indicator (1 : (∀ v, X v) → ℝ≥0∞) x)
    (fun _ _ => zero_le) hJ'

/-- **The mean of the tally.** -/
theorem Criterion.tally_mean {y : ℝ} (hy0 : 0 ≤ y) (hy1 : y ≤ 1) {b n₀ M : ℕ} (hC : Criterion F good δ (ENNReal.ofReal ((y / 4) ^ (n₀ * b))))
    (hb : ∀ v, (D.ball v 4).card ≤ b) {R : Finset (Finset V)} (hR : ∑ J ∈ R, y ^ J.card ≤ 1) :
    ∫⁻ x, tally D good R M n₀ x ∂F.law ≤ ENNReal.ofReal ((1 / 2) ^ M) := by
  have h4 : 0 ≤ y / 4 := by positivity
  have h41 : y / 4 ≤ 1 := by linarith
  -- one pair
  have one : ∀ J N : Finset V, J.card ≤ n₀ * N.card → F.law (badAll D good N) ≤ ENNReal.ofReal ((y / 4) ^ J.card) := by
    intro J N hn
    obtain ⟨N₀, hs, hsep, hcard⟩ := packing hb N
    calc F.law (badAll D good N) ≤ F.law {x | ∀ Q ∈ N₀, x ∈ bad D good Q} := measure_mono fun x hx Q hQ => hx Q (hs hQ)
      _ ≤ ENNReal.ofReal ((y / 4) ^ (n₀ * b)) ^ N₀.card := hC.rare N₀ hsep
      _ = ENNReal.ofReal ((y / 4) ^ (n₀ * b * N₀.card)) := by rw [← ENNReal.ofReal_pow (pow_nonneg h4 _), ← pow_mul]
      _ ≤ ENNReal.ofReal ((y / 4) ^ J.card) := by
          refine ENNReal.ofReal_le_ofReal (pow_le_pow_of_le_one h4 h41 (hn.trans ?_))
          rw [mul_assoc]
          exact Nat.mul_le_mul_left _ hcard
  -- one region
  have region : ∀ J : Finset V, M ≤ J.card →
      ∑ N ∈ J.powerset.filter (fun N => J.card ≤ n₀ * N.card), F.law (badAll D good N) ≤ ENNReal.ofReal ((1 / 2) ^ M * y ^ J.card) := by
    intro J hM
    calc ∑ N ∈ J.powerset.filter (fun N => J.card ≤ n₀ * N.card), F.law (badAll D good N)
        ≤ ∑ N ∈ J.powerset.filter (fun N => J.card ≤ n₀ * N.card), ENNReal.ofReal ((y / 4) ^ J.card) :=
          Finset.sum_le_sum fun N hN => one J N (mem_filter.1 hN).2
      _ ≤ ∑ N ∈ J.powerset, ENNReal.ofReal ((y / 4) ^ J.card) := Finset.sum_le_sum_of_subset (filter_subset _ _)
      _ = ENNReal.ofReal (2 ^ J.card * (y / 4) ^ J.card) := by
          rw [Finset.sum_const, card_powerset, nsmul_eq_mul, ENNReal.ofReal_mul (by positivity)]
          congr 1
          rw [ENNReal.ofReal_pow (by norm_num)]
          norm_num
      _ ≤ ENNReal.ofReal ((1 / 2) ^ M * y ^ J.card) := by
          refine ENNReal.ofReal_le_ofReal ?_
          have e : (2 : ℝ) ^ J.card * (y / 4) ^ J.card = (1 / 2) ^ J.card * y ^ J.card := by
            rw [← mul_pow, ← mul_pow]
            congr 1
            ring
          rw [e]
          exact mul_le_mul_of_nonneg_right (pow_le_pow_of_le_one (by norm_num) (by norm_num) hM) (pow_nonneg hy0 _)
  unfold tally
  rw [lintegral_finsetSum _ fun J _ => Finset.measurable_fun_sum _ fun N _ => measurable_one.indicator (hC.badAll_meas N)]
  calc ∑ J ∈ R.filter (fun J => M ≤ J.card), ∫⁻ x, ∑ N ∈ J.powerset.filter (fun N => J.card ≤ n₀ * N.card), (badAll D good N).indicator 1 x ∂F.law
      ≤ ∑ J ∈ R.filter (fun J => M ≤ J.card), ENNReal.ofReal ((1 / 2) ^ M * y ^ J.card) := by
        refine Finset.sum_le_sum fun J hJ => ?_
        rw [lintegral_finsetSum _ fun N _ => measurable_one.indicator (hC.badAll_meas N)]
        simp only [lintegral_indicator_one (hC.badAll_meas _)]
        exact region J (mem_filter.1 hJ).2
    _ ≤ ∑ J ∈ R, ENNReal.ofReal ((1 / 2) ^ M * y ^ J.card) := Finset.sum_le_sum_of_subset (filter_subset _ _)
    _ = ENNReal.ofReal (∑ J ∈ R, (1 / 2) ^ M * y ^ J.card) := (ENNReal.ofReal_sum_of_nonneg fun J _ => by positivity).symm
    _ ≤ ENNReal.ofReal ((1 / 2) ^ M) := by
        refine ENNReal.ofReal_le_ofReal ?_
        rw [← Finset.mul_sum]
        exact mul_le_of_le_one_right (by positivity) hR

end Bad

/-! ### The weight of the family of regions -/

/-- The weight of the family after one step: the three continuations. -/
theorem weight_step {S S0 S1 S2 w p : ℝ} {m m1 m2 i i1 i2 : ℕ} (hw : 1 ≤ w) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (hwp : 1 + 2 * p ≤ w)
    (h : S ≤ S0 + S1 + S2) (n2 : 0 ≤ S2) (hm1 : m1 = m + 1) (hm2 : m + 1 ≤ m2) (hi1 : i1 = i + 1) (hi2 : i + 1 ≤ i2)
    (h0 : S0 * w ^ m1 ≤ p ^ i) (h1 : S1 * w ^ m1 ≤ p ^ i1) (h2 : S2 * w ^ m2 ≤ p ^ i2) : S * w ^ m ≤ p ^ i := by
  subst hm1 hi1
  have hw0 : 0 < w := by linarith
  have h2' : S2 * w ^ (m + 1) ≤ p ^ (i + 1) :=
    (mul_le_mul_of_nonneg_left (pow_le_pow_right₀ hw hm2) n2).trans (h2.trans (pow_le_pow_of_le_one hp0 hp1 hi2))
  have key : S * w ^ m * w ≤ p ^ i * w :=
    calc S * w ^ m * w = S * w ^ (m + 1) := by ring
      _ ≤ (S0 + S1 + S2) * w ^ (m + 1) := mul_le_mul_of_nonneg_right h (by positivity)
      _ = S0 * w ^ (m + 1) + S1 * w ^ (m + 1) + S2 * w ^ (m + 1) := by ring
      _ ≤ p ^ i + p ^ (i + 1) + p ^ (i + 1) := add_le_add (add_le_add h0 h1) h2'
      _ = p ^ i * (1 + 2 * p) := by ring
      _ ≤ p ^ i * w := mul_le_mul_of_nonneg_left hwp (by positivity)
  exact le_of_mul_le_mul_right key hw0

/-- The weight of a single region, if every cell off `Λ` is near it. -/
theorem weight_end {y w p : ℝ} {b m i : ℕ} (hy : 0 ≤ y) (hw : 1 ≤ w) (hyw : y * w ^ b ≤ p) (hm : m ≤ i * b) : y ^ i * w ^ m ≤ p ^ i :=
  calc y ^ i * w ^ m ≤ y ^ i * w ^ (i * b) := mul_le_mul_of_nonneg_left (pow_le_pow_right₀ hw hm) (by positivity)
    _ = (y * w ^ b) ^ i := by rw [mul_pow, ← pow_mul, mul_comm b i]
    _ ≤ p ^ i := pow_le_pow_left₀ (by positivity) hyw i

end Rare
