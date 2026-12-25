import Mathlib
import Criterion
/-!
# YM-R110xu: the excited eigenvalues in decreasing order (lemma R of the plan YM-R110xj)

`Spectrum lam top` (`Criterion.lean`) is a family of eigenvalues over any index type.  For limits one needs a list over `ℕ`.

* `Listed a ρ e`: `ρ : ℕ → ℝ` is the list of the numbers `a s`, in decreasing order, each as often as it occurs, with zeros at the
  end if there are only finitely many; `e s` is the place of `a s` in the list;
* `listed_ex`: such a list exists if all `a s` are positive and only finitely many of them are at least `r`, for every `r > 0`;
* **`rearrange`**: for a `Spectrum` there is such a list `ρ` of the ratios `lam j / lam top`, `j ≠ top`.  For every function `f`
  with `f 0 = 0` the sum of `f (ρ k)` over `k` is the sum of `f (lam j / lam top)` over `j ≠ top`: one of them exists if and only if
  the other one does;
* **`rearrange_pow`**: the same for the powers with a natural or a real exponent that is at least 2, in terms of `exc`;
* `card_mul_le`: `(k + 1) ρ_k ^ x ≤ ∑ ρ_i ^ x`, the bound that makes the tails small uniformly.

Real analysis only, Mathlib and `Criterion.lean`.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x

/-! ### A family of positive numbers in decreasing order -/

/-- `ρ` is the list of the numbers `a s` in decreasing order, and `e s` is the place of `a s` in it. -/
structure Listed {S : Type*} (a : S → ℝ) (ρ : ℕ → ℝ) (e : S → ℕ) : Prop where
  inj : Function.Injective e
  val : ∀ s, ρ (e s) = a s
  zero : ∀ k, k ∉ Set.range e → ρ k = 0
  anti : Antitone ρ

section Order
variable {S : Type*} (a : S → ℝ) (c : S → ℕ)

/-- `s` comes before `t`: its number is larger, or the numbers are equal and the numbering `c` decides. -/
def Before (s t : S) : Prop := a t < a s ∨ (a s = a t ∧ c s < c t)

theorem before_irrefl (s : S) : ¬Before a c s s := by
  rintro (h | ⟨-, h⟩)
  · exact lt_irrefl _ h
  · exact lt_irrefl _ h

theorem before_trans {s t u : S} (h : Before a c s t) (h' : Before a c t u) : Before a c s u := by
  rcases h with h1 | ⟨h1, h2⟩
  · rcases h' with k1 | ⟨k1, -⟩
    · exact Or.inl (k1.trans h1)
    · exact Or.inl (by rw [← k1]; exact h1)
  · rcases h' with k1 | ⟨k1, k2⟩
    · exact Or.inl (by rw [h1]; exact k1)
    · exact Or.inr ⟨h1.trans k1, h2.trans k2⟩

theorem before_total (hc : Function.Injective c) {s t : S} (h : s ≠ t) : Before a c s t ∨ Before a c t s := by
  rcases lt_trichotomy (a s) (a t) with h1 | h1 | h1
  · exact Or.inr (Or.inl h1)
  · rcases lt_trichotomy (c s) (c t) with h2 | h2 | h2
    · exact Or.inl (Or.inr ⟨h1, h2⟩)
    · exact absurd (hc h2) h
    · exact Or.inr (Or.inr ⟨h1.symm, h2⟩)
  · exact Or.inl (Or.inl h1)

theorem countable_of (h0 : ∀ s, 0 < a s) (hf : ∀ r : ℝ, 0 < r → {s | r ≤ a s}.Finite) : Countable S := by
  have h : (Set.univ : Set S) = ⋃ n : ℕ, {s | 1 / ((n : ℝ) + 1) ≤ a s} := by
    refine (Set.eq_univ_of_forall fun s => ?_).symm
    obtain ⟨n, hn⟩ := exists_nat_one_div_lt (h0 s)
    exact Set.mem_iUnion.2 ⟨n, hn.le⟩
  have h1 : (Set.univ : Set S).Countable := by
    rw [h]
    exact Set.countable_iUnion fun n => (hf _ (by positivity)).countable
  exact Set.countable_univ_iff.1 h1

/-- **The list exists.** -/
theorem listed_ex (h0 : ∀ s, 0 < a s) (hf : ∀ r : ℝ, 0 < r → {s | r ≤ a s}.Finite) :
    ∃ (ρ : ℕ → ℝ) (e : S → ℕ), Listed a ρ e := by
  classical
  haveI := countable_of a h0 hf
  obtain ⟨c, hc⟩ := exists_injective_nat S
  -- the finite set of the `s` that come before `t`
  have fin : ∀ t, {s | Before a c s t}.Finite := fun t => (hf (a t) (h0 t)).subset (by
    rintro s (h | ⟨h, -⟩)
    · exact h.le
    · exact h.ge)
  obtain ⟨A, memA⟩ : ∃ A : S → Finset S, ∀ s t, s ∈ A t ↔ Before a c s t :=
    ⟨fun t => (fin t).toFinset, fun s t => (fin t).mem_toFinset⟩
  obtain ⟨e, he⟩ : ∃ e : S → ℕ, ∀ t, e t = (A t).card := ⟨fun t => (A t).card, fun _ => rfl⟩
  have lt : ∀ s t, Before a c s t → e s < e t := by
    intro s t h
    rw [he, he]
    refine Finset.card_lt_card ((Finset.ssubset_iff_of_subset fun u hu => ?_).2
      ⟨s, (memA s t).2 h, fun h' => before_irrefl a c s ((memA s s).1 h')⟩)
    exact (memA u t).2 (before_trans a c ((memA u s).1 hu) h)
  have inj : Function.Injective e := by
    intro s t h
    by_contra hst
    rcases before_total a c hc hst with h1 | h1
    · exact (lt s t h1).ne h
    · exact (lt t s h1).ne h.symm
  -- the places before the place of `t` are all taken
  have img : ∀ t, (A t).image e = Finset.range (e t) := by
    intro t
    refine Finset.eq_of_subset_of_card_le (fun k hk => ?_) ?_
    · obtain ⟨s, hs, rfl⟩ := Finset.mem_image.1 hk
      exact Finset.mem_range.2 (lt s t ((memA s t).1 hs))
    · have h1 : ((A t).image e).card = (A t).card := Finset.card_image_of_injective (A t) inj
      have h2 : (Finset.range (e t)).card = e t := Finset.card_range (e t)
      have h3 := he t
      omega
  obtain ⟨ρ, val, zero⟩ : ∃ ρ : ℕ → ℝ, (∀ s, ρ (e s) = a s) ∧ ∀ k, k ∉ Set.range e → ρ k = 0 := by
    refine ⟨fun k => if h : ∃ s, e s = k then a h.choose else 0, fun s => ?_, fun k hk => ?_⟩
    · have h : ∃ s', e s' = e s := ⟨s, rfl⟩
      show (if h : ∃ s', e s' = e s then a h.choose else 0) = a s
      rw [dif_pos h, inj h.choose_spec]
    · show (if h : ∃ s, e s = k then a h.choose else 0) = 0
      exact dif_neg fun h => hk ⟨h.choose, h.choose_spec⟩
  refine ⟨ρ, e, inj, val, zero, ?_⟩
  intro k k' hk
  by_cases h' : k' ∈ Set.range e
  · obtain ⟨t, rfl⟩ := h'
    rcases hk.eq_or_lt with rfl | hlt
    · exact le_rfl
    · have h1 : k ∈ (A t).image e := by
        rw [img t]; exact Finset.mem_range.2 hlt
      obtain ⟨s, hs, rfl⟩ := Finset.mem_image.1 h1
      rw [val s, val t]
      rcases (memA s t).1 hs with h | ⟨h, -⟩
      · exact h.le
      · exact h.ge
  · rw [zero k' h']
    by_cases h : k ∈ Set.range e
    · obtain ⟨s, rfl⟩ := h
      rw [val s]; exact (h0 s).le
    · exact (zero k h).ge
end Order

section Use
variable {S : Type*} {a : S → ℝ} {ρ : ℕ → ℝ} {e : S → ℕ}

theorem Listed.cases (h : Listed a ρ e) (k : ℕ) : ρ k = 0 ∨ ∃ s, ρ k = a s := by
  by_cases hk : k ∈ Set.range e
  · obtain ⟨s, rfl⟩ := hk
    exact Or.inr ⟨s, h.val s⟩
  · exact Or.inl (h.zero k hk)

theorem Listed.le_zero (h : Listed a ρ e) (s : S) : a s ≤ ρ 0 := by
  rw [← h.val s]; exact h.anti (Nat.zero_le _)

/-- A sum over the list is the sum over the family. -/
theorem Listed.hasSum (h : Listed a ρ e) {f : ℝ → ℝ} (hf : f 0 = 0) {x : ℝ} :
    HasSum (fun k => f (ρ k)) x ↔ HasSum (fun s => f (a s)) x := by
  have h1 : (fun s => f (a s)) = (fun k => f (ρ k)) ∘ e := by
    funext s
    show f (a s) = f (ρ (e s))
    rw [h.val s]
  have h2 : ∀ k, k ∉ Set.range e → (fun k => f (ρ k)) k = 0 := by
    intro k hk
    show f (ρ k) = 0
    rw [h.zero k hk, hf]
  rw [h1]
  exact (Function.Injective.hasSum_iff h.inj h2).symm
end Use

/-! ### The spectrum -/
section Spec
variable {ι : Type*} {lam : ι → ℝ} {top : ι}

/-- The excited eigenvalues that are not 0. -/
abbrev Excited (lam : ι → ℝ) (top : ι) := {j : ι // j ≠ top ∧ lam j ≠ 0}

theorem excited_pos (h : Spectrum lam top) (s : Excited lam top) : 0 < lam s.1 / lam top :=
  div_pos (lt_of_le_of_ne (h.nonneg s.1) (Ne.symm s.2.2)) h.top_pos

/-- Only finitely many ratios are at least `r`. -/
theorem excited_finite (h : Spectrum lam top) (r : ℝ) (hr : 0 < r) : {s : Excited lam top | r ≤ lam s.1 / lam top}.Finite := by
  have h1 := (summable_ratio h (le_refl 2)).tendsto_cofinite_zero
  have h2 : ∀ᶠ j in Filter.cofinite, (lam j / lam top) ^ 2 < r ^ 2 := h1.eventually (gt_mem_nhds (by positivity))
  have h3 : {j | ¬(lam j / lam top) ^ 2 < r ^ 2}.Finite := Filter.eventually_cofinite.1 h2
  refine (Set.Finite.preimage (f := (Subtype.val : Excited lam top → ι)) Subtype.val_injective.injOn h3).subset ?_
  intro s hs
  exact not_lt.2 (pow_le_pow_left₀ hr.le hs 2)

open Classical in
/-- A sum over the excited eigenvalues that are not 0 is a sum over all `j ≠ top`. -/
theorem excited_sum (f : ℝ → ℝ) (hf : f 0 = 0) (x : ℝ) :
    HasSum (fun s : Excited lam top => f (lam s.1 / lam top)) x ↔
      HasSum (fun j => if j = top then 0 else f (lam j / lam top)) x := by
  have e1 : (fun s : Excited lam top => f (lam s.1 / lam top)) =
      (fun j => if j = top then 0 else f (lam j / lam top)) ∘ (Subtype.val : Excited lam top → ι) := by
    funext s
    exact (if_neg s.2.1).symm
  have e2 : ∀ j, j ∉ Set.range (Subtype.val : Excited lam top → ι) →
      (fun j => if j = top then 0 else f (lam j / lam top)) j = 0 := by
    intro j hj
    show (if j = top then 0 else f (lam j / lam top)) = 0
    by_cases h1 : j = top
    · exact if_pos h1
    · have h2 : lam j = 0 := by
        by_contra h3
        exact hj ⟨⟨j, h1, h3⟩, rfl⟩
      rw [if_neg h1, h2, zero_div, hf]
  rw [e1]
  exact Function.Injective.hasSum_iff Subtype.val_injective e2

open Classical in
/-- **Lemma R.**  The ratios `lam j / lam top`, `j ≠ top`, in decreasing order.  Sums of functions that vanish at 0 do not change.
A bound for all excited eigenvalues is a bound for the list, and the first number of the list bounds all excited eigenvalues. -/
theorem rearrange (h : Spectrum lam top) :
    ∃ ρ : ℕ → ℝ, Antitone ρ ∧ (∀ k, 0 ≤ ρ k) ∧ (∀ k, ρ k ≤ 1) ∧
      (∀ f : ℝ → ℝ, f 0 = 0 → ∀ x, HasSum (fun k => f (ρ k)) x ↔
        HasSum (fun j => if j = top then 0 else f (lam j / lam top)) x) ∧
      (∀ j, j ≠ top → lam j ≤ ρ 0 * lam top) ∧
      ∀ r, 0 ≤ r → (∀ j, j ≠ top → lam j ≤ r * lam top) → ∀ k, ρ k ≤ r := by
  obtain ⟨ρ, e, L⟩ := listed_ex (S := Excited lam top) (fun s => lam s.1 / lam top) (excited_pos h) (excited_finite h)
  have nonneg : ∀ k, 0 ≤ ρ k := by
    intro k
    rcases L.cases k with h1 | ⟨s, h1⟩
    · exact h1.ge
    · rw [h1]; exact (excited_pos h s).le
  have bound : ∀ r, 0 ≤ r → (∀ j, j ≠ top → lam j ≤ r * lam top) → ∀ k, ρ k ≤ r := by
    intro r hr H k
    rcases L.cases k with h1 | ⟨s, h1⟩
    · rw [h1]; exact hr
    · rw [h1]; exact (div_le_iff₀ h.top_pos).2 (H s.1 s.2.1)
  refine ⟨ρ, L.anti, nonneg, bound 1 zero_le_one fun j _ => by rw [one_mul]; exact h.le_top j,
    fun f hf x => (L.hasSum hf).trans (excited_sum f hf x), fun j hj => ?_, bound⟩
  by_cases h1 : lam j = 0
  · rw [h1]; exact mul_nonneg (nonneg 0) h.top_pos.le
  · exact (div_le_iff₀ h.top_pos).1 (L.le_zero ⟨j, hj, h1⟩)

theorem rpow_le_sq {u t : ℝ} (h0 : 0 ≤ u) (h1 : u ≤ 1) (ht : 2 ≤ t) : u ^ t ≤ u ^ 2 := by
  rw [← Real.rpow_two u]
  exact Real.rpow_le_rpow_of_exponent_ge' h0 h1 zero_le_two ht

open Classical in
/-- **Lemma R for powers.**  For every natural exponent `x ≥ 2` the trace without the largest eigenvalue is the sum of the powers of
the list, and the same for every real exponent `t ≥ 2`. -/
theorem rearrange_pow (h : Spectrum lam top) :
    ∃ ρ : ℕ → ℝ, Antitone ρ ∧ (∀ k, 0 ≤ ρ k) ∧ (∀ k, ρ k ≤ 1) ∧
      (∀ x : ℕ, 2 ≤ x → HasSum (fun k => ρ k ^ x) (exc lam top x)) ∧
      (∀ t : ℝ, 2 ≤ t → HasSum (fun k => ρ k ^ t) (∑' j, if j = top then 0 else (lam j / lam top) ^ t)) ∧
      (∀ j, j ≠ top → lam j ≤ ρ 0 * lam top) ∧
      ∀ r, 0 ≤ r → (∀ j, j ≠ top → lam j ≤ r * lam top) → ∀ k, ρ k ≤ r := by
  obtain ⟨ρ, h1, h2, h3, H, h4, h5⟩ := rearrange h
  refine ⟨ρ, h1, h2, h3, fun x hx => ?_, fun t ht => ?_, h4, h5⟩
  · exact (H (fun s => s ^ x) (zero_pow (by omega)) (exc lam top x)).2 (summable_exc h hx).hasSum
  · have ht0 : t ≠ 0 := by linarith
    have s0 : Summable fun j => if j = top then 0 else (lam j / lam top) ^ t := by
      refine Summable.of_nonneg_of_le (fun j => ?_) (fun j => ?_) (summable_exc h (le_refl 2))
      · split_ifs
        · exact le_rfl
        · exact Real.rpow_nonneg (ratio_nonneg h j) t
      · split_ifs
        · exact le_rfl
        · exact rpow_le_sq (ratio_nonneg h j) (ratio_le_one h j) ht
    exact (H (fun s => s ^ t) (Real.zero_rpow ht0) _).2 s0.hasSum
end Spec

/-! ### The tails -/

/-- In a decreasing list the number at the place `k` is at most the mean of the first `k + 1` numbers. -/
theorem card_mul_le {ρ : ℕ → ℝ} (ha : Antitone ρ) (h0 : ∀ k, 0 ≤ ρ k) {x : ℕ} (hs : Summable fun k => ρ k ^ x) (k : ℕ) :
    ((k : ℝ) + 1) * ρ k ^ x ≤ ∑' i, ρ i ^ x := by
  have h1 : ∑ i ∈ Finset.range (k + 1), ρ i ^ x ≤ ∑' i, ρ i ^ x :=
    hs.sum_le_tsum _ fun i _ => pow_nonneg (h0 i) x
  have h2 : ∑ _i ∈ Finset.range (k + 1), ρ k ^ x ≤ ∑ i ∈ Finset.range (k + 1), ρ i ^ x := by
    refine Finset.sum_le_sum fun i hi => pow_le_pow_left₀ (h0 k) (ha ?_) x
    have := Finset.mem_range.1 hi
    omega
  have h3 : ∑ _i ∈ Finset.range (k + 1), ρ k ^ x = ((k : ℝ) + 1) * ρ k ^ x := by
    rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
    push_cast; ring
  linarith
end YMR110x
#print axioms YMR110x.listed_ex
#print axioms YMR110x.rearrange
#print axioms YMR110x.rearrange_pow
#print axioms YMR110x.card_mul_le
