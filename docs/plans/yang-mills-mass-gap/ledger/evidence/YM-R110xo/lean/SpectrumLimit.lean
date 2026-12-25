import Mathlib.Analysis.PSeries
import Mathlib.Analysis.Normed.Group.Tannery
import Mathlib.Analysis.SpecialFunctions.Pow.Continuity
import Mathlib.Topology.Sequences
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Tactic
/-!
# YM-R110x, the limit of the spectrum: compactness for nonincreasing sequences

* `common_subseq`: countably many sequences of sequences in `[0, 1]` converge along one common subsequence, term by term.
* `sums_converge`: if nonincreasing sequences `r N` in `[0, 1]` converge term by term to `ρ` and the sums `∑ r N k ^ s` have a common
  bound, then `∑ r N k ^ τ N → ∑ ρ k ^ t` whenever the real exponents `τ N` tend to some `t > s`.

The second statement is dominated convergence: `r N k ^ s ≤ C / (k + 1)`, because the sequence does not increase.  At `t = s` it is
false in general.  Mathlib only.
-/
set_option autoImplicit false
namespace YMR110x
open Filter Topology

/-- One subsequence for countably many sequences of sequences. -/
theorem common_subseq {ι : Type*} [Countable ι] (r : ℕ → ι → ℕ → ℝ) (h0 : ∀ N i k, 0 ≤ r N i k) (h1 : ∀ N i k, r N i k ≤ 1) :
    ∃ φ : ℕ → ℕ, StrictMono φ ∧ ∃ ρ : ι → ℕ → ℝ, ∀ i k, Tendsto (fun n => r (φ n) i k) atTop (𝓝 (ρ i k)) := by
  let x : ℕ → (ι × ℕ → Set.Icc (0:ℝ) 1) := fun N p => ⟨r N p.1 p.2, h0 N p.1 p.2, h1 N p.1 p.2⟩
  obtain ⟨a, φ, hφ, ha⟩ := CompactSpace.tendsto_subseq x
  refine ⟨φ, hφ, fun i k => (a (i, k) : ℝ), fun i k => ?_⟩
  have h := (tendsto_pi_nhds.1 ha) (i, k)
  exact (continuous_subtype_val.tendsto _).comp h

/-- The k-th term of a nonincreasing summable sequence is at most the sum divided by `k + 1`. -/
theorem term_le_div {f : ℕ → ℝ} (h0 : ∀ k, 0 ≤ f k) (ha : Antitone f) (hs : Summable f) (k : ℕ) :
    f k ≤ (∑' i, f i) / ((k:ℝ) + 1) := by
  have hk : (0:ℝ) < (k:ℝ) + 1 := by positivity
  rw [le_div_iff₀ hk]
  have h1 : ∑ _i ∈ Finset.range (k+1), f k ≤ ∑ i ∈ Finset.range (k+1), f i :=
    Finset.sum_le_sum fun i hi => ha (Nat.lt_succ_iff.1 (Finset.mem_range.1 hi))
  rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul] at h1
  have h2 := hs.sum_le_tsum (Finset.range (k+1)) fun i _ => h0 i
  push_cast at h1
  linarith

theorem tail_bound {r : ℕ → ℝ} (h0 : ∀ k, 0 ≤ r k) (ha : Antitone r) {s C : ℝ} (hs : 0 < s)
    (hsum : Summable fun k => r k ^ s) (hC : ∑' k, r k ^ s ≤ C) {t : ℝ} (ht : 0 ≤ t) (k : ℕ) :
    r k ^ t ≤ (C / ((k:ℝ) + 1)) ^ (t / s) := by
  have hk : (0:ℝ) < (k:ℝ) + 1 := by positivity
  have h2 : r k ^ s ≤ C / ((k:ℝ) + 1) :=
    (term_le_div (f := fun k => r k ^ s) (fun k => Real.rpow_nonneg (h0 k) s)
      (fun i j hij => Real.rpow_le_rpow (h0 j) (ha hij) hs.le) hsum k).trans (div_le_div_of_nonneg_right hC hk.le)
  have e : s * (t / s) = t := by field_simp
  calc r k ^ t = (r k ^ s) ^ (t / s) := by rw [← Real.rpow_mul (h0 k), e]
    _ ≤ (C / ((k:ℝ) + 1)) ^ (t / s) := Real.rpow_le_rpow (Real.rpow_nonneg (h0 k) s) h2 (div_nonneg ht hs.le)

theorem summable_tail {C : ℝ} (hC : 0 ≤ C) {a : ℝ} (ha : 1 < a) : Summable fun k : ℕ => (C / ((k:ℝ) + 1)) ^ a := by
  have h : Summable fun n : ℕ => 1 / (n:ℝ) ^ a := Real.summable_one_div_nat_rpow.2 ha
  have h2 := ((summable_nat_add_iff 1).2 h).mul_left (C ^ a)
  refine h2.congr fun k => ?_
  have hk : (0:ℝ) ≤ (k:ℝ) + 1 := by positivity
  rw [Real.div_rpow hC hk]
  push_cast
  ring

/-- **Convergence of the sums** at every exponent above one at which they are bounded. -/
theorem sums_converge {r : ℕ → ℕ → ℝ} {ρ : ℕ → ℝ} (h0 : ∀ N k, 0 ≤ r N k) (h1 : ∀ N k, r N k ≤ 1) (ha : ∀ N, Antitone (r N))
    {s C : ℝ} (hs : 0 < s) (hsum : ∀ N, Summable fun k => r N k ^ s) (hC : ∀ N, ∑' k, r N k ^ s ≤ C)
    (hlim : ∀ k, Tendsto (fun N => r N k) atTop (𝓝 (ρ k))) {t : ℝ} (ht : s < t) {τ : ℕ → ℝ} (hτ : Tendsto τ atTop (𝓝 t)) :
    (Summable fun k => ρ k ^ t) ∧ Tendsto (fun N => ∑' k, r N k ^ τ N) atTop (𝓝 (∑' k, ρ k ^ t)) := by
  have hC0 : 0 ≤ C := (tsum_nonneg fun k => Real.rpow_nonneg (h0 0 k) s).trans (hC 0)
  obtain ⟨t', ht'⟩ : ∃ t' : ℝ, t' = (s + t) / 2 := ⟨_, rfl⟩
  have hst : s < t' := by rw [ht']; linarith
  have htt : t' < t := by rw [ht']; linarith
  have ht0 : 0 < t := hs.trans ht
  have hρ0 : ∀ k, 0 ≤ ρ k := fun k => ge_of_tendsto' (hlim k) fun N => h0 N k
  have hbd : Summable fun k : ℕ => (C / ((k:ℝ) + 1)) ^ (t' / s) := summable_tail hC0 ((one_lt_div hs).2 hst)
  have hpt : ∀ k, Tendsto (fun N => r N k ^ τ N) atTop (𝓝 (ρ k ^ t)) := fun k => (hlim k).rpow hτ (Or.inr ht0)
  have hev : ∀ᶠ N in atTop, t' < τ N := hτ.eventually_const_lt htt
  have hle : ∀ᶠ N in atTop, ∀ k, ‖r N k ^ τ N‖ ≤ (C / ((k:ℝ) + 1)) ^ (t' / s) := by
    filter_upwards [hev] with N hN k
    rw [Real.norm_of_nonneg (Real.rpow_nonneg (h0 N k) _)]
    exact (Real.rpow_le_rpow_of_exponent_ge' (h0 N k) (h1 N k) (hs.trans hst).le hN.le).trans
      (tail_bound (h0 N) (ha N) hs (hsum N) (hC N) (hs.trans hst).le k)
  refine ⟨Summable.of_nonneg_of_le (fun k => Real.rpow_nonneg (hρ0 k) t) (fun k => ?_) hbd,
    tendsto_tsum_of_dominated_convergence hbd hpt hle⟩
  refine le_of_tendsto (hpt k) ?_
  filter_upwards [hle] with N hN
  exact (Real.le_norm_self _).trans (hN k)

end YMR110x
#print axioms YMR110x.common_subseq
#print axioms YMR110x.sums_converge
