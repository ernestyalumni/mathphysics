import JointPage
import LimitFinal
import FirstLevel
import Spectra
/-!
# YM-R110ye: from every lattice to the limit

**`joint_limit`**: for every sequence of lattices with the properties `OnLattice` and with string tensions between two positive numbers (in units
of `1 / l²`) there is a subsequence with the properties `InTheLimit`.  The numbers `σ l²` and the energies of the flux on the circles
`j = 6, 7, …` are bounded, so they converge along one subsequence; `limit_of_boxes` (YM-R110xo) gives a further subsequence for the spectra.
The bound `|l ΔE - σ l² j| ≤ (11/8) exp (-j) / j` is closed.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology MeasureTheory

theorem joint_limit {a b u₀ S₀ : ℝ} {l : ℕ → ℕ} {β σ : ℕ → ℝ} {μ : ℕ → Measure ZField} (hl : ∀ N, l N ≠ 0) (hβ : ∀ N, 0 ≤ β N)
    (h : ∀ N, OnLattice a b (l N) (β N) (σ N) (μ N)) (hu : ∀ N, σ N * (l N : ℝ) ^ 2 ≤ u₀)
    (hs : ∃ s₀ : ℝ, 0 < s₀ ∧ ∀ N, s₀ ≤ σ N * (l N : ℝ) ^ 2) (hm : ∃ m : ℕ, ∀ N, m ≤ N → S₀ ≤ σ N * (l N : ℝ) ^ 2) :
    ∃ (φ : ℕ → ℕ) (s : ℝ) (e : ℕ → ℝ), StrictMono φ ∧ S₀ ≤ s ∧ s ≤ u₀ ∧
      InTheLimit a b (fun n => l (φ n)) (fun n => β (φ n)) (fun n => σ (φ n)) s e := by
  obtain ⟨s, hs, hsl⟩ := hs
  obtain ⟨m, hm⟩ := hm
  have hTB := fun N => (h N).flux
  have l1 : ∀ N, (0:ℝ) < l N := fun N => by exact_mod_cast Nat.pos_of_ne_zero (hl N)
  have hj : ∀ n i : ℕ, 6 * l n ≤ (i + 6) * l n := fun n i => Nat.mul_le_mul_right _ (by omega)
  have R0 := fun n i : ℕ => (hTB n ((i + 6) * l n) (hj n i)).1 1 (Or.inl rfl)
  have R1 := fun n i : ℕ => (hTB n ((i + 6) * l n) (hj n i)).1 (-1) (Or.inr rfl)
  choose I0 A0 T0 r0 using R0
  choose I1 A1 T1 r1 using R1
  obtain ⟨E, hE⟩ : ∃ E : ℕ → ℕ → ℝ, ∀ n i, E n i = (l n : ℝ) * Real.log (A0 n i (T0 n i) / A1 n i (T1 n i)) := ⟨_, fun _ _ => rfl⟩
  obtain ⟨S, hS⟩ : ∃ S : ℕ → ℝ, ∀ n, S n = σ n * (l n : ℝ) ^ 2 := ⟨_, fun _ => rfl⟩
  -- the bound in units of the short side
  have near : ∀ n i : ℕ, |E n i - S n * ((i + 6 : ℕ) : ℝ)| ≤ 11 / 8 * Real.exp (-((i + 6 : ℕ) : ℝ)) / ((i + 6 : ℕ) : ℝ) := by
    intro n i
    have h1 := (hTB n ((i + 6) * l n) (hj n i)).2 _ _ _ _ _ _ (r0 n i) (r1 n i)
    obtain ⟨L, hL⟩ : ∃ L : ℝ, L = (l n : ℝ) := ⟨_, rfl⟩
    have L0 : 0 < L := by rw [hL]; exact l1 _
    obtain ⟨u, hu⟩ : ∃ u : ℝ, u = ((i + 6 : ℕ) : ℝ) := ⟨_, rfl⟩
    have u0 : 0 < u := by rw [hu]; exact_mod_cast (by omega : 0 < i + 6)
    rw [Nat.cast_mul, ← hL, ← hu, mul_div_assoc u L L, div_self L0.ne', mul_one] at h1
    rw [hE, hS, ← hL, ← hu]
    have h2 := mul_le_mul_of_nonneg_left h1 L0.le
    have e2 : L * |Real.log (A0 n i (T0 n i) / A1 n i (T1 n i)) - σ n * (u * L)| =
        |L * Real.log (A0 n i (T0 n i) / A1 n i (T1 n i)) - σ n * L ^ 2 * u| := by
      rw [show L * Real.log (A0 n i (T0 n i) / A1 n i (T1 n i)) - σ n * L ^ 2 * u =
        L * (Real.log (A0 n i (T0 n i) / A1 n i (T1 n i)) - σ n * (u * L)) by ring, abs_mul, abs_of_pos L0]
    have e3 : L * (11 / 8 * Real.exp (-u) / (u * L)) = 11 / 8 * Real.exp (-u) / u := by field_simp
    rw [e2, e3] at h2
    exact h2
  have Sb : ∀ n, S n ∈ Set.Icc s u₀ := fun n => by rw [hS]; exact ⟨hsl n, hu n⟩
  have Slow : ∀ n, m ≤ n → S₀ ≤ S n := fun n hn => by rw [hS]; exact hm n hn
  have Eb : ∀ n i : ℕ, E n i ∈ Set.Icc (-2 : ℝ) (u₀ * ((i + 6 : ℕ) : ℝ) + 2) := by
    intro n i
    have u1 : (1:ℝ) ≤ ((i + 6 : ℕ) : ℝ) := by exact_mod_cast (by omega : 1 ≤ i + 6)
    have h1 := near n i
    have h2 : 11 / 8 * Real.exp (-((i + 6 : ℕ) : ℝ)) / ((i + 6 : ℕ) : ℝ) ≤ 2 := by
      have h3 : Real.exp (-((i + 6 : ℕ) : ℝ)) ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
      rw [div_le_iff₀ (by linarith)]
      linarith
    have h4 := abs_le.1 (h1.trans h2)
    have h5 : 0 ≤ S n * ((i + 6 : ℕ) : ℝ) := mul_nonneg (hs.le.trans (Sb n).1) (by linarith)
    have h6 : S n * ((i + 6 : ℕ) : ℝ) ≤ u₀ * ((i + 6 : ℕ) : ℝ) := mul_le_mul_of_nonneg_right (Sb n).2 (by linarith)
    exact ⟨by linarith [h4.1], by linarith [h4.2]⟩
  -- one subsequence for the string tension and for the energies on all circles
  have hK : IsCompact (Set.Icc s u₀ ×ˢ Set.pi Set.univ fun i : ℕ => Set.Icc (-2 : ℝ) (u₀ * ((i + 6 : ℕ) : ℝ) + 2)) :=
    isCompact_Icc.prod (isCompact_univ_pi fun _ => isCompact_Icc)
  obtain ⟨⟨s', e'⟩, hmem, ψ, hψ, hlim⟩ := hK.tendsto_subseq (x := fun n => (S n, E n)) fun n => ⟨Sb n, fun i _ => Eb n i⟩
  have lS : Tendsto (fun n => S (ψ n)) atTop (𝓝 s') := (continuous_fst.tendsto (s', e')).comp hlim
  have lE : ∀ i, Tendsto (fun n => E (ψ n) i) atTop (𝓝 (e' i)) := fun i =>
    (((continuous_apply i).comp continuous_snd).tendsto (s', e')).comp hlim
  -- a further subsequence for the spectra
  obtain ⟨χ, hχ, hspec⟩ := limit_of_boxes (l := fun n => l (ψ n)) (β := fun n => β (ψ n)) sortedExists (fun n => hl _) (fun n => hβ _)
    fun n => (h _).box
  refine ⟨fun n => ψ (χ n), s', fun j => e' (j - 6), fun x y h => hψ (hχ h),
    ge_of_tendsto lS ((hψ.tendsto_atTop.eventually_ge_atTop m).mono fun n hn => Slow (ψ n) hn), hmem.1.2, hspec, ?_, ?_, ?_, ?_⟩
  · intro ε hε j hcj r hr
    have hex := fun n => ((h (ψ (χ n))).mass j (by omega) ε hε).1
    choose ι lam top hread using hex
    have hm := fun n => ((h (ψ (χ n))).mass j (by omega) ε hε).2 (ι n) (lam n) (top n) (hread n)
    exact first_level (fun n => hl _) hr hread (fun n => (hm n).1) fun n => (hm n).2
  · refine (lS.comp hχ.tendsto_atTop).congr fun n => ?_
    exact hS _
  · intro j hj6
    obtain ⟨i, rfl⟩ : ∃ i, j = i + 6 := ⟨j - 6, by omega⟩
    change FluxLimit (fun n => l (ψ (χ n))) (fun n => β (ψ (χ n))) (i + 6) (e' (i + 6 - 6))
    rw [Nat.add_sub_cancel]
    refine fun ι₀ ι₁ a₀ t₀ a₁ t₁ h0 h1 => ((lE i).comp hχ.tendsto_atTop).congr fun n => ?_
    have u0 := ((reads_iff _ _ _ _).1 (r0 (ψ (χ n)) i)).top_unique ((reads_iff _ _ _ _).1 (h0 n))
    have u1 := ((reads_iff _ _ _ _).1 (r1 (ψ (χ n)) i)).top_unique ((reads_iff _ _ _ _).1 (h1 n))
    change E (ψ (χ n)) i = _
    rw [hE, u0, u1]
  · intro j hj6
    obtain ⟨i, rfl⟩ : ∃ i, j = i + 6 := ⟨j - 6, by omega⟩
    rw [Nat.add_sub_cancel]
    have h1 := ((lE i).sub (lS.mul_const ((i + 6 : ℕ) : ℝ))).abs
    exact le_of_tendsto' h1 fun n => near (ψ n) i

end OnePage
#print axioms OnePage.joint_limit
