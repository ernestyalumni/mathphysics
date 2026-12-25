import InfiniteMain
import Spectra
import Tight
import SpectrumLimit
import LimitPage
/-!
# YM-R110xo: the limit of zero lattice spacing for the spectrum, the proof

`limit_of_boxes`: any sequence of lattices on which the inequality `OneBox` holds has a subsequence along which the spectra on all
circles `j * l`, `j ≥ 6`, converge.  `theorem4_of : Theorem1box → SortedExists → Theorem4`.

`Sorted lam top ρ`: the sequence `ρ` has the ratios `lam j / lam top`, `j ≠ top`, in nonincreasing order, with zeros at the end if there
are finitely many.  Only the four properties below are used.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology
open YMR110x (exc)

/-- The excited ratios in nonincreasing order. -/
structure Sorted {ι : Type} (lam : ι → ℝ) (top : ι) (ρ : ℕ → ℝ) : Prop where
  anti : Antitone ρ
  nonneg : ∀ k, 0 ≤ ρ k
  sum : ∀ x : ℕ, 2 ≤ x → HasSum (fun k => ρ k ^ x) (exc lam top x)
  le : ∀ a : ℝ, 0 ≤ a → (∀ j, j ≠ top → lam j ≤ a * lam top) → ∀ k, ρ k ≤ a

def SortedExists : Prop := ∀ (ι : Type) (lam : ι → ℝ) (top : ι), YMR110x.Spectrum lam top → ∃ ρ : ℕ → ℝ, Sorted lam top ρ

/-- The sign of a sector. -/
def sg (s : Bool) : ℝ := if s then 1 else -1

theorem sg_or (s : Bool) : sg s = 1 ∨ sg s = -1 := by cases s <;> simp [sg]

/-- What is known about the spectrum of one lattice on the circle of `j` units, in terms of the ratios to the power `l`. -/
theorem one_lattice (hR : SortedExists) {l : ℕ} {β : ℝ} (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {ε : ℝ}
    (hε : ε = 1 ∨ ε = -1) {j : ℕ} (hj : 6 ≤ j) :
    ∃ r : ℕ → ℝ, Antitone r ∧ (∀ k, 0 ≤ r k) ∧ (∀ k, r k ≤ Real.exp (-(13/10))) ∧ (Summable fun k => r k ^ (3:ℝ)) ∧
      ∑' k, r k ^ (3:ℝ) ≤ Real.exp j ∧
      ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε β) (j * l) lam top → ∀ x : ℕ, 2 ≤ x →
        Abox l ε β x (j * l) / lam top ^ x = 1 + ∑' k, r k ^ ((x:ℝ) / (l:ℝ)) := by
  obtain ⟨hS, hk⟩ := strip_of_box hl hβ hbox hε
  have hl1 : 1 ≤ l := Nat.one_le_iff_ne_zero.2 hl
  have hl0 : (l:ℝ) ≠ 0 := Nat.cast_ne_zero.2 hl
  have hy2 : 2 ≤ j * l := le_trans (by omega) (Nat.mul_le_mul hj hl1)
  have hy6 : 6 * l ≤ j * l := Nat.mul_le_mul_right l hj
  obtain ⟨ι₀, lam₀, top₀, hr₀⟩ := hS.spec (j * l) hy2
  obtain ⟨ρ, hρ⟩ := hR ι₀ lam₀ top₀ hr₀.1
  have hgap : ∀ i, i ≠ top₀ → lam₀ i ≤ Real.exp (-(13/10) / l) * lam₀ top₀ := fun i hi =>
    gap_of_box hl hβ hbox hε hy6 ((reads_iff _ _ _ _).2 hr₀) hi
  have hle := hρ.le _ (Real.exp_pos _).le hgap
  have hpow : ∀ k (x : ℕ), (ρ k ^ l) ^ ((x:ℝ) / (l:ℝ)) = ρ k ^ x := fun k x => by
    rw [← Real.rpow_natCast (ρ k) l, ← Real.rpow_mul (hρ.nonneg k), show (l:ℝ) * ((x:ℝ) / l) = x by field_simp, Real.rpow_natCast]
  have h3 : ∀ k, (ρ k ^ l) ^ (3:ℝ) = ρ k ^ (3 * l) := fun k => by
    rw [← hpow k (3*l)]
    congr 1
    push_cast
    field_simp
  have hs3 := hρ.sum (3*l) (by omega)
  refine ⟨fun k => ρ k ^ l, fun a b hab => pow_le_pow_left₀ (hρ.nonneg b) (hρ.anti hab) l, fun k => pow_nonneg (hρ.nonneg k) l,
    fun k => ?_, ?_, ?_, ?_⟩
  · refine (pow_le_pow_left₀ (hρ.nonneg k) (hle k) l).trans (le_of_eq ?_)
    rw [← Real.exp_nat_mul]
    congr 1
    field_simp
  · exact hs3.summable.congr fun k => (h3 k).symm
  · have e3 : ∑' k, (ρ k ^ l) ^ (3:ℝ) = exc lam₀ top₀ (3*l) := by rw [tsum_congr h3, hs3.tsum_eq]
    exact e3.le.trans (YMR110x.exc_three hS hl1 hk hj hr₀)
  · intro ι lam top hr x hx
    have hr' := (reads_iff _ _ _ _).1 hr
    have e := hr'.exc_unique hr₀ hx
    have e4 : ∑' k, (ρ k ^ l) ^ ((x:ℝ) / (l:ℝ)) = exc lam top x := by
      rw [tsum_congr fun k => hpow k x, (hρ.sum x hx).tsum_eq, e]
    have hp : lam top ^ x ≠ 0 := (pow_pos hr'.1.top_pos x).ne'
    have e5 : Abox l ε β x (j * l) / lam top ^ x = 1 + exc lam top x := by
      rw [hr'.2 x hx, YMR110x.tr_eq hr'.1 hx, mul_div_cancel_left₀ _ hp]
    exact e5.trans (congrArg (1 + ·) e4.symm)

theorem reads_exists {l : ℕ} {β : ℝ} (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {ε : ℝ} (hε : ε = 1 ∨ ε = -1) {j : ℕ} (hj : 6 ≤ j) :
    ∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε β) (j * l) lam top := by
  obtain ⟨hS, -⟩ := strip_of_box hl hβ hbox hε
  obtain ⟨ι, lam, top, h⟩ := hS.spec (j * l) (le_trans (by omega) (Nat.mul_le_mul hj (Nat.one_le_iff_ne_zero.2 hl)))
  exact ⟨ι, lam, top, (reads_iff _ _ _ _).2 h⟩

/-- **The limit of the spectra**, for any sequence of lattices on which `OneBox` holds. -/
theorem limit_of_boxes (hR : SortedExists) {l : ℕ → ℕ} {β : ℕ → ℝ} (hl : ∀ N, l N ≠ 0) (hβ : ∀ N, 0 ≤ β N)
    (hbox : ∀ N, OneBox (l N) (β N)) :
    ∃ φ : ℕ → ℕ, StrictMono φ ∧ SpectrumLimit (fun n => l (φ n)) (fun n => β (φ n)) := by
  have key := fun (N : ℕ) (i : Bool × ℕ) => one_lattice hR (hl N) (hβ N) (hbox N) (sg_or i.1) (show 6 ≤ i.2 + 6 by omega)
  choose r ha h0 hle hs hb hread using key
  have he1 : Real.exp (-(13/10)) ≤ 1 := Real.exp_le_one_iff.2 (by norm_num)
  obtain ⟨φ, hφ, ρ, hlim⟩ := YMR110x.common_subseq r h0 fun N i k => (hle N i k).trans he1
  refine ⟨φ, hφ, fun ε hε j hj => ?_⟩
  obtain ⟨s, rfl⟩ : ∃ s : Bool, sg s = ε := by
    rcases hε with rfl | rfl
    · exact ⟨true, by simp [sg]⟩
    · exact ⟨false, by simp [sg]⟩
  obtain ⟨m, rfl⟩ : ∃ m, j = m + 6 := ⟨j - 6, by omega⟩
  have hl' := hlim (s, m)
  have hex := fun n => reads_exists (hl (φ n)) (hβ (φ n)) (hbox (φ n)) hε hj
  choose ι₀ lam₀ top₀ hr₀ using hex
  refine ⟨⟨ι₀, lam₀, top₀, hr₀⟩, ρ (s, m), ?_⟩
  unfold LimitAt
  refine ⟨fun a b hab => le_of_tendsto_of_tendsto' (hl' b) (hl' a) fun n => ha (φ n) (s, m) hab,
    fun k => ge_of_tendsto' (hl' k) fun n => h0 (φ n) (s, m) k, fun k => le_of_tendsto' (hl' k) fun n => hle (φ n) (s, m) k,
    fun t ht => ?_⟩
  have conv : ∀ τ : ℕ → ℝ, Tendsto τ atTop (𝓝 t) → (Summable fun k => ρ (s, m) k ^ t) ∧
      Tendsto (fun n => ∑' k, r (φ n) (s, m) k ^ τ n) atTop (𝓝 (∑' k, ρ (s, m) k ^ t)) := fun τ hτ =>
    YMR110x.sums_converge (r := fun n => r (φ n) (s, m)) (fun n => h0 (φ n) (s, m)) (fun n k => (hle (φ n) (s, m) k).trans he1)
      (fun n => ha (φ n) (s, m)) (by norm_num : (0:ℝ) < 3) (fun n => hs (φ n) (s, m)) (fun n => hb (φ n) (s, m)) hl' ht hτ
  refine ⟨(conv (fun _ => t) tendsto_const_nhds).1, fun x hx ι lam top hr => ?_⟩
  have h2 := (conv _ hx).2.const_add 1
  refine h2.congr' ?_
  filter_upwards [hx.eventually_const_lt ht] with n hn
  have hln : (1:ℝ) ≤ (l (φ n) : ℝ) := by exact_mod_cast Nat.one_le_iff_ne_zero.2 (hl (φ n))
  have hn' : (3:ℝ) < (x n : ℝ) / (l (φ n) : ℝ) := hn
  have hx3 : (3:ℝ) < x n := by
    rw [lt_div_iff₀ (by linarith)] at hn'
    linarith
  have hx2 : 2 ≤ x n := by
    have : 3 < x n := by exact_mod_cast hx3
    omega
  exact (hread (φ n) (s, m) (ι n) (lam n) (top n) (hr n) (x n) hx2).symm

/-- **The small-torus theorem in the limit of zero lattice spacing**, from the form with one box. -/
theorem theorem4_of (h : Theorem1box) (hR : SortedExists) : Theorem4 := by
  obtain ⟨C, q, H⟩ := h
  refine ⟨C, q, fun β₀ => ?_⟩
  obtain ⟨b, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := H (max β₀ 0)
  have hb : 0 ≤ b := (le_max_right _ _).trans h1
  have h10 := limit_of_boxes (l := fun N => P * d N) (β := β) hR (fun N => (lattice_ok hb h2 h5 h7 N).1)
    (fun N => (lattice_ok hb h2 h5 h7 N).2) h9
  exact ⟨b, P, d, β, (le_max_left _ _).trans h1, h2, h3, h4, h5, h6, h7, h8, h10⟩

end OnePage
#print axioms OnePage.limit_of_boxes
#print axioms OnePage.theorem4_of
