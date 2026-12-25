import OnePage
/-!
# YM-R110xo: the limit of zero lattice spacing for the spectrum, the statement on one page

This page continues `OnePage.lean` and uses its definitions.  `Theorem1` is about each lattice of a sequence with the spacing
`1 / (P * d N)`, measured in units of the side of the small torus, and its gap `1.3` does not depend on `N`.  Here `N → ∞`.

`Theorem4`: there is one subsequence of the lattices along which, for both sectors and for every circle whose length is a whole
number `j ≥ 6` of units, the spectrum of the transfer matrix has a limit.  The limit is a nonincreasing sequence of numbers `r k` in
`[0, exp (-1.3)]`.  With `E k = -log (r k)`, a number in `[1.3, ∞]`, it says: for every real time `t > 3` the partition function of
the box with the time `t` and the circle `j`, divided by the contribution of the largest eigenvalue, tends to
`1 + ∑ k, exp (-t E k)`.  So the limit has a simple lowest level, and no other level below `1.3`.  (`Reads` says that the numbers
`lam` are the eigenvalues.)

**What the statement does not say.**
* It is a statement about a subsequence.  That the limit is the same for all subsequences is not proved.
* It does not exclude that `r k = 0` for every `k`: no level at a finite energy above the lowest one.
* It is a statement about partition functions, not about fields or correlations.
* The two small directions stay a torus of side 1 with a twist, and the gap comes from this twist.  It is not a statement about `ℝ⁴`.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology

/-- **`r` is the limit of the spectra** of the lattices with the small sides `l n` and the couplings `β n`, in the sector `ε` and on the
circle of `j` units.  `x n` is any sequence of lattice times with `x n / l n → t`. -/
def LimitAt (l : ℕ → ℕ) (β : ℕ → ℝ) (ε : ℝ) (j : ℕ) (r : ℕ → ℝ) : Prop :=
  Antitone r ∧ (∀ k, 0 ≤ r k) ∧ (∀ k, r k ≤ Real.exp (-(13/10))) ∧
    ∀ t : ℝ, 3 < t → (Summable fun k => r k ^ t) ∧
      ∀ x : ℕ → ℕ, Tendsto (fun n => (x n : ℝ) / (l n : ℝ)) atTop (𝓝 t) →
        ∀ (ι : ℕ → Type) (lam : ∀ n, ι n → ℝ) (top : ∀ n, ι n),
          (∀ n, Reads (Abox (l n) ε (β n)) (j * l n) (lam n) (top n)) →
            Tendsto (fun n => Abox (l n) ε (β n) (x n) (j * l n) / lam n (top n) ^ x n) atTop (𝓝 (1 + ∑' k, r k ^ t))

/-- **The spectrum has a limit when the lattice spacing goes to zero**: for both sectors and every circle of `j ≥ 6` units the
eigenvalues exist on every lattice, and there is a sequence `r` that is their limit. -/
def SpectrumLimit (l : ℕ → ℕ) (β : ℕ → ℝ) : Prop :=
  ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ j : ℕ, 6 ≤ j →
    (∃ (ι : ℕ → Type) (lam : ∀ n, ι n → ℝ) (top : ∀ n, ι n), ∀ n, Reads (Abox (l n) ε (β n)) (j * l n) (lam n) (top n)) ∧
    ∃ r : ℕ → ℝ, LimitAt l β ε j r

/-- **The small-torus theorem in the limit of zero lattice spacing**, with the data of `Theorem1`. -/
def Theorem4 : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / 36 ∧
    (∀ N, (b + 13 * Real.log (d N)) / 36 ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∃ φ : ℕ → ℕ, StrictMono φ ∧ SpectrumLimit (fun n => P * d (φ n)) (fun n => β (φ n))

end OnePage
