import OnePage
/-!
# YM-R110x: the gap as a decay of correlations, the statement on one page

This page continues `OnePage.lean` and uses its definitions (`SU2`, `haar`, `Box`, `Field`, `action`, `Z`, `bx`, `Abox`,
`Reads`).  It adds what is needed to say that correlations decay in the direction 0 (the time), on the boxes with the sides
`(x, y, l, l)` in the limit `x → ∞`:

* `state l β x y F`: the expectation of a function `F` of the field on the box, in the sum of the two classes of twist of the
  plane of the two long directions (0, 1);
* `StripField y l`, `unroll`, `shift`: a field on the box is read as a field on the strip `ℤ × ZMod y × ZMod l × ZMod l` that
  is periodic in the time, so that one function `F` of a field on the strip is a function on every box, and can be moved in
  the time;
* `window y l w`: the links on which the functions may depend: the links with both ends in the time slices `0, …, w`, **without** the
  links of the direction 1 that leave the layer `x₁ = -1`;
* `Decays l β y ρ w`, and `Clusters l β y ρ` for all `w`: the limits `x → ∞` of the expectations exist, they do not change if
  a function is moved in the time, and the correlation of a function in the time slices `0, …, w` with a function in the
  slices `t, …, t + w` is at most `ρ ^ (t - w)` times the product of their bounds.  Both functions depend only on the links of
  `window`, and the expectations are those of `state`;
* `GapClusters`: the gap of `OnePage.Theorem1` in the sector `ε = 1` gives `Clusters`.  This is a statement about the transfer
  matrix on one lattice; it has nothing to do with the cutoff.
* `Theorem2`: `OnePage.Theorem1` with the additional conclusion `Clusters`, for the same lattices;  `Theorem2slice`: the
  same with `Decays … 0`, the functions of one time slice.

**Why the two classes are added.**  `Z false + Z true` is twice the trace of the powers of the transfer matrix on the states
that are even under the center symmetry of the direction 1 (no electric flux in the direction 1), and `Theorem1` for `ε = 1` is
a gap for these states.  A function that does not depend on the links that the center symmetry changes (the links of the
direction 1 that leave the layer `x₁ = -1`) maps even states to even states.  So nothing has to be known about the odd states.
With the class `false` alone the expectations at a finite `x` contain the odd states with a weight that is governed by the
difference of the largest eigenvalues of the two sectors, for which there is no bound from below here (it would be a string
tension).  (In the limit `x → ∞` the class `false` alone has the same limits, because the kernel of the transfer matrix is
strictly positive, so that its largest eigenvalue belongs to an even state.  This is not used and not proved here.)

**The restriction on the links is needed.**  Let `F = G` be a function of one time slice that is odd under the center symmetry
of the direction 1, for example the sign of the lowest state of the sector `ε = -1`.  Its expectations vanish, and its
correlation decays only like `exp (-E t)`, where `E` is the energy of one unit of electric flux on the circle `y`.  This energy
can be far below `1.3 / l`.  Such a function depends on the links that `window` leaves out.  (An example of the PI of this
program; it is not proved here.)

**What the statement does not say.**  It is the gap of `Theorem1` in another form, and has the same limits: the sides `l` of
the small torus stay small, and the gap is not dynamical.  It is a statement about the direction 0 for every circle `y ≥ 6 l`;
the limit `y → ∞` is not taken here.  The functions need not be gauge invariant.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology

/-- The places in a time slice of the box `(x, y, l, l)`: the coordinates 1, 2, 3 of a site. -/
abbrev Place (y l : ℕ) := ∀ i : Fin 3, ZMod (![y, l, l] i)

/-- The site with the time `t` and the place `s`. -/
def site {x y l : ℕ} (t : ZMod x) (s : Place y l) : Box (bx x y l) :=
  Fin.cons (α := fun i => ZMod (bx x y l i)) t s

/-- A field on the strip `ℤ × ZMod y × ZMod l × ZMod l`: a matrix for every link `((t, s), i)`, the link from the site with
the time `t` and the place `s` in the direction `i`. -/
abbrev StripField (y l : ℕ) := (ℤ × Place y l) × Fin 4 → SU2

/-- A field on the box, read as a field on the strip that is periodic in the time. -/
def unroll {x y l : ℕ} (U : Field (bx x y l)) : StripField y l := fun q => U (site (q.1.1 : ZMod x) q.1.2, q.2)

/-- The translation of a field by `t` steps of the time: `fun U => G (shift t U)` is the function `G`, moved from the time 0
to the time `t`. -/
def shift {y l : ℕ} (t : ℕ) (U : StripField y l) : StripField y l := fun q => U ((q.1.1 + t, q.1.2), q.2)

/-- The links with both ends in the time slices `0, …, w`, without the links of the direction 1 that leave the layer
`x₁ = -1` (the links that the center symmetry of the direction 1 changes). -/
def window (y l w : ℕ) : Set ((ℤ × Place y l) × Fin 4) :=
  {q | 0 ≤ q.1.1 ∧ (if q.2 = 0 then q.1.1 + 1 else q.1.1) ≤ (w : ℤ) ∧ ¬ (q.2 = 1 ∧ q.1.2 0 = -1)}

/-- `F` depends only on the links in the set `S`. -/
def OnlyOn {y l : ℕ} (F : StripField y l → ℝ) (S : Set ((ℤ × Place y l) × Fin 4)) : Prop :=
  ∀ U U' : StripField y l, (∀ q ∈ S, U q = U' q) → F U = F U'

/-- The expectation of `F` on the box `(x, y, l, l)` at the Wilson coupling `β`, in the sum of the two classes of twist of the
plane of the two long directions.  (It is 0 if a side is 0.) -/
def state (l : ℕ) (β : ℝ) (x y : ℕ) (F : Field (bx x y l) → ℝ) : ℝ :=
  if h : x ≠ 0 ∧ y ≠ 0 ∧ l ≠ 0 then
    haveI : NeZero x := ⟨h.1⟩
    haveI : NeZero y := ⟨h.2.1⟩
    haveI : NeZero l := ⟨h.2.2⟩
    (∫ U : Field (bx x y l), F U * Real.exp (-β * action false U) ∂(Measure.pi fun _ => haar) +
        ∫ U : Field (bx x y l), F U * Real.exp (-β * action true U) ∂(Measure.pi fun _ => haar)) /
      (Z (bx x y l) false β + Z (bx x y l) true β)
  else 0

/-- **Decay of correlations in the time, with the rate `ρ` for a step, for functions of the time slices `0, …, w`.**  Let `F`
and `G` be measurable functions of the field, bounded by `a` and `b`, that depend only on the links of `window y l w`.  Then
their expectations on the boxes `(x, y, l, l)` have limits `f` and `g` for `x → ∞`, and the expectation of `G` moved by any
`t` has the same limit `g`.  For every `t ≥ w` the expectation of the product of `F` and of `G` moved by `t` has a limit
`c t`, and `|c t - f * g| ≤ a * b * ρ ^ (t - w)`. -/
def Decays (l : ℕ) (β : ℝ) (y : ℕ) (ρ : ℝ) (w : ℕ) : Prop :=
  ∀ (F G : StripField y l → ℝ) (a b : ℝ), Measurable F → Measurable G →
    (∀ U, |F U| ≤ a) → (∀ U, |G U| ≤ b) → OnlyOn F (window y l w) → OnlyOn G (window y l w) →
    ∃ (f g : ℝ) (c : ℕ → ℝ),
      Tendsto (fun x => state l β x y fun U => F (unroll U)) atTop (𝓝 f) ∧
      (∀ t : ℕ, Tendsto (fun x => state l β x y fun U => G (shift t (unroll U))) atTop (𝓝 g)) ∧
      ∀ t : ℕ, w ≤ t →
        Tendsto (fun x => state l β x y fun U => F (unroll U) * G (shift t (unroll U))) atTop (𝓝 (c t)) ∧
          |c t - f * g| ≤ a * b * ρ ^ (t - w)

/-- Decay of correlations in the time for the functions of every finite number of time slices. -/
def Clusters (l : ℕ) (β : ℝ) (y : ℕ) (ρ : ℝ) : Prop := ∀ w : ℕ, Decays l β y ρ w

/-- **From the gap to the decay of correlations.**  On the lattice with the small sides `l` and the circle `y`, at a coupling
`β ≥ 0`: if every eigenvalue of the transfer matrix of the sector `ε = 1` except the largest is at most `ρ < 1` times the
largest, then the correlations decay with the rate `ρ`. -/
def GapClusters : Prop :=
  ∀ (l y : ℕ) (β ρ : ℝ), l ≠ 0 → y ≠ 0 → 0 ≤ β → 0 ≤ ρ → ρ < 1 →
    (∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l 1 β) y lam top → ∀ j, j ≠ top → lam j ≤ ρ * lam top) →
    Clusters l β y ρ

/-- **The small-torus theorem with the decay of correlations.**  The statement of `Theorem1`, and in addition: on every one
of its lattices and every circle `y ≥ 6 l` the correlations decay in the time with the rate `exp (-1.3 / l)` for a step, with
the constant 1.  This is for the expectations of `state` (the sum of the two classes of twist) and for the functions that depend
only on the links of `window`: not on the links of the direction 1 that leave the layer `x₁ = -1`. -/
def Theorem2 : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / 36 ∧
    (∀ N, (b + 13 * Real.log (d N)) / 36 ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, ∀ y : ℕ, 6 * (P * d N) ≤ y →
      (∀ ε : ℝ, (ε = 1 ∨ ε = -1) →
        (∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox (P * d N) ε (β N)) y lam top) ∧
          ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox (P * d N) ε (β N)) y lam top →
            ∀ j, j ≠ top → lam j ≤ Real.exp (-(13/10) / ((P * d N : ℕ) : ℝ)) * lam top) ∧
        Clusters (P * d N) (β N) y (Real.exp (-(13/10) / ((P * d N : ℕ) : ℝ)))

/-- **The small-torus theorem with the decay of correlations of the functions of one time slice**: `Theorem2` with
`Decays … 0` in the place of `Clusters`.  (`Theorem2Slice.lean` proves it from `Theorem1`.) -/
def Theorem2slice : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / 36 ∧
    (∀ N, (b + 13 * Real.log (d N)) / 36 ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, ∀ y : ℕ, 6 * (P * d N) ≤ y →
      (∀ ε : ℝ, (ε = 1 ∨ ε = -1) →
        (∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox (P * d N) ε (β N)) y lam top) ∧
          ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox (P * d N) ε (β N)) y lam top →
            ∀ j, j ≠ top → lam j ≤ Real.exp (-(13/10) / ((P * d N : ℕ) : ℝ)) * lam top) ∧
        Decays (P * d N) (β N) y (Real.exp (-(13/10) / ((P * d N : ℕ) : ℝ))) 0

end OnePage
